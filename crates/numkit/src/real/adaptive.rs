//! Precision control, directed stopping tests and effort accounting.

mod local;
mod power;
mod root_difference;
mod suspend;

use alloc::{collections::BTreeMap, rc::Rc, vec};
use core::{cell::Cell, future::poll_fn, task::Poll};

use local::Schedule;
use suspend::ActivePass;
pub(in crate::real) use suspend::run;

use crate::{
    ConversionError, Decimal, FloatContext, Rounding, Status,
    real::{
        BinaryOp, Bounds, Node, Real, RealEndpoint, RealError, UnaryOp, separation::Height, series,
    },
};

/// A bound on the full width of an enclosure, with finite nonnegative
/// tolerances. Two zero tolerances request an exact singleton.
#[derive(Debug, Clone, PartialEq)]
pub struct Accuracy<T = Decimal> {
    /// Largest width accepted on its own, whatever the value.
    absolute: T,
    /// Largest width as a fraction of the value's magnitude.
    relative: T,
}

impl<T: RealEndpoint> Accuracy<T> {
    /// Require width at most `tolerance`.
    pub const fn absolute(tolerance: T) -> Self {
        Self::mixed(tolerance, T::ZERO)
    }

    /// Require width at most `tolerance` times the least possible magnitude.
    /// An enclosure containing zero must therefore be a singleton.
    pub const fn relative(tolerance: T) -> Self {
        Self::mixed(T::ZERO, tolerance)
    }

    /// Require width at most `absolute + relative * min_abs(bounds)`.
    pub const fn mixed(absolute: T, relative: T) -> Self {
        Self { absolute, relative }
    }

    /// Whether `bounds` is narrow enough. Rounding can only reject it.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite or negative tolerances and arithmetic failures.
    pub fn satisfied(&self, bounds: &Bounds<T>, cx: &mut T::Context) -> Result<bool, RealError> {
        for t in [&self.absolute, &self.relative] {
            if !t.is_finite() || t < &T::ZERO {
                return Err(RealError::Arithmetic(ConversionError::Invalid));
            }
        }
        if bounds.is_singleton() {
            return Ok(true);
        }
        let width = bounds.width_with(cx)?;
        if self.relative.is_zero() || bounds.contains_zero() {
            return Ok(width <= self.absolute);
        }
        // For positive bounds the lower endpoint is nearest zero. For
        // negative bounds the upper endpoint is nearest. Both terms of the
        // allowance are nonnegative, so rounding down twice is sufficient.
        let (lo, hi) = bounds.as_bounds();
        let least = if lo.is_sign_negative() {
            hi.try_abs()?
        } else {
            lo.clone()
        };
        let mut down = cx.with_rounding(Rounding::Floor);
        let scaled = down.mul(&self.relative, &least);
        let allowance = down.add(&self.absolute, &scaled);
        if !allowance.is_finite() {
            return Err(RealError::Arithmetic(ConversionError::Range));
        }
        Ok(width <= allowance)
    }
}

/// Internal term bound for fixed algorithms outside lazy point evaluation.
pub(crate) struct Limits {
    /// Maximum series terms for this kernel.
    pub(crate) max_terms: usize,
}

impl Limits {
    /// Use the algorithm's own termination condition by default.
    pub(crate) const fn new(_: usize) -> Self {
        Self {
            max_terms: usize::MAX,
        }
    }
}

/// Cumulative work performed by one evaluator. These are counts, not a
/// prediction of wall time, remaining work or memory consumption.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct Progress {
    /// Attempted passes, including inconclusive ones.
    pub passes: usize,
    /// Highest precision requested in the latest pass, or zero before the first.
    pub precision: usize,
    /// Node evaluations started, excluding cached nodes.
    pub nodes_evaluated: usize,
    /// Visits satisfied from the node cache.
    pub cache_hits: usize,
    /// Series terms started, including omitted terms used for tail bounds.
    pub series_terms: usize,
    /// Argument halvings, rational power exponent halvings and logarithm square roots.
    pub reductions: usize,
}

/// Internal counters shared by the point and interval kernels.
#[derive(Debug, Default)]
pub struct Meter {
    /// Cost of the current evaluation.
    progress: Cell<Progress>,
    /// Optional kernel-specific term limit.
    remaining: Cell<Option<usize>>,
    /// Optional cooperative checkpoint budget for one point pass.
    budget: Cell<Option<usize>>,
}

impl Meter {
    /// Charge one unit before entering an expensive step. Pending is a pause
    /// at this exact instruction, separate from the kernel's result.
    async fn checkpoint(&self) {
        poll_fn(|_| {
            if let Some(remaining) = self.budget.get() {
                if remaining == 0 {
                    return Poll::Pending;
                }
                self.budget.set(Some(remaining - 1));
            }
            Poll::Ready(())
        })
        .await;
    }

    /// Construct a meter for a stand-alone kernel.
    pub(crate) fn new(limits: Limits) -> Self {
        Self {
            remaining: Cell::new(Some(limits.max_terms)),
            ..Self::default()
        }
    }

    /// Construct a pass meter initialized to cumulative progress.
    fn continuing(progress: Progress) -> Self {
        Self {
            progress: Cell::new(progress),
            ..Self::default()
        }
    }

    /// Record a step or cache visit.
    fn charge(&self, count: impl FnOnce(&mut Progress) -> &mut usize) -> Result<(), RealError> {
        let mut progress = self.progress.get();
        let counter = count(&mut progress);
        *counter = counter.checked_add(1).ok_or(RealError::Limit)?;
        self.progress.set(progress);
        Ok(())
    }

    /// Charge a reduction.
    pub(crate) async fn halving(&self) -> Result<(), RealError> {
        self.checkpoint().await;
        self.charge(|p| &mut p.reductions)
    }

    /// Count an uncached node.
    async fn node(&self) -> Result<(), RealError> {
        self.checkpoint().await;
        self.charge(|p| &mut p.nodes_evaluated)
    }

    /// Count a series term.
    pub(crate) async fn term(&self) -> Result<(), RealError> {
        self.checkpoint().await;
        if let Some(left) = self.remaining.get() {
            self.remaining
                .set(Some(left.checked_sub(1).ok_or(RealError::Limit)?));
        }
        self.charge(|p| &mut p.series_terms)
    }
}

/// One expression's reusable proof state. Dropping the evaluator releases
/// its cache and any suspended pass. Cloning the expression itself does
/// not duplicate this state.
pub struct Evaluator<T: RealEndpoint = Decimal> {
    /// Own the graph so pointer keys remain valid throughout the evaluation.
    pub(super) point: Real<T>,
    /// Enclosures and proof information keyed by immutable node identity.
    cache: Cache<T>,
    /// Private traversal and arithmetic state through a budget interruption.
    active: Option<ActivePass<T>>,
    /// Latest uniform pass precision, including an attempted domain check.
    uniform: usize,
    /// Use ordinary refinement after an inconclusive local pass.
    force_uniform: bool,
    /// Intersection of successful passes, before destination formatting.
    best: Option<Bounds<T>>,
    /// Progress across passes.
    progress: Progress,
    /// Terminal failures cannot leave apparently usable answers.
    failure: Option<RealError>,
}

impl<T: RealEndpoint> core::fmt::Debug for Evaluator<T> {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("Evaluator")
            .field("progress", &self.progress())
            .field("has_bounds", &self.best.is_some())
            .finish_non_exhaustive()
    }
}

/// Certified nodes, keyed by identity in the owned graph.
type Cache<T> = BTreeMap<*const Node<T>, Enclosed<T>>;

/// Proof metadata paired with an outward enclosure.
struct Enclosed<T> {
    /// Certified interval for this node.
    bounds: Bounds<T>,
    /// Optional algebraic height.
    height: Option<Rc<Height>>,
    /// Arithmetic precision of a non-exact enclosure.
    precision: usize,
    /// Minimum working precision of its non-exact dependencies and itself.
    uniform: usize,
    /// Pass that completed this enclosure.
    pass: usize,
}

/// Series results used by distinct nodes during the same pass.
struct SharedSeries<T: RealEndpoint> {
    /// First explicit π node whose enclosure is ready.
    pi: Option<*const Node<T>>,
    /// Second component of a completed paired series, awaiting its node charge.
    peer: Option<(*const Node<T>, usize, Bounds<T>)>,
}

impl<T: RealEndpoint> SharedSeries<T> {
    /// Start an empty set of shared results.
    const fn new() -> Self {
        Self {
            pi: None,
            peer: None,
        }
    }
}

impl<T: RealEndpoint> Real<T> {
    /// Start a resumable evaluation without computing any digits.
    pub fn evaluator(&self) -> Evaluator<T> {
        Evaluator {
            point: self.clone(),
            cache: BTreeMap::new(),
            active: None,
            uniform: 0,
            force_uniform: false,
            best: None,
            progress: Progress::default(),
            failure: None,
        }
    }

    /// Make one outward pass at the requested endpoint precision. Leave
    /// the width and sign undecided when the enclosure cannot settle them.
    /// Intermediates use the full exponent range. The final enclosure uses
    /// the supplied exponent limits. Flags and traps remain local.
    /// An unlimited context requests exact arithmetic and can reject an
    /// operation that needs rounding.
    ///
    /// # Errors
    ///
    /// An inconclusive domain test returns [RealError::Unresolved].
    /// Invalid precision, domain and arithmetic failures propagate.
    pub fn bounds_with(&self, target: &T::Context) -> Result<Bounds<T>, RealError> {
        let mut work = if target.is_unlimited() {
            T::Context::UNLIMITED
        } else {
            T::Context::new(target.precision()).map_err(|_| RealError::Limit)?
        };
        let bounds = run(self.node.pass(
            &mut work,
            &Meter::default(),
            &mut Cache::new(),
            &mut SharedSeries::new(),
            &Schedule::Uniform,
        ))?;
        Ok(bounds.round_with(&mut { *target })?)
    }
}

impl<T: RealEndpoint> Evaluator<T> {
    /// The tightest certified enclosure available, before projection.
    pub const fn bounds(&self) -> Option<&Bounds<T>> {
        self.best.as_ref()
    }

    /// Work performed so far. Inspection does not advance the evaluator.
    pub const fn progress(&self) -> Progress {
        self.progress
    }

    /// Algebraic proof metadata for the current result.
    pub(super) fn height(&self) -> Option<&Height> {
        if let Some(pass) = &self.active {
            return pass.height.as_deref();
        }
        self.cache
            .get(&Rc::as_ptr(&self.point.node))?
            .height
            .as_deref()
    }

    /// Check for a terminal failure before inspecting cached results.
    pub(super) fn check(&self) -> Result<(), RealError> {
        self.failure.map_or(Ok(()), Err)
    }

    /// Start or finish one pass without a slice budget. Start at 16 digits
    /// or bits. Later passes may refine individual branches or double
    /// precision throughout. A pass can leave a domain or rounding question open.
    ///
    /// # Errors
    ///
    /// Reports proven domain violations, representation and arithmetic errors.
    pub fn step(&mut self) -> Result<(), RealError> {
        self.step_pass(None).map(|_| ())
    }

    /// Attempt one pass with a budget of uncached nodes, reductions and
    /// series terms. Returns `false` when paused at a checkpoint. A later
    /// call resumes at that checkpoint, including inside nested kernels.
    /// Zero units perform no new charged steps.
    ///
    /// Completed nodes and prior bounds remain certified. Partial kernel
    /// state is private and stored until the pass completes, a higher working
    /// precision is requested with [Self::refine_with], or the evaluator is
    /// dropped. A finite pass can be finished by repeatedly supplying one
    /// unit. Later precision passes may still be needed to settle a decision.
    /// Individual integer operations are indivisible, so the budget gives
    /// no wall-clock bound.
    ///
    /// # Errors
    /// Propagates terminal errors as for [Self::step].
    pub fn step_with_budget(&mut self, units: usize) -> Result<bool, RealError> {
        self.step_pass(Some(units))
    }

    /// Select the working precision for a fresh or suspended pass.
    fn step_pass(&mut self, units: Option<usize>) -> Result<bool, RealError> {
        self.check()?;
        if let Some(pass) = self.active.take() {
            return self.poll_pass(pass, units);
        }
        let p = self.progress.precision;
        let next = if p == 0 {
            16
        } else {
            p.saturating_mul(2).min(T::MAX_WORK)
        };
        if next <= self.uniform {
            return Err(RealError::Limit);
        }
        if !self.force_uniform
            && next > p
            && let Some(schedule @ Schedule::Local { highest, .. }) =
                local::plan(&self.point.node, &self.cache, next)
        {
            return self.advance(highest.max(p), schedule, units);
        }
        self.advance(next, Schedule::Uniform, units)
    }

    /// Advance one uniform pass at a chosen working precision. Only the
    /// precision is read. Requests at or below the last uniform precision
    /// reuse the existing work.
    ///
    /// # Errors
    ///
    /// An exact context has no finite pass precision. Other errors match [Self::step].
    pub fn refine_with(&mut self, target: &T::Context) -> Result<(), RealError> {
        self.check()?;
        if target.is_unlimited() {
            return Err(RealError::Limit);
        }
        if target.precision() <= self.uniform {
            if target.precision() == self.uniform
                && self
                    .active
                    .as_ref()
                    .is_some_and(|pass| pass.prior_width.is_none())
            {
                return self.step();
            }
            return Ok(());
        }
        self.advance(target.precision(), Schedule::Uniform, None)
            .map(|_| ())
    }

    /// Revisit uncertain nodes while retaining exact results and intersections.
    fn advance(
        &mut self,
        p: usize,
        schedule: Schedule<T>,
        units: Option<usize>,
    ) -> Result<bool, RealError> {
        let mut cx = T::Context::new(p).map_err(|_| RealError::Limit)?;
        if let Some(pass) = self.active.take() {
            self.cache = pass.into_cache();
        }
        if matches!(schedule, Schedule::Uniform) {
            self.uniform = p;
        }
        self.progress.passes += 1;
        self.progress.precision = p;
        let meter = Meter::continuing(self.progress);
        if units.is_some() {
            let pass = ActivePass::new(
                self.point.node.clone(),
                cx,
                meter,
                core::mem::take(&mut self.cache),
                schedule,
            );
            return self.poll_pass(pass, units);
        }

        let result = run(self.point.node.pass(
            &mut cx,
            &meter,
            &mut self.cache,
            &mut SharedSeries::new(),
            &schedule,
        ));
        self.progress = meter.progress.get();
        self.finish_pass(result, cx, schedule.prior_width())
            .map(|()| true)
    }

    /// Publish only a completed pass. A pause preserves the previous root.
    fn poll_pass(
        &mut self,
        mut pass: ActivePass<T>,
        units: Option<usize>,
    ) -> Result<bool, RealError> {
        let (progress, result) = pass.step(units);
        self.progress = progress;
        match result {
            Poll::Ready((result, cx)) => {
                let prior_width = pass.prior_width;
                self.cache = pass.into_cache();
                self.finish_pass(result, cx, prior_width)?;
                Ok(true)
            }
            Poll::Pending => {
                self.active = Some(pass);
                Ok(false)
            }
        }
    }

    /// Interpret a completed arithmetic result at its working precision.
    fn finish_pass(
        &mut self,
        result: Result<Bounds<T>, RealError>,
        cx: T::Context,
        prior_width: Option<i64>,
    ) -> Result<(), RealError> {
        self.force_uniform = prior_width.is_some_and(|prior| match &result {
            Ok(bounds) if bounds.is_singleton() => false,
            Ok(bounds) => local::width(bounds, &mut { cx }).is_none_or(|w| w >= prior),
            Err(_) => true,
        });
        let err = match result {
            Ok(current) => {
                self.best = match self.best.take() {
                    Some(old) => old.intersection(current),
                    None => Some(current),
                };
                if self.best.is_some() {
                    return Ok(());
                }
                RealError::Arithmetic(ConversionError::Invalid)
            }
            Err(RealError::Unresolved) => return Ok(()),
            Err(RealError::Arithmetic(ConversionError::Range))
                if cx.precision() < T::MAX_WORK && cx.status().contains(Status::OVERFLOW) =>
            {
                return Ok(());
            }
            Err(e) => e,
        };
        self.failure = Some(err);
        self.best = None;
        Err(err)
    }
}

/// Prove an overflow from the smallest possible magnitude. A large
/// outer endpoint alone can be an artifact of cancellation in a child.
pub(super) fn closest<T: RealEndpoint>(x: &Bounds<T>, far: bool) -> &T {
    let (a, b) = x.as_bounds();
    if a.is_sign_negative() != far { b } else { a }
}

/// A lower bound that overflows even toward zero proves that more
/// working precision cannot fix this operation.
pub(super) fn check_overflow<T: RealEndpoint>(
    cx: &mut T::Context,
    op: impl FnOnce(&mut T::Context) -> T,
) {
    if cx.status().contains(Status::OVERFLOW) {
        let mut test = cx.with_rounding(Rounding::Down);
        test.clear_status();
        let _ = op(&mut test);
        if test.status().contains(Status::OVERFLOW) {
            cx.clear_status();
        }
    }
}

/// For addition and subtraction, the two extremal corners can only
/// prove overflow on their respective sides of zero.
fn check_sum_overflow<T: RealEndpoint>(
    a: &Bounds<T>,
    b: &Bounds<T>,
    subtract: bool,
    cx: &mut T::Context,
) {
    let (alo, ahi) = a.as_bounds();
    let (blo, bhi) = b.as_bounds();
    let (low, high) = if subtract { (bhi, blo) } else { (blo, bhi) };
    for (x, y, negative) in [(alo, low, false), (ahi, high, true)] {
        if x.is_sign_negative() == negative && y.is_sign_negative() == (negative ^ subtract) {
            check_overflow::<T>(cx, |c| if subtract { c.sub(x, y) } else { c.add(x, y) });
        }
    }
}

/// For a pure radix power keep the exponent symbolic, even when the
/// rational exponent would exceed the native root or power signatures.
fn radix_power<T: RealEndpoint>(base: &Bounds<T>, ratio: &crate::Rational) -> Option<T> {
    let x = base.as_bounds().0;
    if !base.is_singleton() || x <= &T::ZERO || T::unit(-x.adjusted()).ok()? != *x {
        return None;
    }
    let num = ratio.numerator() * x.adjusted();
    let den = crate::BigInt::from(ratio.denominator());
    if &num % &den != crate::BigInt::ZERO {
        return None;
    }
    let e = i64::try_from(num / den).ok()?;
    if e.unsigned_abs() > crate::MAX_EXPONENT as u64 {
        return None;
    }
    T::unit(-e).ok()
}

impl<T: RealEndpoint> Node<T> {
    /// Recover exact rational operands on demand. Grow the budget for
    /// expanding radix shifts with the pass instead of imposing a fixed
    /// literal width. Stop at singleton subtrees. For power probes,
    /// guard intermediate rational products too. Repeated squaring of
    /// a shared fraction can otherwise expand a short graph exponentially.
    fn ratio(
        &self,
        cache: &BTreeMap<*const Self, Enclosed<T>>,
        p: usize,
        max_limbs: usize,
    ) -> Option<crate::Rational> {
        self.ratio_with_cache(cache, p, max_limbs, &mut BTreeMap::new())
    }

    /// Share reconstructed values when one proof uses several roots.
    fn ratio_with_cache(
        &self,
        cache: &BTreeMap<*const Self, Enclosed<T>>,
        p: usize,
        max_limbs: usize,
        values: &mut BTreeMap<*const Self, crate::Rational>,
    ) -> Option<crate::Rational> {
        let mut stack = vec![self];
        while let Some(node) = stack.pop() {
            let key = core::ptr::from_ref(node);
            if values.contains_key(&key) {
                continue;
            }
            let bounds = &cache.get(&key)?.bounds;
            let value = match node {
                Self::Number(x) => x.clone(),
                Self::Surd(x) => x.as_rational()?.clone(),
                Self::Exact(x) => x.pass_ratio(p)?,
                _ if bounds.is_singleton() => bounds.as_bounds().0.pass_ratio(p)?,
                Self::Apply(UnaryOp::Neg, x) => {
                    let Some(value) = values.get(&Rc::as_ptr(&x.node)) else {
                        stack.extend([node, &x.node]);
                        continue;
                    };
                    -value
                }
                Self::Combine(
                    op @ (BinaryOp::Add | BinaryOp::Sub | BinaryOp::Mul | BinaryOp::Div),
                    a,
                    b,
                ) => {
                    let (Some(u), Some(v)): (Option<&crate::Rational>, Option<&crate::Rational>) = (
                        values.get(&Rc::as_ptr(&a.node)),
                        values.get(&Rc::as_ptr(&b.node)),
                    ) else {
                        stack.extend([node, &a.node, &b.node]);
                        continue;
                    };
                    if max_limbs != usize::MAX
                        && [u, v].iter().any(|r| {
                            r.numerator_limbs().len().max(r.denominator_limbs().len()) > max_limbs
                        })
                    {
                        return None;
                    }
                    let ratio = match op {
                        BinaryOp::Add => u + v,
                        BinaryOp::Sub => u - v,
                        BinaryOp::Mul => u * v,
                        _ => u.checked_div(v).ok()?,
                    };
                    // Four bits cover one digit of either radix. Abandon
                    // only this shortcut. Directed evaluation can still
                    // settle the result, or a later pass can try again.
                    let bits = (p as u64).saturating_mul(4);
                    if ratio.numerator().bits() > bits || ratio.denominator().bits() > bits {
                        return None;
                    }
                    ratio
                }
                _ => return None,
            };
            values.insert(key, value);
        }
        values.get(&core::ptr::from_ref(self)).cloned()
    }

    /// Visit the required nodes in iterative postorder.
    /// All nodes stay alive under self throughout
    /// evaluation, so pointer identity suffices for the cache.
    async fn pass(
        &self,
        cx: &mut T::Context,
        meter: &Meter,
        cache: &mut BTreeMap<*const Node<T>, Enclosed<T>>,
        shared: &mut SharedSeries<T>,
        schedule: &Schedule<T>,
    ) -> Result<Bounds<T>, RealError> {
        let mut stack = vec![self];
        let uniform = cx.precision();
        let pass = meter.progress.get().passes;
        let ready = |key, entry: &&Enclosed<T>| schedule.ready(key, entry, uniform, pass);
        while let Some(x) = stack.pop() {
            let key = core::ptr::from_ref(x);
            if cache.get(&key).filter(|e| ready(key, e)).is_some() {
                meter.charge(|p| &mut p.cache_hits)?;
                continue;
            }
            let precision = schedule.precision(key, uniform);
            if cx.precision() != precision {
                *cx = T::Context::new(precision).map_err(|_| RealError::Limit)?;
            }
            // Heights depend on the graph alone. Reuse even a negative
            // result when computing a tighter enclosure on a later pass.
            let prior = cache.get(&key).map(|e| e.height.clone());
            let (mut bounds, height) = match x {
                Node::Number(r) => {
                    meter.node().await?;
                    (
                        Bounds::from_rational(r, cx)?,
                        prior.unwrap_or_else(|| Some(Rc::new(Height::rational(r)))),
                    )
                }
                Node::Exact(x) => {
                    meter.node().await?;
                    // Increasing precision cannot extend the normal range.
                    if !x.is_zero() && x.adjusted() > cx.exponents().1 {
                        return Err(RealError::Arithmetic(ConversionError::Range));
                    }
                    (
                        Bounds::singleton(x.clone())?.round_with(cx)?,
                        prior.unwrap_or_else(|| Some(Rc::new(Height::exact(x)))),
                    )
                }
                Node::Surd(q) => {
                    meter.node().await?;
                    (
                        q.enclose(cx)?,
                        prior.unwrap_or_else(|| Height::surd(q, key as usize).map(Rc::new)),
                    )
                }
                Node::Pi => {
                    meter.node().await?;
                    let bounds = if let Some(first) = shared
                        .pi
                        .and_then(|ptr| cache.get(&ptr))
                        .filter(|e| e.precision == precision)
                    {
                        first.bounds.clone()
                    } else {
                        let bounds = series::pi_kernel(cx, meter).await?;
                        shared.pi = Some(key);
                        bounds
                    };
                    (bounds, None)
                }
                Node::Apply(op, a) => {
                    let child = Rc::as_ptr(&a.node);
                    let Some(y) = cache.get(&child).filter(|e| ready(child, e)) else {
                        stack.extend([x, &a.node]);
                        continue;
                    };
                    meter.node().await?;
                    let offset = op.offset(&a.node, |node| {
                        let key = core::ptr::from_ref(node);
                        cache.get(&key).filter(|e| ready(key, e)).map(|e| &e.bounds)
                    });
                    // A binary node schedules its operands consecutively.
                    // Keep a completed second component through a budget
                    // interruption so it still receives its own node charge.
                    let bounds = if let Some((_, _, bounds)) = shared
                        .peer
                        .take_if(|(peer, p, _)| *peer == key && *p == precision)
                    {
                        bounds
                    } else if let Some(next) = stack.last().copied()
                        && let Node::Apply(peer, b) = next
                        && Rc::ptr_eq(&a.node, &b.node)
                        && let next_key = core::ptr::from_ref(next)
                        && schedule.precision(next_key, uniform) == precision
                        && cache
                            .get(&next_key)
                            .filter(|e| ready(next_key, e))
                            .is_none()
                        && let Some((left, right)) = op
                            .paired(*peer, &y.bounds, offset.as_ref(), cx, meter)
                            .await?
                    {
                        shared.peer = Some((next_key, precision, right));
                        left
                    } else {
                        op.evaluate_at(&y.bounds, offset.as_ref(), cx, meter)
                            .await
                            .inspect_err(|_| {
                                if let UnaryOp::Powi(n) = op
                                    && !y.bounds.contains_zero()
                                {
                                    check_overflow::<T>(cx, |c| {
                                        c.powi(closest(&y.bounds, *n < 0), *n)
                                    });
                                }
                            })?
                    };
                    let height = prior.unwrap_or_else(|| {
                        // Quarter turns establish an exact integer only after
                        // evaluation has checked and charged the argument.
                        if matches!(
                            op,
                            UnaryOp::SinQuarter(_)
                                | UnaryOp::CosQuarter(_)
                                | UnaryOp::TanQuarter(_)
                        ) {
                            Some(Rc::new(Height::exact(bounds.as_bounds().0)))
                        } else {
                            y.height
                                .as_deref()
                                .cloned()
                                .and_then(|h| h.apply(*op, key as usize))
                                .map(Rc::new)
                        }
                    });
                    (bounds, height)
                }
                Node::Combine(op, a, b) => {
                    let left = Rc::as_ptr(&a.node);
                    let right = Rc::as_ptr(&b.node);
                    let (Some(y), Some(z)) = (
                        cache.get(&left).filter(|e| ready(left, e)),
                        cache.get(&right).filter(|e| ready(right, e)),
                    ) else {
                        stack.extend([x, &b.node, &a.node]);
                        continue;
                    };
                    let displacement = x.root_displacement();
                    if let Some(arg) = displacement
                        && matches!(schedule, Schedule::Local { .. })
                        && let arg_key = core::ptr::from_ref(arg)
                        && cache.get(&arg_key).filter(|e| ready(arg_key, e)).is_none()
                    {
                        stack.extend([x, arg]);
                        continue;
                    }
                    meter.node().await?;
                    // Four bits per digit cover both radices. Allow whole
                    // limbs, then at most one product and sum above that.
                    let max_limbs = precision.div_ceil(16);
                    let power_ratio = if matches!(op, BinaryOp::Pow) {
                        b.node.ratio(cache, precision, max_limbs)
                    } else {
                        None
                    };
                    if let Some(value) =
                        power_ratio.as_ref().and_then(|r| radix_power(&y.bounds, r))
                    {
                        (Bounds::singleton(value)?, None)
                    } else if let Some(r) = &power_ratio
                        && let Some(base) = a
                            .node
                            .ratio(cache, precision, max_limbs)
                            .and_then(|x| power::reduced_base(x, r))
                    {
                        let (bounds, height) = power::enclose::<T>(&base, r, cx, meter).await?;
                        (bounds, Some(Rc::new(height)))
                    } else if let Some(r) = power_ratio
                        && let (Ok(m), Ok(n)) =
                            (i32::try_from(r.numerator()), u32::try_from(r.denominator()))
                    {
                        let mut bounds = UnaryOp::RequirePositive
                            .evaluate(&y.bounds, cx, meter)
                            .await?;
                        let mut height = y.height.as_deref().cloned();
                        if n > 1 {
                            let root = if n == 2 {
                                UnaryOp::Sqrt
                            } else {
                                UnaryOp::Root(n)
                            };
                            bounds = root.evaluate(&bounds, cx, meter).await?;
                            height = height.and_then(|h| h.apply(root, key as usize));
                        }
                        if m != 1 {
                            let power = UnaryOp::Powi(m);
                            bounds =
                                power.evaluate(&bounds, cx, meter).await.inspect_err(|_| {
                                    if !bounds.contains_zero() {
                                        check_overflow::<T>(cx, |c| {
                                            c.powi(closest(&bounds, m < 0), m)
                                        });
                                    }
                                })?;
                            height = height.and_then(|h| h.apply(power, key as usize));
                        }
                        (bounds, height.map(Rc::new))
                    } else if matches!(op, BinaryOp::Log)
                        && let Some(r) = a.node.log_ratio(&b.node).or_else(|| {
                            let x = Self::Number(a.node.ratio(cache, precision, usize::MAX)?);
                            x.log_ratio(&Self::Number(b.node.ratio(
                                cache,
                                precision,
                                usize::MAX,
                            )?))
                        })
                    {
                        (
                            Bounds::from_rational(&r, cx)?,
                            prior.unwrap_or_else(|| Some(Rc::new(Height::rational(&r)))),
                        )
                    } else {
                        let original = op
                            .evaluate(&y.bounds, &z.bounds, cx, meter)
                            .await
                            .inspect_err(|_| match op {
                                BinaryOp::Add | BinaryOp::Sub => check_sum_overflow(
                                    &y.bounds,
                                    &z.bounds,
                                    matches!(op, BinaryOp::Sub),
                                    cx,
                                ),
                                BinaryOp::Mul | BinaryOp::Div
                                    if !y.bounds.contains_zero() && !z.bounds.contains_zero() =>
                                {
                                    let a = closest(&y.bounds, false);
                                    if matches!(op, BinaryOp::Mul) {
                                        check_overflow::<T>(cx, |c| {
                                            c.mul(a, closest(&z.bounds, false))
                                        });
                                    } else {
                                        check_overflow::<T>(cx, |c| {
                                            c.div(a, closest(&z.bounds, true))
                                        });
                                    }
                                }
                                _ => {}
                            });
                        let stable = displacement.and_then(|arg| {
                            if original.as_ref().is_ok_and(Bounds::is_singleton) {
                                return None;
                            }
                            let displacement = &cache.get(&core::ptr::from_ref(arg))?.bounds;
                            root_difference::enclose(displacement, &y.bounds, &z.bounds, *cx)
                        });
                        let bounds = match (original, stable) {
                            (Ok(bounds), Some(stable)) => bounds
                                .intersection(stable)
                                .ok_or(RealError::Arithmetic(ConversionError::Invalid))?,
                            (Err(_), Some(stable)) => stable,
                            (original, None) => original?,
                        };
                        let height = prior.unwrap_or_else(|| {
                            y.height
                                .as_deref()
                                .zip(z.height.as_deref())
                                .and_then(|(a, b)| a.clone().combine(*op, b.clone()))
                                .map(Rc::new)
                        });
                        (bounds, height)
                    }
                }
            };
            if let Some(old) = cache.remove(&key) {
                bounds = old
                    .bounds
                    .intersection(bounds)
                    .ok_or(RealError::Arithmetic(ConversionError::Invalid))?;
            }
            if !bounds.is_singleton() {
                if let Some(h) = &height {
                    if let Some(exact) = h.identify(&bounds, cx) {
                        bounds = exact;
                    }
                } else if bounds.contains_zero()
                    && matches!(x, Node::Combine(BinaryOp::Add | BinaryOp::Sub, ..))
                {
                    // Allow one visit per enclosed node and the current
                    // root, plus extra shifted visits at working precision.
                    let visits = cache.len().saturating_add(1).saturating_add(precision);
                    let mut values = BTreeMap::new();
                    if x.logs_cancel(
                        visits,
                        |node| {
                            cache.get(&core::ptr::from_ref(node)).is_some_and(|entry| {
                                entry.bounds.is_singleton() && entry.bounds.contains_zero()
                            })
                        },
                        |arg| arg.ratio_with_cache(cache, precision, usize::MAX, &mut values),
                    ) {
                        bounds = Bounds::singleton(T::ZERO)?;
                    }
                }
            }
            if bounds.is_singleton() && bounds.contains_zero() {
                bounds = Bounds::singleton(T::ZERO)?;
            }
            cache.insert(
                key,
                Enclosed {
                    bounds,
                    height,
                    precision,
                    uniform: if matches!(schedule, Schedule::Uniform) {
                        precision
                    } else {
                        local::uniform_precision(x, precision, cache)
                    },
                    pass,
                },
            );
        }
        cache
            .get(&core::ptr::from_ref(self))
            .map(|entry| entry.bounds.clone())
            .ok_or(RealError::Unresolved)
    }
}

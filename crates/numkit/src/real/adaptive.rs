//! Precision control, directed stopping tests and effort accounting.

mod power;

use alloc::{collections::BTreeMap, rc::Rc, vec};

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
    /// Working precision of the latest pass, or zero before the first.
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
    progress: Progress,
    /// Optional kernel-specific term limit.
    remaining: Option<usize>,
    /// Optional cooperative checkpoint budget for one point pass.
    budget: Option<usize>,
    /// An interruption leaves the pass resumable at its current precision.
    paused: bool,
}

impl Meter {
    /// Charge one unit before entering an expensive step.
    const fn checkpoint(&mut self) -> Result<(), RealError> {
        if let Some(remaining) = &mut self.budget {
            if *remaining == 0 {
                self.paused = true;
                return Err(RealError::Unresolved);
            }
            *remaining -= 1;
        }
        Ok(())
    }

    /// Construct a meter for a stand-alone kernel.
    pub(crate) fn new(limits: Limits) -> Self {
        Self {
            remaining: Some(limits.max_terms),
            ..Self::default()
        }
    }

    /// Charge a reduction.
    pub(crate) fn halving(&mut self) -> Result<(), RealError> {
        self.checkpoint()?;
        self.progress.reductions = self
            .progress
            .reductions
            .checked_add(1)
            .ok_or(RealError::Limit)?;
        Ok(())
    }

    /// Count a logarithm reduction.
    pub(crate) fn square_root(&mut self) -> Result<(), RealError> {
        self.halving()
    }

    /// Count an uncached node.
    fn node(&mut self) -> Result<(), RealError> {
        self.checkpoint()?;
        self.progress.nodes_evaluated = self
            .progress
            .nodes_evaluated
            .checked_add(1)
            .ok_or(RealError::Limit)?;
        Ok(())
    }

    /// Count a series term.
    pub(crate) fn term(&mut self) -> Result<(), RealError> {
        self.checkpoint()?;
        if let Some(left) = &mut self.remaining {
            *left = left.checked_sub(1).ok_or(RealError::Limit)?;
        }
        self.progress.series_terms = self
            .progress
            .series_terms
            .checked_add(1)
            .ok_or(RealError::Limit)?;
        Ok(())
    }
}

/// One expression's reusable proof state. Dropping the evaluator releases
/// its cache. Cloning the expression itself does not duplicate this state.
pub struct Evaluator<T: RealEndpoint = Decimal> {
    /// Own the graph so pointer keys remain valid throughout the evaluation.
    pub(super) point: Real<T>,
    /// Enclosures and proof information keyed by immutable node identity.
    cache: BTreeMap<*const Node<T>, Enclosed<T>>,
    /// Shared results at the precision of the active pass.
    shared: SharedSeries<T>,
    /// Intersection of successful passes, before destination formatting.
    best: Option<Bounds<T>>,
    /// Progress across passes.
    meter: Meter,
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

/// Proof metadata paired with an outward enclosure.
struct Enclosed<T> {
    /// Certified interval for this node.
    bounds: Bounds<T>,
    /// Optional algebraic height.
    height: Option<Rc<Height>>,
    /// Pass precision of a non-exact enclosure.
    precision: usize,
}

/// Series results used by distinct nodes during the same pass.
struct SharedSeries<T: RealEndpoint> {
    /// First explicit π node whose enclosure is ready.
    pi: Option<*const Node<T>>,
    /// Second component of a completed paired series, awaiting its node charge.
    peer: Option<(*const Node<T>, Bounds<T>)>,
}

impl<T: RealEndpoint> Real<T> {
    /// Start a resumable evaluation without computing any digits.
    pub fn evaluator(&self) -> Evaluator<T> {
        Evaluator {
            point: self.clone(),
            cache: BTreeMap::new(),
            shared: SharedSeries {
                pi: None,
                peer: None,
            },
            best: None,
            meter: Meter::default(),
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
        let mut evaluator = self.evaluator();
        let mut work = if target.is_unlimited() {
            T::Context::UNLIMITED
        } else {
            T::Context::new(target.precision()).map_err(|_| RealError::Limit)?
        };
        let bounds = self.node.pass(
            &mut work,
            &mut evaluator.meter,
            &mut evaluator.cache,
            &mut evaluator.shared,
        )?;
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
        self.meter.progress
    }

    /// Algebraic proof metadata for the current result.
    pub(super) fn height(&self) -> Option<&Height> {
        self.cache
            .get(&Rc::as_ptr(&self.point.node))?
            .height
            .as_deref()
    }

    /// Check for a terminal failure before inspecting cached results.
    pub(super) fn check(&self) -> Result<(), RealError> {
        self.failure.map_or(Ok(()), Err)
    }

    /// Advance one pass. Start at 16 digits or bits, then double precision.
    /// A successful pass can leave a domain or rounding question open.
    ///
    /// # Errors
    ///
    /// Reports proven domain violations, representation and arithmetic errors.
    pub fn step(&mut self) -> Result<(), RealError> {
        self.check()?;
        let p = self.progress().precision;
        let next = if self.meter.paused {
            p
        } else if p == 0 {
            16
        } else {
            p.saturating_mul(2).min(T::MAX_WORK)
        };
        if next <= p && !self.meter.paused {
            return Err(RealError::Limit);
        }
        self.advance(next)
    }

    /// Attempt one pass with a budget of uncached nodes, reductions and
    /// series terms. Returns `false` on interruption. Completed nodes and
    /// prior bounds survive. The interrupted kernel restarts, so increase
    /// the budget or call [Self::step] to finish a long kernel. Individual
    /// integer operations are indivisible. This is not a wall-clock bound.
    ///
    /// # Errors
    /// Propagates terminal errors as for [Self::step].
    pub fn step_with_budget(&mut self, units: usize) -> Result<bool, RealError> {
        self.meter.budget = Some(units);
        let result = self.step();
        self.meter.budget = None;
        result?;
        Ok(!self.meter.paused)
    }

    /// Advance at a chosen working precision. Only the precision is read.
    /// Requests at or below the last precision reuse the existing work.
    ///
    /// # Errors
    ///
    /// An exact context has no finite pass precision. Other errors match [Self::step].
    pub fn refine_with(&mut self, target: &T::Context) -> Result<(), RealError> {
        self.check()?;
        if target.is_unlimited() {
            return Err(RealError::Limit);
        }
        if target.precision() <= self.progress().precision && self.meter.paused {
            return self.step();
        }
        if target.precision() <= self.progress().precision {
            return Ok(());
        }
        self.advance(target.precision())
    }

    /// Revisit uncertain nodes while retaining exact results and intersections.
    fn advance(&mut self, p: usize) -> Result<(), RealError> {
        let mut cx = T::Context::new(p).map_err(|_| RealError::Limit)?;
        if !self.meter.paused || self.meter.progress.precision != p {
            self.meter.progress.passes += 1;
            self.shared = SharedSeries {
                pi: None,
                peer: None,
            };
        }
        self.meter.paused = false;
        self.meter.progress.precision = p;
        let result =
            self.point
                .node
                .pass(&mut cx, &mut self.meter, &mut self.cache, &mut self.shared);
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
                if p < T::MAX_WORK && cx.status().contains(Status::OVERFLOW) =>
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

    /// Evaluate every node once at the precision of `cx`.
    /// Iterative postorder. All nodes stay alive under self throughout
    /// evaluation, so pointer identity suffices for the cache.
    fn pass(
        &self,
        cx: &mut T::Context,
        meter: &mut Meter,
        cache: &mut BTreeMap<*const Node<T>, Enclosed<T>>,
        shared: &mut SharedSeries<T>,
    ) -> Result<Bounds<T>, RealError> {
        let mut stack = vec![self];
        let precision = cx.precision();
        let ready =
            |entry: &&Enclosed<T>| entry.precision == precision || entry.bounds.is_singleton();
        while let Some(x) = stack.pop() {
            let key = core::ptr::from_ref(x);
            if cache.get(&key).filter(ready).is_some() {
                meter.progress.cache_hits += 1;
                continue;
            }
            // Heights depend on the graph alone. Reuse even a negative
            // result when computing a tighter enclosure on a later pass.
            let prior = cache.get(&key).map(|e| e.height.clone());
            let mut charge = || meter.node();
            let (mut bounds, height) = match x {
                Node::Number(r) => {
                    charge()?;
                    (
                        Bounds::from_rational(r, cx)?,
                        prior.unwrap_or_else(|| Some(Rc::new(Height::rational(r)))),
                    )
                }
                Node::Exact(x) => {
                    charge()?;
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
                    charge()?;
                    (
                        q.enclose(cx)?,
                        prior.unwrap_or_else(|| Height::surd(q, key as usize).map(Rc::new)),
                    )
                }
                Node::Pi => {
                    charge()?;
                    let bounds = if let Some(first) = shared.pi.and_then(|ptr| cache.get(&ptr)) {
                        first.bounds.clone()
                    } else {
                        let bounds = series::pi(cx, meter)?;
                        shared.pi = Some(key);
                        bounds
                    };
                    (bounds, None)
                }
                Node::Apply(op, a) => {
                    let Some(y) = cache.get(&Rc::as_ptr(&a.node)).filter(ready) else {
                        stack.extend([x, &a.node]);
                        continue;
                    };
                    charge()?;
                    let offset = op.offset(&a.node, |node| {
                        cache
                            .get(&core::ptr::from_ref(node))
                            .filter(ready)
                            .map(|e| &e.bounds)
                    });
                    // A binary node schedules its operands consecutively.
                    // Keep a completed second component through a budget
                    // interruption so it still receives its own node charge.
                    let bounds =
                        if let Some((_, bounds)) = shared.peer.take_if(|(peer, _)| *peer == key) {
                            bounds
                        } else if let Some(next) = stack.last().copied()
                            && let Node::Apply(peer, b) = next
                            && Rc::ptr_eq(&a.node, &b.node)
                            && cache
                                .get(&core::ptr::from_ref(next))
                                .filter(ready)
                                .is_none()
                            && let Some((left, right)) =
                                op.paired(*peer, &y.bounds, offset.as_ref(), cx, meter)?
                        {
                            shared.peer = Some((core::ptr::from_ref(next), right));
                            left
                        } else {
                            op.evaluate_at(&y.bounds, offset.as_ref(), cx, meter)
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
                    let (Some(y), Some(z)) = (
                        cache.get(&Rc::as_ptr(&a.node)).filter(ready),
                        cache.get(&Rc::as_ptr(&b.node)).filter(ready),
                    ) else {
                        stack.extend([x, &b.node, &a.node]);
                        continue;
                    };
                    charge()?;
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
                        let (bounds, height) = power::enclose::<T>(&base, r, cx, meter)?;
                        (bounds, Some(Rc::new(height)))
                    } else if let Some(r) = power_ratio
                        && let (Ok(m), Ok(n)) =
                            (i32::try_from(r.numerator()), u32::try_from(r.denominator()))
                    {
                        let mut bounds = UnaryOp::RequirePositive.evaluate(&y.bounds, cx, meter)?;
                        let mut height = y.height.as_deref().cloned();
                        if n > 1 {
                            let root = if n == 2 {
                                UnaryOp::Sqrt
                            } else {
                                UnaryOp::Root(n)
                            };
                            bounds = root.evaluate(&bounds, cx, meter)?;
                            height = height.and_then(|h| h.apply(root, key as usize));
                        }
                        if m != 1 {
                            let power = UnaryOp::Powi(m);
                            bounds = power.evaluate(&bounds, cx, meter).inspect_err(|_| {
                                if !bounds.contains_zero() {
                                    check_overflow::<T>(cx, |c| c.powi(closest(&bounds, m < 0), m));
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
                        let bounds = op.evaluate(&y.bounds, &z.bounds, cx, meter).inspect_err(
                            |_| match op {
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
                            },
                        )?;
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
                },
            );
        }
        cache
            .get(&core::ptr::from_ref(self))
            .map(|entry| entry.bounds.clone())
            .ok_or(RealError::Unresolved)
    }
}

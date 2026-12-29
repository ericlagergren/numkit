//! Precision control, directed stopping tests and effort accounting.

use alloc::{collections::BTreeMap, rc::Rc, vec};

use crate::{
    ConversionError, Decimal, FloatContext, Rounding, Status,
    real::{BinaryOp, Bounds, Node, Real, RealEndpoint, RealError, UnaryOp, series},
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
    fn satisfied(&self, bounds: &Bounds<T>, cx: &mut T::Context) -> Result<bool, RealError> {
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

/// Independent resource ceilings for one evaluation, across all passes.
/// Precision counts bits for binary bounds and decimal digits for decimal bounds.
/// Cache space counts retained enclosures, whose sizes depend on precision.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Limits {
    /// Significant digits to try first, capped at `max_precision`.
    pub initial_precision: usize,
    /// Last precision to try, within the selected context’s precision range.
    pub max_precision: usize,
    /// Maximum number of expression nodes computed.
    pub max_nodes: usize,
    /// Maximum number of series terms computed.
    pub max_terms: usize,
    /// Maximum number of retained enclosures, including the previous result.
    pub max_scratch: usize,
}

impl Limits {
    /// Begin at up to 16 significant digits. By default only the precision
    /// ceiling and the underlying implementation limits constrain the work.
    pub const fn new(max_precision: usize) -> Self {
        Self {
            initial_precision: 16,
            max_precision,
            max_nodes: usize::MAX,
            max_terms: usize::MAX,
            max_scratch: usize::MAX,
        }
    }
}

/// Argument reduction policy for [`Real::evaluate_with_reductions`].
/// Each reduction permits at most one corresponding restoration step.
/// Select trusted limits, as even one step can be costly at high precision.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ReductionLimits {
    /// Halvings per call to the exponential or paired circular/hyperbolic
    /// series, until the whole argument has magnitude at most 1/2.
    pub max_halvings: u32,
    /// Square roots per natural logarithm, until the whole argument
    /// lies in [1/2, 3/2]. Ordinary square root nodes do not count.
    pub max_square_roots: u32,
    /// Combined halvings and logarithm square roots across all nodes and
    /// precision passes. Defaults to `usize::MAX`. Zero still permits
    /// already reduced arguments.
    pub max_steps: usize,
}

impl Default for ReductionLimits {
    fn default() -> Self {
        Self {
            max_halvings: 32,
            max_square_roots: 64,
            max_steps: usize::MAX,
        }
    }
}

/// Evaluation costs. These counters describe algorithmic work, not time
/// or allocator bytes. Arithmetic inside a single operation can grow with
/// the size of the inputs and the working precision. The algebraic
/// zero and rounding boundary tests on the final result each use O(nodes)
/// temporary records at most once per evaluation. Intermediate domain
/// checks share O(nodes) such records per pass. They hold integer bounds,
/// so they do not count as enclosures.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct Work {
    /// Node evaluations started, excluding cache hits.
    pub nodes: usize,
    /// Series terms started, including the seed and the first omitted term.
    pub terms: usize,
    /// Domain subdivisions. The current point evaluator makes none.
    pub subdivisions: usize,
    /// Peak number of retained enclosures, excluding arithmetic temporaries.
    pub scratch: usize,
}

/// Reason adaptive refinement ended.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Stop {
    /// The stopping test succeeded.
    Satisfied,
    /// The precision ceiling was reached without satisfying the request.
    Precision,
    /// A node, series term, cache space or total reduction step limit
    /// prevented further work.
    Work,
    /// Evaluation or the stopping test failed.
    Error(RealError),
    /// Two purported enclosures of the same value were disjoint. Neither
    /// enclosure can be trusted and the report contains no bounds.
    Disjoint,
}

/// Outcome and diagnostics for adaptive evaluation. Only [`Stop::Satisfied`]
/// certifies the requested accuracy.
#[derive(Debug, Clone, PartialEq)]
pub struct Evaluation<T = Decimal> {
    /// Intersection of successful passes, before grid formatting.
    /// May be present even when the tolerance was missed.
    pub bounds: Option<Bounds<T>>,
    /// Significant digits in the last attempted pass, or zero before any pass.
    pub precision: usize,
    /// Number of attempted passes, including an interrupted final pass.
    pub passes: usize,
    /// Work across all attempts.
    pub work: Work,
    /// Reason evaluation ended.
    pub stop: Stop,
}

impl<T: RealEndpoint> Evaluation<T> {
    /// Extract bounds only when the requested condition was proved.
    ///
    /// # Errors
    ///
    /// An unmet precision goal gives [`RealError::Unresolved`], exhausted
    /// work gives [`RealError::Limit`] and disjoint bounds give an invalid
    /// arithmetic error. Other errors pass through unchanged.
    pub fn result(self) -> Result<Bounds<T>, RealError> {
        match self.stop {
            Stop::Satisfied => self.bounds.ok_or(RealError::Unresolved),
            Stop::Precision => Err(RealError::Unresolved),
            Stop::Work => Err(RealError::Limit),
            Stop::Error(error) => Err(error),
            Stop::Disjoint => Err(RealError::Arithmetic(ConversionError::Invalid)),
        }
    }

    /// A report with no bounds and no work.
    fn empty(stop: Stop) -> Self {
        Self {
            bounds: None,
            precision: 0,
            passes: 0,
            work: Work::default(),
            stop,
        }
    }

    /// Tighten the retained bounds by those of the current pass.
    fn intersect(&mut self, current: Bounds<T>) -> Result<&Bounds<T>, Stop> {
        self.bounds = match self.bounds.take() {
            Some(previous) => previous.intersection(current),
            None => Some(current),
        };
        self.bounds.as_ref().ok_or(Stop::Disjoint)
    }
}

/// Adaptive evaluation and reduction steps started, including any
/// interrupted final pass. Cache hits consume no steps.
#[derive(Debug, Clone, PartialEq)]
#[must_use]
pub struct ReductionEvaluation<T = Decimal> {
    /// Usual accuracy, stopping reason and work diagnostics.
    pub evaluation: Evaluation<T>,
    /// Halvings started by exponential and paired series.
    pub halvings: usize,
    /// Square roots started by logarithm reduction.
    pub square_roots: usize,
}

/// Counters are charged before starting each unit of work. A budget
/// failure must remain distinct from a kernel's own implementation limit.
#[derive(Debug)]
pub struct Meter {
    /// Budgets for nodes, terms and scratch space.
    limits: Limits,
    /// Budgets for argument reduction.
    reductions: ReductionLimits,
    /// Halvings started so far.
    halvings: usize,
    /// Square roots started so far by logarithm reduction.
    square_roots: usize,
    /// Nodes and series terms started so far.
    work: Work,
    /// Whether a budget here caused the last failure.
    exhausted: bool,
}

impl Meter {
    /// Start counting with the default reduction limits.
    pub(crate) fn new(limits: Limits) -> Self {
        Self::with_reductions(limits, ReductionLimits::default())
    }

    /// Start counting with the given reduction limits.
    fn with_reductions(limits: Limits, reductions: ReductionLimits) -> Self {
        Self {
            limits,
            reductions,
            halvings: 0,
            square_roots: 0,
            work: Work::default(),
            exhausted: false,
        }
    }

    /// The limits on argument reduction.
    pub(crate) const fn reductions(&self) -> ReductionLimits {
        self.reductions
    }

    /// Fail if no reduction step remains.
    /// Check before incrementing either counter, including at usize::MAX.
    const fn check_step(&mut self) -> Result<(), RealError> {
        if self.halvings >= self.reductions.max_steps.saturating_sub(self.square_roots) {
            self.exhausted = true;
            return Err(RealError::Limit);
        }
        Ok(())
    }

    /// Charge one halving.
    pub(crate) fn halving(&mut self) -> Result<(), RealError> {
        self.check_step()?;
        self.halvings += 1;
        Ok(())
    }

    /// Charge one square root.
    pub(crate) fn square_root(&mut self) -> Result<(), RealError> {
        self.check_step()?;
        self.square_roots += 1;
        Ok(())
    }

    /// Charge one node while `retained` results are held.
    const fn node(&mut self, retained: usize) -> Result<(), RealError> {
        if self.work.nodes >= self.limits.max_nodes || retained >= self.limits.max_scratch {
            self.exhausted = true;
            return Err(RealError::Limit);
        }
        self.work.nodes += 1;
        Ok(())
    }

    /// Charge one series term.
    pub(crate) const fn term(&mut self) -> Result<(), RealError> {
        if self.work.terms >= self.limits.max_terms {
            self.exhausted = true;
            return Err(RealError::Limit);
        }
        self.work.terms += 1;
        Ok(())
    }
}

impl<T: RealEndpoint> Real<T> {
    /// Evaluate the expression once at the supplied precision. Return
    /// directed bounds, including when they leave the sign undecided.
    /// No precision doubling or width target is used. Known identities and
    /// the algebraic zero test apply to the result. A proved zero can
    /// also settle a root, logarithm or division domain check.
    ///
    /// Intermediate bounds use the full exponent range at this precision.
    /// The final projection uses the supplied exponent limits. Flags and
    /// traps stay local. An unlimited context requests exact arithmetic,
    /// which can reject repeating fractions and irrational roots.
    ///
    /// The reduction counters may reach their type limits. Choose input
    /// sizes carefully, since even one pass can exhaust time or memory.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] for a proved domain error and
    /// [`RealError::Unresolved`] when an intermediate domain cannot be
    /// decided at this precision. Propagates arithmetic and kernel limits.
    ///
    /// ```
    /// use numkit::{Context, Decimal, real::DecimalReal};
    /// let x = DecimalReal::from(2).sqrt();
    /// let bounds = x.bounds_with(&Context::new(3)?)?;
    /// let (lo, hi) = bounds.as_bounds();
    /// assert_eq!(lo, &Decimal::new(141, 2));
    /// assert_eq!(hi, &Decimal::new(142, 2));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn bounds_with(&self, cx: &T::Context) -> Result<Bounds<T>, RealError> {
        let mut work = if cx.is_unlimited() {
            T::Context::UNLIMITED
        } else {
            T::Context::new(cx.precision()).map_err(|_| RealError::Limit)?
        };
        let mut meter = Meter::with_reductions(
            Limits::new(cx.precision()),
            ReductionLimits {
                max_halvings: u32::MAX,
                max_square_roots: u32::MAX,
                max_steps: usize::MAX,
            },
        );
        let ordinary = self
            .node
            .pass(&mut work, &mut meter, &mut BTreeMap::new(), 0)?;
        let result = super::separation::zero_test(&self.node)(ordinary);
        let mut output = *cx;
        Ok(result.round_with(&mut output)?)
    }

    /// Refine unformatted bounds until the accuracy goal is proved or a
    /// limit is reached. Invalid tolerances report [`ConversionError::Invalid`]
    /// inside [`RealError::Arithmetic`]. Precision doubles up to the ceiling.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Accuracy, Limits, DecimalReal, Stop};
    ///
    /// let goal = Accuracy::mixed(Decimal::new(1, 30), Decimal::new(1, 20));
    /// let report = DecimalReal::from(2).sqrt().evaluate(goal, Limits::new(64));
    /// assert_eq!(report.stop, Stop::Satisfied);
    /// assert!(report.passes > 1);
    /// ```
    pub fn evaluate(&self, goal: Accuracy<T>, limits: Limits) -> Evaluation<T> {
        self.evaluate_with_reductions(goal, limits, ReductionLimits::default())
            .evaluation
    }

    /// Like [`Self::evaluate`], with configurable argument reduction.
    /// The default permits 32 halvings or 64 square roots per series call.
    /// A proved excess over a per-call limit gives
    /// `Stop::Error(RealError::Limit)`. Exhausting the total step budget
    /// gives [`Stop::Work`] and retains any bounds from earlier passes.
    /// Larger reduction limits may also need higher working precision.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Accuracy, Limits, DecimalReal, ReductionLimits, Stop};
    ///
    /// let angle = DecimalReal::try_from(Decimal::from(1u64 << 32))?;
    /// let goal = Accuracy::absolute(Decimal::new(1, 12));
    /// let limits = Limits { initial_precision: 64, ..Limits::new(64) };
    /// let policy = ReductionLimits {
    ///     max_halvings: 33, max_steps: 33, ..ReductionLimits::default()
    /// };
    /// let run = angle.sin().evaluate_with_reductions(goal, limits, policy);
    /// assert_eq!(run.evaluation.stop, Stop::Satisfied);
    /// assert_eq!((run.halvings, run.square_roots), (33, 0));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn evaluate_with_reductions(
        &self,
        goal: Accuracy<T>,
        limits: Limits,
        reductions: ReductionLimits,
    ) -> ReductionEvaluation<T> {
        let mut meter = Meter::with_reductions(limits, reductions);
        let evaluation = if [&goal.absolute, &goal.relative]
            .into_iter()
            .any(|x| !x.is_finite() || x < &T::ZERO)
        {
            Evaluation::empty(Stop::Error(RealError::Arithmetic(ConversionError::Invalid)))
        } else {
            self.node
                .drive(&mut meter, |bounds, cx| goal.satisfied(bounds, cx))
        };
        ReductionEvaluation {
            evaluation,
            halvings: meter.halvings,
            square_roots: meter.square_roots,
        }
    }
}

/// The zero sign of a shared square, possibly with one explicit negation.
/// Equal interval endpoints alone do not establish this relationship.
fn square_zero_is_negative<T: RealEndpoint>(a: &Real<T>, b: &Real<T>) -> Option<bool> {
    if Rc::ptr_eq(&a.node, &b.node) {
        return Some(false);
    }
    for (x, y) in [(a, b), (b, a)] {
        if let Node::Apply(UnaryOp::Neg, v) = &*x.node
            && Rc::ptr_eq(&v.node, &y.node)
        {
            return Some(true);
        }
    }
    None
}

impl<T: RealEndpoint> Node<T> {
    /// Stop as soon as a decision is certified on the unformatted bounds.
    pub(crate) fn refine(
        &self,
        limits: Limits,
        mut accept: impl FnMut(&Bounds<T>) -> Result<bool, RealError>,
    ) -> Evaluation<T> {
        self.drive(&mut Meter::new(limits), |bounds, _| accept(bounds))
    }

    /// Raise the precision until `accept` returns true or a limit stops it.
    fn drive(
        &self,
        meter: &mut Meter,
        mut accept: impl FnMut(&Bounds<T>, &mut T::Context) -> Result<bool, RealError>,
    ) -> Evaluation<T> {
        let limits = meter.limits;
        if limits.initial_precision == 0 || T::Context::new(limits.max_precision).is_err() {
            return Evaluation::empty(Stop::Error(RealError::Limit));
        }
        let mut p = limits.initial_precision.min(limits.max_precision);
        let mut report = Evaluation::empty(Stop::Precision);
        let mut cache = BTreeMap::new();
        let mut narrow = super::separation::zero_test(self);
        report.stop = loop {
            let Ok(mut cx) = T::Context::new(p) else {
                break Stop::Error(RealError::Limit);
            };
            report.precision = p;
            report.passes += 1;
            match self.pass(
                &mut cx,
                meter,
                &mut cache,
                usize::from(report.bounds.is_some()),
            ) {
                Ok(current) => match report
                    .intersect(narrow(current))
                    .and_then(|bounds| accept(bounds, &mut cx).map_err(Stop::Error))
                {
                    Ok(true) => break Stop::Satisfied,
                    Ok(false) => {}
                    Err(stop) => break stop,
                },
                Err(_) if meter.exhausted => break Stop::Work,
                Err(RealError::Unresolved) => {}
                // A coarse outward endpoint can carry past Emax even
                // when the exact value fits. Retry only arithmetic
                // overflow, preserving the range error at the ceiling.
                Err(RealError::Arithmetic(ConversionError::Range))
                    if p < limits.max_precision && cx.status().contains(Status::OVERFLOW) => {}
                Err(error) => break Stop::Error(error),
            }
            if p == limits.max_precision {
                break Stop::Precision;
            }
            p = p.saturating_mul(2).min(limits.max_precision);
            // Only singleton enclosures meet every later precision request.
            cache.retain(|_, bounds| bounds.is_singleton());
        };
        report.work = meter.work;
        report
    }

    /// Evaluate every node once at the precision of `cx`.
    /// Iterative postorder. All nodes stay alive under self throughout
    /// evaluation, so pointer identity suffices for the cache.
    fn pass(
        &self,
        cx: &mut T::Context,
        meter: &mut Meter,
        cache: &mut BTreeMap<*const Node<T>, Bounds<T>>,
        previous: usize,
    ) -> Result<Bounds<T>, RealError> {
        let mut domain_zero = super::separation::domain_test();
        let mut stack = vec![self];
        // Remember the cache key only for this precision pass.
        let mut pi = None;
        while let Some(x) = stack.pop() {
            let mut key = core::ptr::from_ref(x);
            if cache.contains_key(&key) {
                continue;
            }
            let scratch = cache.len() + previous;
            let mut charge = || meter.node(scratch);
            let result = match x {
                // A domain check can tighten the cached operand. Other
                // unary operations need only an immutable borrow.
                Node::Apply(
                    op @ (UnaryOp::Sqrt | UnaryOp::Ln | UnaryOp::ExpLn | UnaryOp::NthRoot(1..)),
                    a,
                ) => {
                    let Some(y) = cache.get_mut(&Rc::as_ptr(&a.node)) else {
                        stack.extend([x, &a.node]);
                        continue;
                    };
                    charge()?;
                    if domain_zero(&a.node, y) {
                        // The shared-square shortcut consults the original
                        // radicand too. Preserve both possible signs of zero.
                        *y = Bounds::new(-T::ZERO, T::ZERO)?;
                    }
                    op.evaluate(y, cx, meter)?
                }
                Node::Number(r) => {
                    charge()?;
                    Bounds::from_rational(r, cx)?
                }
                Node::Exact(x) => {
                    charge()?;
                    // Increasing precision cannot extend the normal range.
                    if !x.is_zero() && x.adjusted() > cx.exponents().1 {
                        return Err(RealError::Arithmetic(ConversionError::Range));
                    }
                    Bounds::singleton(x.clone())?.round_with(cx)?
                }
                Node::Surd(q) => {
                    charge()?;
                    q.enclose(cx)?
                }
                Node::Pi => {
                    charge()?;
                    if let Some(first) = pi.and_then(|ptr| cache.get(&ptr)) {
                        first.clone()
                    } else {
                        pi = Some(key);
                        series::pi(cx, meter)?
                    }
                }
                Node::Apply(op, a) => {
                    let Some(y) = cache.get(&Rc::as_ptr(&a.node)) else {
                        stack.extend([x, &a.node]);
                        continue;
                    };
                    charge()?;
                    let offset = op.offset(&a.node, |node| cache.get(&core::ptr::from_ref(node)));
                    // A binary node schedules its left and right operands
                    // consecutively. Only reuse the other component for the
                    // very next node, after their shared input succeeded.
                    if let Some(next) = stack.last().copied()
                        && let Node::Apply(peer, b) = next
                        && Rc::ptr_eq(&a.node, &b.node)
                        && !cache.contains_key(&core::ptr::from_ref(next))
                        && let Some((left, right)) =
                            op.paired(*peer, y, offset.as_ref(), cx, meter)?
                    {
                        // Store and charge in ordinary postorder. If there is
                        // no room for the second result, the first still counts.
                        cache.insert(key, left);
                        let retained = cache.len() + previous;
                        meter.work.scratch = meter.work.scratch.max(retained);
                        meter.node(retained)?;
                        key = core::ptr::from_ref(next);
                        right
                    } else {
                        op.evaluate_at(y, offset.as_ref(), cx, meter)?
                    }
                }
                Node::Combine(op, a, b) => {
                    let (Some(y), Some(z)) = (
                        cache.get(&Rc::as_ptr(&a.node)),
                        cache.get(&Rc::as_ptr(&b.node)),
                    ) else {
                        stack.extend([x, &b.node, &a.node]);
                        continue;
                    };
                    charge()?;
                    if matches!(op, BinaryOp::Div) && domain_zero(&b.node, z) {
                        return Err(RealError::Domain);
                    }
                    if matches!(op, BinaryOp::Mul)
                        && let (Node::Apply(UnaryOp::Sqrt, u), Node::Apply(UnaryOp::Sqrt, v)) =
                            (&*a.node, &*b.node)
                        && Rc::ptr_eq(&u.node, &v.node)
                        && let Some(radicand) = cache.get(&Rc::as_ptr(&u.node))
                    {
                        // Both square roots succeeded, proving the domain.
                        // Either sign of zero squares to positive zero.
                        let (lo, hi) = radicand.as_bounds();
                        Bounds::new(lo.abs(), hi.abs())?
                    } else if matches!(op, BinaryOp::Mul)
                        && y.contains_zero()
                        && z.contains_zero()
                        && let Some(negative) = square_zero_is_negative(a, b)
                        && (y.is_singleton() || z.is_singleton() || domain_zero(&a.node, y))
                    {
                        // Both children succeeded. Use the ordinary product's
                        // quanta for zero points, and leave the operands alone:
                        // another use of x may still need either zero sign.
                        let square = if y.is_singleton() && z.is_singleton() {
                            let (lo, hi) = y.mul_with(z, cx)?.into_bounds();
                            Bounds::new(lo.abs(), hi.abs())?
                        } else {
                            Bounds::singleton(T::ZERO)?
                        };
                        if negative { square.try_neg()? } else { square }
                    } else {
                        op.evaluate(y, z, cx, meter)?
                    }
                }
            };
            cache.insert(key, result);
            meter.work.scratch = meter.work.scratch.max(cache.len() + previous);
        }
        let ordinary = cache
            .remove(&core::ptr::from_ref(self))
            .ok_or(RealError::Unresolved)?;
        // The symbolic test depends only on the original expression.
        // Try it once at the root, after the first successful pass.
        if previous == 0
            && !ordinary.is_singleton()
            && ordinary.contains_zero()
            && super::log_sum::cancels(self)
        {
            return Ok(Bounds::new(-T::ZERO, T::ZERO).unwrap_or(ordinary));
        }
        Ok(ordinary)
    }
}

#[cfg(test)]
mod tests {
    use super::{Bounds, Decimal, Evaluation, Limits, Meter, RealError, Stop};

    #[test]
    fn combined_steps_stop_before_counter_overflow() {
        let mut meter = Meter::new(Limits::new(16));
        meter.halvings = usize::MAX - 2;
        meter.square_roots = 1;
        assert_eq!(meter.square_root(), Ok(()));
        assert_eq!(meter.halving(), Err(RealError::Limit));
        assert_eq!(meter.square_root(), Err(RealError::Limit));
        assert!(meter.exhausted);
        assert_eq!((meter.halvings, meter.square_roots), (usize::MAX - 2, 2));
    }

    #[test]
    fn disjoint_enclosures_cannot_certify_anything() -> Result<(), RealError> {
        let mut report = Evaluation::empty(Stop::Precision);
        let left = Bounds::new(Decimal::from(1), Decimal::from(3))?;
        let right = Bounds::new(Decimal::from(2), Decimal::from(4))?;
        let common = Bounds::new(Decimal::from(2), Decimal::from(3))?;
        report.bounds = Some(left);
        assert_eq!(report.intersect(right), Ok(&common));
        assert_eq!(
            report.intersect(Bounds::singleton(Decimal::ZERO)?),
            Err(Stop::Disjoint)
        );
        assert!(report.bounds.is_none());
        Ok(())
    }
}

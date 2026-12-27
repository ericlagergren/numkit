//! Precision control, directed stopping tests and effort accounting.

use alloc::{collections::BTreeMap, rc::Rc, vec};

use numkit::{Context, ConversionError, Decimal, Rounding, Status};

use crate::{Bounds, Node, Real, RealError, series};

/// A bound on the full width of an enclosure, with finite nonnegative
/// tolerances. Two zero tolerances request an exact singleton.
#[derive(Debug, Clone, PartialEq)]
pub struct Accuracy {
    absolute: Decimal,
    relative: Decimal,
}

impl Accuracy {
    /// Require width at most `tolerance`.
    pub const fn absolute(tolerance: Decimal) -> Self {
        Self::mixed(tolerance, Decimal::ZERO)
    }

    /// Require width at most `tolerance` times the least possible magnitude.
    /// An enclosure containing zero must therefore be a singleton.
    pub const fn relative(tolerance: Decimal) -> Self {
        Self::mixed(Decimal::ZERO, tolerance)
    }

    /// Require width at most `absolute + relative * min_abs(bounds)`.
    pub const fn mixed(absolute: Decimal, relative: Decimal) -> Self {
        Self { absolute, relative }
    }

    fn satisfied(&self, bounds: &Bounds, cx: &mut Context) -> Result<bool, RealError> {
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
            hi.abs()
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
/// Cache space counts retained enclosures, whose sizes depend on precision.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Limits {
    /// Significant digits to try first, capped at `max_precision`.
    pub initial_precision: usize,
    /// Last precision to try, in `1..=Context::MAX_PRECISION`.
    pub max_precision: usize,
    /// Per-call halving budget for exponential and trigonometric arguments.
    pub max_halvings: usize,
    /// Per-call square root budget for logarithm reduction.
    pub max_square_roots: usize,
    /// Maximum number of expression nodes computed.
    pub max_nodes: usize,
    /// Maximum number of series terms computed.
    pub max_terms: usize,
    /// Maximum number of retained enclosures, including the previous result.
    pub max_scratch: usize,
}

impl Limits {
    /// Begin at up to 16 significant digits. Allow 32 halvings and 64
    /// square roots per argument reduction by default.
    pub const fn new(max_precision: usize) -> Self {
        Self {
            initial_precision: 16,
            max_precision,
            max_halvings: 32,
            max_square_roots: 64,
            max_nodes: usize::MAX,
            max_terms: usize::MAX,
            max_scratch: usize::MAX,
        }
    }
}

/// Evaluation costs. These counters describe algorithmic work, not time
/// or allocator bytes. Arithmetic inside a single operation can grow with
/// the size of the inputs and the working precision.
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
    /// A node, series term or cache space limit prevented further work.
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
pub struct Evaluation {
    /// Intersection of successful passes, before decimal grid formatting.
    /// May be present even when the tolerance was missed.
    pub bounds: Option<Bounds>,
    /// Significant digits in the last attempted pass, or zero before any pass.
    pub precision: usize,
    /// Number of attempted passes, including an interrupted final pass.
    pub passes: usize,
    /// Work across all attempts.
    pub work: Work,
    /// Reason evaluation ended.
    pub stop: Stop,
}

impl Evaluation {
    /// Extract bounds only when the requested condition was proved.
    ///
    /// # Errors
    ///
    /// An unmet precision goal gives [`RealError::Unresolved`], exhausted
    /// work gives [`RealError::Limit`] and disjoint bounds give an invalid
    /// arithmetic error. Other errors pass through unchanged.
    pub fn result(self) -> Result<Bounds, RealError> {
        match self.stop {
            Stop::Satisfied => self.bounds.ok_or(RealError::Unresolved),
            Stop::Precision => Err(RealError::Unresolved),
            Stop::Work => Err(RealError::Limit),
            Stop::Error(error) => Err(error),
            Stop::Disjoint => Err(RealError::Arithmetic(ConversionError::Invalid)),
        }
    }

    fn empty(stop: Stop) -> Self {
        Self {
            bounds: None,
            precision: 0,
            passes: 0,
            work: Work::default(),
            stop,
        }
    }

    fn intersect(&mut self, current: Bounds) -> Result<&Bounds, Stop> {
        self.bounds = match self.bounds.take() {
            Some(previous) => previous.intersection(current),
            None => Some(current),
        };
        self.bounds.as_ref().ok_or(Stop::Disjoint)
    }
}

/// Counters are charged before starting each unit of work. A budget
/// failure must remain distinct from a kernel's own implementation limit.
pub(crate) struct Meter {
    pub(crate) limits: Limits,
    work: Work,
    exhausted: bool,
}

impl Meter {
    pub(crate) fn new(limits: Limits) -> Self {
        Self {
            limits,
            work: Work::default(),
            exhausted: false,
        }
    }

    fn node(&mut self, retained: usize) -> Result<(), RealError> {
        if self.work.nodes >= self.limits.max_nodes || retained >= self.limits.max_scratch {
            self.exhausted = true;
            return Err(RealError::Limit);
        }
        self.work.nodes += 1;
        Ok(())
    }

    pub(crate) fn term(&mut self) -> Result<(), RealError> {
        if self.work.terms >= self.limits.max_terms {
            self.exhausted = true;
            return Err(RealError::Limit);
        }
        self.work.terms += 1;
        Ok(())
    }
}

impl Real {
    /// Refine unformatted bounds until the accuracy goal is proved or a
    /// limit is reached. Invalid tolerances report [`ConversionError::Invalid`]
    /// inside [`RealError::Arithmetic`]. Precision doubles up to the ceiling.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit_real::{Accuracy, Limits, Real, Stop};
    ///
    /// let goal = Accuracy::mixed(Decimal::new(1, 30), Decimal::new(1, 20));
    /// let report = Real::from(2).sqrt().evaluate(goal, Limits::new(64));
    /// assert_eq!(report.stop, Stop::Satisfied);
    /// assert!(report.passes > 1);
    /// ```
    pub fn evaluate(&self, goal: Accuracy, limits: Limits) -> Evaluation {
        if [&goal.absolute, &goal.relative]
            .into_iter()
            .any(|x| !x.is_finite() || x < &Decimal::ZERO)
        {
            return Evaluation::empty(Stop::Error(RealError::Arithmetic(ConversionError::Invalid)));
        }
        self.node
            .drive(limits, |bounds, cx| goal.satisfied(bounds, cx))
    }
}

impl Node {
    /// Stop as soon as a decision is certified on the unformatted bounds.
    pub(crate) fn refine(
        &self,
        limits: Limits,
        mut accept: impl FnMut(&Bounds) -> Result<bool, RealError>,
    ) -> Evaluation {
        self.drive(limits, |bounds, _| accept(bounds))
    }

    fn drive(
        &self,
        limits: Limits,
        mut accept: impl FnMut(&Bounds, &mut Context) -> Result<bool, RealError>,
    ) -> Evaluation {
        if limits.initial_precision == 0 || Context::new(limits.max_precision).is_err() {
            return Evaluation::empty(Stop::Error(RealError::Limit));
        }
        let mut p = limits.initial_precision.min(limits.max_precision);
        let mut meter = Meter::new(limits);
        let mut report = Evaluation::empty(Stop::Precision);
        let mut cache = BTreeMap::new();
        report.stop = loop {
            let Ok(mut cx) = Context::new(p) else {
                break Stop::Error(RealError::Limit);
            };
            report.precision = p;
            report.passes += 1;
            match self.pass(
                &mut cx,
                &mut meter,
                &mut cache,
                usize::from(report.bounds.is_some()),
            ) {
                Ok(current) => match report
                    .intersect(current)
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

    // Iterative postorder. All nodes stay alive under self throughout
    // evaluation, so pointer identity suffices for the cache.
    fn pass(
        &self,
        cx: &mut Context,
        meter: &mut Meter,
        cache: &mut BTreeMap<*const Node, Bounds>,
        previous: usize,
    ) -> Result<Bounds, RealError> {
        let mut stack = vec![self];
        while let Some(x) = stack.pop() {
            let key = core::ptr::from_ref(x);
            if cache.contains_key(&key) {
                continue;
            }
            let mut charge = || meter.node(cache.len() + previous);
            let result = match x {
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
                    series::pi(cx, meter)?
                }
                Node::Apply(op, a) => {
                    let Some(y) = cache.get(&Rc::as_ptr(&a.node)) else {
                        stack.extend([x, &a.node]);
                        continue;
                    };
                    charge()?;
                    op(y, cx, meter)?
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
                    op(y, z, cx, meter)?
                }
            };
            cache.insert(key, result);
            meter.work.scratch = meter.work.scratch.max(cache.len() + previous);
        }
        cache
            .remove(&core::ptr::from_ref(self))
            .ok_or(RealError::Unresolved)
    }
}

#[cfg(test)]
mod tests {
    use super::{Bounds, Decimal, Evaluation, RealError, Stop};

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

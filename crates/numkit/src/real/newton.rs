//! Scalar interval Newton contraction on one closed decimal interval.

use crate::{
    Context, ConversionError, Decimal,
    real::{Bounds, RealError},
};

/// What interval Newton established about the **original** domain.
/// The conclusions depend on the callback contract of [`interval_newton`].
#[derive(Debug, Clone, PartialEq)]
pub enum NewtonOutcome {
    /// Exactly one distinct real root exists. It lies in these bounds.
    /// Check [`NewtonReport::stop`] separately for the requested width.
    Certified(Bounds),
    /// No root exists.
    Excluded,
    /// These bounds retain every possible root. There may be none,
    /// one, or several. Even a singleton here need not contain a root.
    Unresolved(Bounds),
}

/// Why interval Newton stopped. Only [`NewtonStop::Tolerance`] guarantees
/// both existence and uniqueness and the requested enclosure width.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NewtonStop {
    /// A unique root was certified within the requested absolute width.
    Tolerance,
    /// The function enclosure excludes zero.
    RangeExcludesZero,
    /// The Newton image is disjoint from the remaining interval.
    Disjoint,
    /// Division by the derivative enclosure would include a zero divisor.
    DerivativeContainsZero,
    /// The interval could not be narrowed further at this precision.
    Stalled,
    /// The step budget was exhausted.
    Limit,
}

/// Outcome and work used by [`interval_newton`].
#[derive(Debug, Clone, PartialEq)]
#[must_use]
pub struct NewtonReport {
    /// Root certificate, exclusion or remaining candidates.
    pub outcome: NewtonOutcome,
    /// Number of steps started, including a final inconclusive step.
    pub steps: u32,
    /// The stopping test or limit reached.
    pub stop: NewtonStop,
}

impl NewtonReport {
    /// Report a remaining interval.
    const fn retained(x: Bounds, certified: bool, steps: u32, stop: NewtonStop) -> Self {
        Self {
            outcome: if certified {
                NewtonOutcome::Certified(x)
            } else {
                NewtonOutcome::Unresolved(x)
            },
            steps,
            stop,
        }
    }

    /// Report that no root exists.
    fn excluded(certified: bool, steps: u32, stop: NewtonStop) -> Result<Self, RealError> {
        if certified {
            // A valid enclosure cannot exclude a previously proved root.
            return Err(ConversionError::Invalid.into());
        }
        Ok(Self {
            outcome: NewtonOutcome::Excluded,
            steps,
            stop,
        })
    }
}

/// Refine a candidate interval for a zero of one continuously differentiable
/// real function. No sign change at the supplied endpoints is required.
///
/// For **every** closed subinterval `x` of `domain`, including singletons,
/// `function(x, cx)` and `derivative(x, cx)` must enclose all values of
/// the same function and its derivative throughout `x`. Use outward
/// interval arithmetic. Return an error if the bounds cannot be justified.
/// The solver cannot verify this contract. A discontinuity, a point sample
/// in place of a range, or incorrect derivative bounds can invalidate a
/// certificate or an exclusion.
///
/// Each step checks the function range, then uses a point m in the current
/// interval X and a derivative enclosure D excluding zero. Every root in X
/// belongs to N = m − F({m}) / D by the mean value theorem. Strict inclusion
/// of N in the interior of X proves existence and uniqueness. Otherwise
/// intersect X with N to retain all candidates. An exact zero at m and a
/// nonzero derivative bound also certify a unique root, as does an exact
/// zero on a singleton candidate. Shrinking alone proves no existence.
///
/// Each callback gets a fresh context at `precision` significant digits.
/// Each step calls `function` at most twice and `derivative` at most once.
/// Zero steps perform no callbacks. Work inside a callback is up to the
/// caller. A certificate survives subsequent stalls or budget exhaustion.
/// Check [`NewtonStop::Tolerance`] for an absolute width at most `tolerance`.
///
/// ```
/// use numkit::Decimal;
/// use numkit::real::{Bounds, NewtonOutcome, NewtonStop, interval_newton};
///
/// let two = Bounds::singleton(Decimal::from(2))?;
/// let domain = Bounds::new(Decimal::ONE, Decimal::from(2))?;
/// let report = interval_newton(
///     &domain, 32, &Decimal::new(1, 24), 10,
///     |x, mut cx| Ok(x.square_with(&mut cx)?.sub_with(&two, &mut cx)?),
///     |x, mut cx| Ok(x.add_with(x, &mut cx)?),
/// )?;
/// assert!(matches!(report.outcome, NewtonOutcome::Certified(_)));
/// assert_eq!(report.stop, NewtonStop::Tolerance);
/// # Ok::<(), numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// Rejects invalid precision or a negative or nonfinite tolerance. Returns
/// [`ConversionError::Invalid`] inside [`RealError::Arithmetic`] for detected
/// contradictions between enclosures. Propagates callback and arithmetic
/// errors, including an excessive exponent span in the midpoint calculation.
pub fn interval_newton(
    domain: &Bounds,
    precision: usize,
    tolerance: &Decimal,
    max_steps: u32,
    mut function: impl FnMut(&Bounds, Context) -> Result<Bounds, RealError>,
    mut derivative: impl FnMut(&Bounds, Context) -> Result<Bounds, RealError>,
) -> Result<NewtonReport, RealError> {
    let context = Context::new(precision).map_err(|_| RealError::Limit)?;
    if !tolerance.is_finite() {
        return Err(ConversionError::NonFinite.into());
    }
    if *tolerance < Decimal::ZERO {
        return Err(ConversionError::Invalid.into());
    }
    let mut cx = context;
    let mut x = domain.clone();
    let mut certified = false;
    for steps in 1..=max_steps {
        let range = function(&x, context)?;
        if !range.contains_zero() {
            return NewtonReport::excluded(certified, steps, NewtonStop::RangeExcludesZero);
        }
        if x.is_singleton() {
            let exact = certified || range.is_singleton();
            let stop = if exact {
                NewtonStop::Tolerance
            } else {
                NewtonStop::Stalled
            };
            return Ok(NewtonReport::retained(x, exact, steps, stop));
        }
        let slope = derivative(&x, context)?;
        if slope.contains_zero() {
            return Ok(NewtonReport::retained(
                x,
                certified,
                steps,
                NewtonStop::DerivativeContainsZero,
            ));
        }
        if range.is_singleton() {
            // The function cannot be identically zero on a nontrivial
            // interval while its derivative excludes zero.
            return Err(ConversionError::Invalid.into());
        }
        let m = midpoint(&x, &mut cx)?;
        let value = range
            .intersection(function(&m, context)?)
            .ok_or(ConversionError::Invalid)?;
        if value.contains_zero() && value.is_singleton() {
            return Ok(NewtonReport::retained(
                m,
                true,
                steps,
                NewtonStop::Tolerance,
            ));
        }
        let image = m.sub_with(&value.div_with(&slope, &mut cx)?, &mut cx)?;
        let (a, b) = x.as_bounds();
        let (l, h) = image.as_bounds();
        // Test the original Newton image. The intersection can be narrow
        // even when it only touches the boundary of X.
        certified |= a < l && h < b;
        let Some(next) = x.clone().intersection(image) else {
            return NewtonReport::excluded(certified, steps, NewtonStop::Disjoint);
        };
        if certified && (next.is_singleton() || next.width_with(&mut cx)? <= *tolerance) {
            return Ok(NewtonReport::retained(
                next,
                true,
                steps,
                NewtonStop::Tolerance,
            ));
        }
        if next == x {
            return Ok(NewtonReport::retained(
                x,
                certified,
                steps,
                NewtonStop::Stalled,
            ));
        }
        x = next;
    }
    Ok(NewtonReport::retained(
        x,
        certified,
        max_steps,
        NewtonStop::Limit,
    ))
}

/// A rounded mean may lie outside an interval supplied with more digits
/// than the working precision. The mean value theorem needs m in X, but
/// allows either endpoint. Never enlarge the caller's domain to fit m.
pub(crate) fn midpoint<T: crate::real::RealEndpoint>(
    x: &Bounds<T>,
    cx: &mut T::Context,
) -> Result<Bounds<T>, RealError> {
    let (a, b) = x.as_bounds();
    let m = crate::FloatContext::midpoint(cx, &[a.clone(), b.clone()])?;
    if !m.is_finite() {
        return Err(ConversionError::Range.into());
    }
    let m = if m < *a {
        a.clone()
    } else if m > *b {
        b.clone()
    } else {
        m
    };
    Ok(Bounds::singleton(m)?)
}

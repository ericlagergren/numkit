//! Nested double-exponential quadrature on a finite interval.

use super::MATH_PLACES;
use crate::{Context, ConversionError, Decimal, DecimalDot, Status};

/// Why [`Decimal::tanh_sinh`] stopped.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum TanhSinhStop {
    /// Equal limits give an exact zero without sampling.
    ZeroWidth,
    /// Two successive grid changes and both error indicators met the tolerance.
    /// This is a heuristic stopping test.
    Converged,
    /// The evaluation budget would be exceeded.
    EvaluationLimit,
    /// The requested number of grid halvings was completed.
    RefinementLimit,
    /// A node was no longer strictly interior, or the estimated arithmetic
    /// noise exceeded the tolerance after the grid stabilized.
    Resolution,
    /// The outermost weighted samples were still too large at the cutoff.
    Tail,
}

/// Diagnostics from [`Decimal::tanh_sinh`]. Numerical estimates carry no
/// guarantee of containment or correct rounding.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct TanhSinhReport {
    /// Last complete grid estimate, or `None` before the first complete grid.
    pub estimate: Option<Decimal>,
    /// Absolute change between the last two complete grid estimates,
    /// before rounding the answer to the requested precision.
    pub change: Option<Decimal>,
    /// Sum of the two absolute weighted samples at the truncation point.
    pub tail: Option<Decimal>,
    /// Estimated arithmetic noise from the weighted absolute sum.
    pub roundoff: Option<Decimal>,
    /// Completed halvings of the initial unit step.
    pub refinements: u32,
    /// Callback invocations, including any unfinished grid.
    pub evaluations: u32,
    /// Check this even when an estimate is available.
    pub stop: TanhSinhStop,
}

/// Guard digits for the transformation, grid spacings and final scaling.
const GUARD: usize = 12;

/// Internal range failures must not turn the tail or grid change into zero.
fn check(cx: &Context) -> Result<(), ConversionError> {
    if cx.status().intersects(
        Status::OVERFLOW
            | Status::UNDERFLOW
            | Status::INVALID_OPERATION
            | Status::DIVISION_BY_ZERO
            | Status::INSUFFICIENT_STORAGE,
    ) {
        return Err(ConversionError::Range);
    }
    Ok(())
}

/// Two symmetric interior nodes, with their common derivative dx/dt.
struct Pair {
    /// Node adjacent to the lower endpoint.
    left: Decimal,
    /// Node adjacent to the upper endpoint.
    right: Decimal,
    /// Jacobian before scaling by the grid step.
    weight: Decimal,
    /// Whether the transformed endpoint distance has reached the cutoff.
    last: bool,
}

/// Persistent unscaled sums. Halving the step reuses every old node.
struct Grid {
    /// Ordered endpoints.
    a: Decimal,
    /// Upper endpoint.
    b: Decimal,
    /// Positive interval length.
    span: Decimal,
    /// Circle constant at working precision.
    pi: Decimal,
    /// Precision for callback contexts and the returned estimate.
    base: Context,
    /// Transformation arithmetic with guard digits.
    work: Context,
    /// Sum of exact products of the computed weights and callback values.
    sum: DecimalDot,
    /// Same sum with absolute values to measure cancellation.
    norm: DecimalDot,
}

impl Grid {
    /// For positive t use q = exp(-π sinh(t)). The nearer endpoint is
    /// span*q/(1+q) away. This avoids subtracting tanh from one.
    fn pair(&mut self, t: &Decimal) -> Result<Option<Pair>, ConversionError> {
        let cx = &mut self.work;
        let two = Decimal::from(2);
        let e = cx.exp(t);
        let inv = cx.div(&Decimal::ONE, &e);
        let diff = cx.sub(&e, &inv);
        let sum = cx.add(&e, &inv);
        let u = cx.mul_div(&self.pi, &diff, &two);
        let q = cx.exp(&-u);
        check(cx)?;
        if !q.is_finite() || q.is_zero() {
            return Err(ConversionError::Range);
        }
        let denom = cx.add(&Decimal::ONE, &q);
        let ratio = cx.div(&q, &denom);
        let distance = cx.mul(&self.span, &ratio);
        let speed = cx.mul_div(&self.pi, &sum, &two);
        let factor = cx.mul_div(&speed, &ratio, &denom);
        let weight = cx.mul(&self.span, &factor);
        check(cx)?;

        // Store extra digits in the node so subtracting the endpoint
        // inside the callback can recover even a very small distance.
        let places = (-q.adjusted()).max(0);
        let digits =
            cx.precision() + usize::try_from(places).map_err(|_| ConversionError::Range)?;
        let mut coordinates = Context::new(digits).map_err(|_| ConversionError::Range)?;
        let left = coordinates.add(&self.a, &distance);
        let right = coordinates.sub(&self.b, &distance);
        check(&coordinates)?;
        if !(self.a < left && left < right && right < self.b) {
            return Ok(None);
        }
        Ok(Some(Pair {
            left,
            right,
            weight,
            last: places > 2 * self.base.precision() as i64 + 8,
        }))
    }

    /// Isolate user rounding, exponent limits and status from the transform.
    fn sample(
        &mut self,
        x: &Decimal,
        weight: &Decimal,
        f: &mut impl FnMut(&mut Context, &Decimal) -> Result<Decimal, ConversionError>,
    ) -> Result<Decimal, ConversionError> {
        let mut cx = self.base;
        let value = f(&mut cx, x)?;
        if !value.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        self.sum.add_product(weight, &value)?;
        let magnitude = value.abs();
        self.norm.add_product(weight, &magnitude)?;
        Ok(magnitude)
    }

    /// Add both nodes and measure the absolute outer contribution once.
    fn sample_pair(
        &mut self,
        pair: Pair,
        report: &mut TanhSinhReport,
        f: &mut impl FnMut(&mut Context, &Decimal) -> Result<Decimal, ConversionError>,
    ) -> Result<(), ConversionError> {
        let left = self.sample(&pair.left, &pair.weight, f)?;
        let right = self.sample(&pair.right, &pair.weight, f)?;
        report.evaluations += 2;
        if pair.last && report.tail.is_none() {
            let a = self.work.mul(&left, &pair.weight);
            let b = self.work.mul(&right, &pair.weight);
            report.tail = Some(self.work.add(&a, &b));
            check(&self.work)?;
        }
        Ok(())
    }
}

impl Decimal {
    /// Approximate a definite integral on a finite interval by tanh-sinh
    /// quadrature. Reversing the endpoints negates the estimate. The
    /// callback is never invoked at or outside an endpoint.
    ///
    /// Each call receives a fresh nearest-even context with `precision`
    /// significant digits. The node can carry extra digits. For a singular
    /// endpoint, subtract it directly from the supplied node before rounding
    /// the node or forming products. Check relevant conditions inside the
    /// callback and return a finite value or an error.
    ///
    /// The initial grid uses unit spacing. Halvings evaluate only new nodes.
    /// The calculation stops when two successive absolute changes and the
    /// tail and roundoff indicators are all at most `tolerance`, or on a
    /// limit. These tests can miss narrow features, oscillations or long
    /// tails. Use [`crate::Interval::integrate_range`] with a valid range
    /// enclosure when a certified bound is required.
    ///
    /// ```
    /// use numkit::{Decimal, TanhSinhStop};
    /// // The integral of 1/sqrt(x) on [0, 1] is 2.
    /// let result = Decimal::tanh_sinh(
    ///     Decimal::ZERO, Decimal::ONE, 24, &Decimal::new(1, 15), 8, 2000,
    ///     |cx, x| {
    ///         let root = cx.sqrt(x);
    ///         Ok(cx.div(&Decimal::ONE, &root))
    ///     },
    /// )?;
    /// assert_eq!(result.stop, TanhSinhStop::Converged);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects nonfinite bounds, tolerances or samples, nonpositive
    /// tolerances, precision outside 1..=99,956 and arithmetic limits.
    /// Propagates callback errors. Budget exhaustion returns a report.
    pub fn tanh_sinh(
        lower: Self,
        upper: Self,
        precision: usize,
        tolerance: &Self,
        max_refinements: u32,
        max_evaluations: u32,
        mut f: impl FnMut(&mut Context, &Self) -> Result<Self, ConversionError>,
    ) -> Result<TanhSinhReport, ConversionError> {
        if !lower.is_finite() || !upper.is_finite() || !tolerance.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if *tolerance <= Self::ZERO {
            return Err(ConversionError::Invalid);
        }
        if precision == 0 || precision > MATH_PLACES - GUARD - 32 {
            return Err(ConversionError::Range);
        }
        let mut report = TanhSinhReport {
            estimate: None,
            change: None,
            tail: None,
            roundoff: None,
            refinements: 0,
            evaluations: 0,
            stop: TanhSinhStop::EvaluationLimit,
        };
        if lower == upper {
            report.estimate = Some(Self::ZERO);
            report.stop = TanhSinhStop::ZeroWidth;
            return Ok(report);
        }
        if max_evaluations == 0 {
            return Ok(report);
        }
        let reversed = lower > upper;
        let (a, b) = if reversed {
            (upper, lower)
        } else {
            (lower, upper)
        };
        let base = Context::new(precision).map_err(|_| ConversionError::Range)?;
        let mut work = Context::new(precision + GUARD).map_err(|_| ConversionError::Range)?;
        let midpoint = work.mean(&[a.clone(), b.clone()])?;
        let span = work.sub(&b, &a);
        let pi = work.pi();
        let weight = work.mul_div(&span, &pi, &Self::from(4));
        check(&work)?;
        if !(a < midpoint && midpoint < b) {
            report.stop = TanhSinhStop::Resolution;
            return Ok(report);
        }
        let mut grid = Grid {
            a,
            b,
            span,
            pi,
            base,
            work,
            sum: DecimalDot::new(),
            norm: DecimalDot::new(),
        };
        let _ = grid.sample(&midpoint, &weight, &mut f)?;
        report.evaluations = 1;
        while report.tail.is_none() {
            if max_evaluations - report.evaluations < 2 {
                return Ok(report);
            }
            let t = Self::from(report.evaluations / 2 + 1);
            let Some(pair) = grid.pair(&t)? else {
                report.stop = TanhSinhStop::Resolution;
                return Ok(report);
            };
            grid.sample_pair(pair, &mut report, &mut f)?;
        }

        let mut h = Self::ONE;
        let mut previous = None;
        let mut stable = false;
        let unit = Self::new(1, precision as i32 - 1);
        loop {
            let raw = grid.sum.finish_round(&mut work);
            let value = work.mul(&raw, &h);
            let norm = grid.norm.finish_round(&mut work);
            let scaled = work.mul(&norm, &h);
            let noise = work.mul(&scaled, &unit);
            let mut output = base;
            let estimate = output.round(&value);
            check(&output)?;
            check(&work)?;
            report.estimate = Some(if reversed { -estimate } else { estimate });
            report.roundoff = Some(noise.clone());
            if report.tail.as_ref().is_some_and(|t| t > tolerance) {
                report.stop = TanhSinhStop::Tail;
                return Ok(report);
            }
            if let Some(old) = previous {
                let change = work.sub(&value, &old).abs();
                check(&work)?;
                let small = change <= *tolerance;
                report.change = Some(change);
                if small && stable {
                    report.stop = if noise <= *tolerance {
                        TanhSinhStop::Converged
                    } else {
                        TanhSinhStop::Resolution
                    };
                    return Ok(report);
                }
                stable = small;
            }
            previous = Some(value);
            if report.refinements == max_refinements {
                report.stop = TanhSinhStop::RefinementLimit;
                return Ok(report);
            }
            // If the complete old grid has 2M+1 points, the next level
            // adds exactly 2M points at odd multiples of h/2.
            let added = report.evaluations - 1;
            if added > max_evaluations - report.evaluations {
                return Ok(report);
            }
            h = work.mul(&h, &Self::new(5, 1));
            for k in (1..added).step_by(2) {
                let t = work.mul(&h, &Self::from(k));
                let Some(pair) = grid.pair(&t)? else {
                    report.stop = TanhSinhStop::Resolution;
                    return Ok(report);
                };
                grid.sample_pair(pair, &mut report, &mut f)?;
            }
            report.refinements += 1;
        }
    }
}

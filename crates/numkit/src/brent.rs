//! Bracketed searches for a callback with a sign change.
//!
//! Keep the best endpoint b, the opposite endpoint a and the preceding
//! best point c for Brent, or the displaced point c for Chandrupatla.
//! Only successful evaluations update the sign bracket.

use core::mem;

use crate::{Context, ConversionError, Decimal, Interval, Rounding};

/// Why [`Decimal::brent`] or [`Decimal::chandrupatla`] stopped.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum BrentStop {
    /// The callback returned zero, possibly due to rounding.
    Zero,
    /// An upper bound on the bracket width met the absolute tolerance.
    Tolerance,
    /// The rounded midpoint was no longer strictly inside the bracket.
    Resolution,
    /// The budget for interior function evaluations was exhausted.
    Limit,
}

/// The last sign bracket and the better of its two endpoints.
/// A root inside the bracket requires continuity and reliable callback signs.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct BrentRoot {
    /// Endpoint with the smaller absolute residual, choosing either on ties.
    pub estimate: Decimal,
    /// Signed callback value at [`Self::estimate`], without reevaluation.
    pub residual: Decimal,
    /// A singleton on [`BrentStop::Zero`]. Otherwise the two endpoints
    /// have opposite callback signs.
    pub bracket: Interval<Decimal>,
    /// Number of interior evaluations, excluding the endpoint checks.
    pub iterations: u32,
    /// Reason for returning this bracket.
    pub stop: BrentStop,
}

/// A point and its cached, finite callback value.
#[derive(Clone)]
struct Sample {
    /// Argument supplied to the callback.
    x: Decimal,
    /// Value returned by the callback.
    y: Decimal,
}

mod safeguarded;

/// Construct the result with numerical endpoint order independent of
/// which endpoint currently has the smaller residual.
fn finish(
    a: &Sample,
    b: &Sample,
    iterations: u32,
    stop: BrentStop,
) -> Result<BrentRoot, ConversionError> {
    let (lo, hi) = ordered(&a.x, &b.x);
    Ok(BrentRoot {
        estimate: b.x.clone(),
        residual: b.y.clone(),
        bracket: Interval::new(lo.clone(), hi.clone())?,
        iterations,
        stop,
    })
}

/// Return the two arguments in increasing order.
fn ordered<'a>(a: &'a Decimal, b: &'a Decimal) -> (&'a Decimal, &'a Decimal) {
    if a < b { (a, b) } else { (b, a) }
}

/// Linear interpolation in the inverse function. Return the displacement
/// from b, with a single rounding for the product divided by the difference.
fn secant(cx: &mut Context, a: &Sample, b: &Sample) -> Option<Decimal> {
    let dx = cx.sub(&a.x, &b.x);
    let dy = cx.sub(&b.y, &a.y);
    if !dx.is_finite() || !dy.is_finite() || dy.is_zero() {
        return None;
    }
    Some(cx.mul_div(&dx, &b.y, &dy))
}

/// Inverse quadratic interpolation at zero by Neville's recurrence.
/// Combine two secant offsets from b to avoid products of three large
/// coordinates. Repeated ordinates select the ordinary secant step.
fn interpolate(mut cx: Context, a: &Sample, b: &Sample, c: &Sample) -> Option<Decimal> {
    let mut step = secant(&mut cx, a, b)?;
    if c.y != a.y && c.y != b.y {
        let other = secant(&mut cx, c, b)?;
        let dy = cx.sub(&a.y, &c.y);
        if !dy.is_finite() || dy.is_zero() {
            return None;
        }
        let diff = cx.sub(&other, &step);
        let correction = cx.mul_div(&diff, &a.y, &dy);
        step = cx.add(&step, &correction);
    }
    let x = cx.add(&b.x, &step);
    x.is_finite().then_some(x)
}

/// Trial selection within the shared sign-bracket loop.
#[derive(Clone, Copy)]
enum Method {
    /// Shorten the prior step and stay close to the better endpoint.
    Brent,
    /// Test the shape of the inverse interpolating curve.
    Chandrupatla,
}

/// Choose an inverse quadratic step only in Chandrupatla's admissible
/// region. The newest point x₁ lies between the opposite endpoint x₂
/// and the displaced endpoint x₃, which has the same sign as x₁.
fn quadratic(
    mut cx: Context,
    a: &Sample,
    b: &Sample,
    c: &Sample,
    tolerance: &Decimal,
) -> Option<Decimal> {
    let (new, opposite) = if a.y.is_sign_negative() == c.y.is_sign_negative() {
        (a, b)
    } else {
        (b, a)
    };
    let dx = cx.sub(&c.x, &opposite.x);
    let dy = cx.sub(&c.y, &opposite.y);
    if dx.is_zero() || dy.is_zero() || !dx.is_finite() || !dy.is_finite() {
        return None;
    }
    let part_x = cx.sub(&new.x, &opposite.x);
    let part_y = cx.sub(&new.y, &opposite.y);
    let xi = cx.div(&part_x, &dx);
    let phi = cx.div(&part_y, &dy);
    if !(Decimal::ZERO < xi && xi < Decimal::ONE && Decimal::ZERO < phi && phi < Decimal::ONE) {
        return None;
    }
    // Squaring the two positive sides avoids square roots. Strict
    // inequalities send boundary cases back to bisection.
    let dx = cx.sub(&Decimal::ONE, &xi);
    let dy = cx.sub(&Decimal::ONE, &phi);
    if cx.mul(&phi, &phi) >= xi || cx.mul(&dy, &dy) >= dx {
        return None;
    }
    let mut s = interpolate(cx, opposite, new, c)?;
    let (lo, hi) = ordered(&a.x, &b.x);
    if !tolerance.is_zero() {
        let margin = cx.mul(tolerance, &Decimal::new(5, 1));
        let lower = cx.add(lo, &margin);
        let upper = cx.sub(hi, &margin);
        if !lower.is_finite() || !upper.is_finite() || lower > upper {
            return None;
        }
        if s < lower {
            s = lower;
        } else if s > upper {
            s = upper;
        }
    }
    (lo < &s && &s < hi).then_some(s)
}

impl Decimal {
    /// Find a zero of a continuous function by Brent's bracketed method.
    ///
    /// Supply finite ordered endpoints with opposite callback signs or
    /// a zero at an endpoint. Secant and inverse quadratic interpolation
    /// are safeguarded by bisection. An even-multiplicity root need not
    /// produce a sign change. No uniqueness is implied.
    ///
    /// The original endpoints are evaluated as supplied. Interior trials
    /// use `precision` significant digits, rounding to nearest with even
    /// ties. Each callback receives a fresh [`Context::new`] at that
    /// precision and must return a finite value. Check any relevant
    /// arithmetic conditions inside the callback. Rounded signs can be
    /// wrong, and [`BrentStop::Zero`] alone cannot certify an exact root.
    ///
    /// Stop on a callback zero or when the bracket width rounded upward
    /// at the working precision is at most `tolerance`. Use zero to
    /// disable the width test. Otherwise stop at the resolution limit
    /// or after `limit` interior trials. At most two additional calls
    /// check the endpoints, starting on the left.
    ///
    /// ```
    /// use numkit::{BrentStop, Decimal};
    /// let r = Decimal::brent(
    ///     Decimal::ZERO, Decimal::ONE, 36, &Decimal::new(1, 24), 100,
    ///     |cx, x| {
    ///         let cos = cx.cos(x);
    ///         Ok(cx.sub(&cos, x))
    ///     },
    /// )?;
    /// assert!(matches!(r.stop, BrentStop::Tolerance | BrentStop::Zero));
    /// assert!(r.estimate > Decimal::new(739, 3));
    /// assert!(r.estimate < Decimal::new(740, 3));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for negative tolerance or a
    /// reversed or unbracketed interval, [`ConversionError::NonFinite`]
    /// for nonfinite arguments or callback values, and
    /// [`ConversionError::Range`] for invalid precision or an arithmetic
    /// limit. Propagates errors returned by the callback.
    pub fn brent(
        lower: Self,
        upper: Self,
        precision: usize,
        tolerance: &Self,
        limit: u32,
        f: impl FnMut(&mut Context, &Self) -> Result<Self, ConversionError>,
    ) -> Result<BrentRoot, ConversionError> {
        Self::solve_bracket(Method::Brent, lower, upper, precision, tolerance, limit, f)
    }

    /// Find a zero of a continuous function by Chandrupatla's method.
    ///
    /// Evaluate finite ordered endpoints and require opposite signs or an
    /// endpoint zero. Start with bisection. Try inverse quadratic
    /// interpolation when the last three samples satisfy the shape test,
    /// keeping interpolated trials at least half the requested absolute
    /// tolerance from either endpoint before rounding. Use bisection for
    /// unsuitable or unrepresentable trials.
    ///
    /// As for [`Self::brent`], each callback starts in a fresh nearest-even
    /// context with `precision` significant digits. The budget counts
    /// interior evaluations only. A zero tolerance disables the width test.
    /// A sign bracket relies on the continuity of the objective and
    /// reliable signs. A rounded zero cannot certify a root or uniqueness.
    ///
    /// ```
    /// use numkit::{Decimal, BracketStop};
    /// let root = Decimal::chandrupatla(
    ///     Decimal::ONE, Decimal::from(2), 40, &Decimal::new(1, 22), 100,
    ///     |cx, x| {
    ///         let square = cx.mul(x, x);
    ///         Ok(cx.sub(&square, &Decimal::from(2)))
    ///     },
    /// )?;
    /// assert!(matches!(root.stop, BracketStop::Tolerance | BracketStop::Zero));
    /// assert!(root.residual.abs() < Decimal::new(1, 20));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for negative tolerance or a
    /// reversed or unbracketed interval, [`ConversionError::NonFinite`]
    /// for nonfinite arguments or callback values and
    /// [`ConversionError::Range`] for invalid precision or an arithmetic
    /// limit. Propagates callback errors.
    pub fn chandrupatla(
        lower: Self,
        upper: Self,
        precision: usize,
        tolerance: &Self,
        limit: u32,
        f: impl FnMut(&mut Context, &Self) -> Result<Self, ConversionError>,
    ) -> Result<crate::BracketedRoot, ConversionError> {
        Self::solve_bracket(
            Method::Chandrupatla,
            lower,
            upper,
            precision,
            tolerance,
            limit,
            f,
        )
    }

    /// Validate arguments and maintain the shared callback, width, budget
    /// and sign-bracket invariants.
    fn solve_bracket(
        method: Method,
        lower: Self,
        upper: Self,
        precision: usize,
        tolerance: &Self,
        limit: u32,
        mut f: impl FnMut(&mut Context, &Self) -> Result<Self, ConversionError>,
    ) -> Result<BrentRoot, ConversionError> {
        let base = Context::new(precision).map_err(|_| ConversionError::Range)?;
        if !lower.is_finite() || !upper.is_finite() || !tolerance.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if lower > upper || *tolerance < Self::ZERO {
            return Err(ConversionError::Invalid);
        }
        let mut evaluate = |x: Self| {
            let mut cx = base;
            let y = f(&mut cx, &x)?;
            if !y.is_finite() {
                return Err(ConversionError::NonFinite);
            }
            Ok(Sample { x, y })
        };

        let mut a = evaluate(lower)?;
        if a.y.is_zero() {
            return finish(&a, &a, 0, BrentStop::Zero);
        }
        if a.x == upper {
            return Err(ConversionError::Invalid);
        }
        let mut b = evaluate(upper)?;
        if b.y.is_zero() {
            return finish(&b, &b, 0, BrentStop::Zero);
        }
        if a.y.is_sign_negative() == b.y.is_sign_negative() {
            return Err(ConversionError::Invalid);
        }
        if a.y.total_cmp_abs(&b.y).is_lt() {
            mem::swap(&mut a, &mut b);
        }

        let mut cx = base;
        let mut c = a.clone();
        let mut previous = Self::ZERO;
        let mut bisected = true;
        let mut iterations = 0;
        let half = Self::new(5, 1);
        let stop = loop {
            let (lo, hi) = ordered(&a.x, &b.x);
            let width = base.with_rounding(Rounding::Ceiling).sub(hi, lo);
            if width.is_nan() {
                return Err(ConversionError::Range);
            }
            if width <= *tolerance {
                break BrentStop::Tolerance;
            }
            if iterations == limit {
                break BrentStop::Limit;
            }

            let trial = match method {
                Method::Brent => {
                    let recent = cx.sub(&b.x, &c.x).abs();
                    // Brent's two progress tests. Interpolate only on the three
                    // quarters nearest b and shorten the reference step by half.
                    // Following interpolation use the older step as reference.
                    let reference = if bisected { &recent } else { &previous };
                    let trial = interpolate(base, &a, &b, &c).filter(|s| {
                        let step = cx.sub(s, &b.x).abs();
                        lo < s
                            && s < hi
                            && reference > tolerance
                            && step < cx.mul(&half, reference)
                            && step < cx.mul(&Self::new(75, 2), &width)
                    });
                    bisected = trial.is_none();
                    previous = recent;
                    trial
                }
                Method::Chandrupatla => quadratic(base, &a, &b, &c, tolerance),
            };
            // Scale before adding. Even when hi - lo overflows, a finite
            // midpoint may be available.
            let x = trial.unwrap_or_else(|| cx.mul_add_mul(lo, &half, hi, &half));
            if !x.is_finite() {
                return Err(ConversionError::Range);
            }
            if x <= *lo || x >= *hi {
                break BrentStop::Resolution;
            }
            let next = evaluate(x)?;
            iterations += 1;
            if next.y.is_zero() {
                return finish(&next, &next, iterations, BrentStop::Zero);
            }
            let replace_a = a.y.is_sign_negative() == next.y.is_sign_negative();
            c = match method {
                Method::Chandrupatla if replace_a => a.clone(),
                _ => b.clone(),
            };
            if replace_a {
                a = next;
            } else {
                b = next;
            }
            if a.y.total_cmp_abs(&b.y).is_lt() {
                mem::swap(&mut a, &mut b);
            }
        };
        finish(&a, &b, iterations, stop)
    }
}

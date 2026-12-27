//! Bounded minimization by Brent's method.

use core::mem;

use crate::{Context, ConversionError, Decimal, Interval, Rounding};

/// Why [`Decimal::brent_minimize`] stopped.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum MinimumStop {
    /// The interval width rounded upward met the absolute tolerance.
    Tolerance,
    /// Neither side of the best sample admitted a new interior point.
    Resolution,
    /// The budget for interior evaluations was exhausted.
    Limit,
}

/// Best observed value and the remaining search interval.
/// Containment of a minimizer depends on the objective's shape and
/// the reliability of its comparisons.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct BrentMinimum {
    /// Argument with the lowest observed callback value, keeping the first on ties.
    pub estimate: Decimal,
    /// Callback value at [`Self::estimate`], without reevaluation.
    pub value: Decimal,
    /// Final closed search interval, including [`Self::estimate`].
    pub bracket: Interval<Decimal>,
    /// Interior evaluations, excluding the initial endpoint checks.
    pub iterations: u32,
    /// Reason for stopping.
    pub stop: MinimumStop,
}

/// One argument and its cached objective value.
#[derive(Clone)]
struct Sample {
    /// Argument as supplied to the callback.
    x: Decimal,
    /// Finite callback value.
    y: Decimal,
}

/// Fit a parabola in coordinates relative to the best sample x. With
/// dw = w - x, dv = v - x and ordinate differences A t² + B t, the
/// difference q - r equals A dw dv (dw - dv). The vertex offset is
/// (dv q - dw r) / (2 (q - r)). Reject unreliable or nonconvex fits and
/// require the proposed step to halve Brent's reference distance.
fn vertex(
    mut cx: Context,
    x: &Sample,
    w: &Sample,
    v: &Sample,
    reference: &Decimal,
) -> Option<Decimal> {
    if reference.is_zero() || w.x == v.x || x.x == w.x || x.x == v.x {
        return None;
    }
    let dw = cx.sub(&w.x, &x.x);
    let dv = cx.sub(&v.x, &x.x);
    let fw = cx.sub(&w.y, &x.y);
    let fv = cx.sub(&v.y, &x.y);
    let q = cx.mul(&dv, &fw);
    let r = cx.mul(&dw, &fv);
    let diff = cx.sub(&q, &r);
    let negative = (w.x < x.x) ^ (v.x < x.x) ^ (w.x < v.x);
    if !diff.is_finite() || diff.is_zero() || diff.is_sign_negative() != negative {
        return None;
    }
    let top = cx.mul_sub_mul(&dv, &q, &dw, &r);
    let bottom = cx.add(&diff, &diff);
    if !top.is_finite() || !bottom.is_finite() {
        return None;
    }
    let step = cx.div(&top, &bottom);
    if !step.is_finite() || step.abs() >= cx.mul(reference, &Decimal::new(5, 1)) {
        return None;
    }
    let u = cx.add(&x.x, &step);
    u.is_finite().then_some(u)
}

/// Move a golden-section fraction of the distance from x to the given
/// edge. The two decimal weights add to one exactly. A fused combination
/// avoids forming a possibly overflowing difference of endpoints.
fn golden(
    cx: &mut Context,
    x: &Decimal,
    edge: &Decimal,
) -> Result<Option<Decimal>, ConversionError> {
    if x == edge {
        return Ok(None);
    }
    let inside = |u: &Decimal| (x < u && u < edge) || (edge < u && u < x);
    let mut u = cx.mul_add_mul(
        x,
        &Decimal::new(6_180_339_887_498_948_482, 19),
        edge,
        &Decimal::new(3_819_660_112_501_051_518, 19),
    );
    if !u.is_finite() {
        return Err(ConversionError::Range);
    }
    if !inside(&u) {
        u = cx.next_toward(x, edge);
    }
    Ok(inside(&u).then_some(u))
}

impl Decimal {
    /// Minimize a unimodal function on a closed interval by Brent's method.
    ///
    /// For the search interval to retain a minimizer, assume the function
    /// decreases strictly up to its minimum and increases strictly after it.
    /// The minimum can be a flat interval or an endpoint. Comparisons of
    /// callback values must be reliable. Rounding can hide differences
    /// near the minimum. The returned interval is a numerical search result
    /// without a certificate of global optimality.
    ///
    /// Evaluate the supplied endpoints in order, just once for a singleton.
    /// Then take at most `limit` interior evaluations. Each call receives a
    /// fresh [`Context::new`] with `precision` significant digits. Check any
    /// relevant flags inside the callback. Interior points use nearest-even
    /// rounding. Safeguarded parabolic interpolation falls back to a golden
    /// section step. Keep the earliest sample on ties.
    ///
    /// Stop when the interval width rounded upward is at most `tolerance`,
    /// when no new interior point is available or when the budget runs out.
    /// A zero tolerance requests the available resolution. A tolerance stop
    /// bounds the width in the argument, independent of the objective scale.
    ///
    /// ```
    /// use numkit::{Decimal, MinimumStop};
    /// let result = Decimal::brent_minimize(
    ///     Decimal::ZERO, Decimal::from(5), 48, &Decimal::new(1, 20), 120,
    ///     |cx, x| {
    ///         let delta = cx.sub(x, &Decimal::from(2));
    ///         Ok(cx.mul(&delta, &delta))
    ///     },
    /// )?;
    /// assert_eq!(result.stop, MinimumStop::Tolerance);
    /// assert!(result.bracket.contains(Decimal::from(2)));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for reversed endpoints or
    /// negative tolerance, [`ConversionError::NonFinite`] for nonfinite
    /// inputs or objective values, and [`ConversionError::Range`] for
    /// invalid precision or arithmetic limits. Propagates callback errors.
    pub fn brent_minimize(
        mut lower: Self,
        mut upper: Self,
        precision: usize,
        tolerance: &Self,
        limit: u32,
        mut f: impl FnMut(&mut Context, &Self) -> Result<Self, ConversionError>,
    ) -> Result<BrentMinimum, ConversionError> {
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

        // x is always best. The two other samples w and v support the
        // parabolic fit and need not remain inside the interval.
        let mut x = evaluate(lower.clone())?;
        let mut w = if lower == upper {
            x.clone()
        } else {
            evaluate(upper.clone())?
        };
        if w.y < x.y {
            mem::swap(&mut x, &mut w);
        }
        let mut v = w.clone();
        let mut cx = base;
        let mut reference = Self::ZERO;
        let mut previous = Self::ZERO;
        let half = Self::new(5, 1);
        let probe = cx.mul(tolerance, &Self::new(25, 2));
        let mut iterations = 0;
        let stop = loop {
            let width = base.with_rounding(Rounding::Ceiling).sub(&upper, &lower);
            if width.is_nan() {
                return Err(ConversionError::Range);
            }
            if width <= *tolerance {
                break MinimumStop::Tolerance;
            }
            if iterations == limit {
                break MinimumStop::Limit;
            }
            let midpoint = cx.mul_add_mul(&lower, &half, &upper, &half);
            if !midpoint.is_finite() {
                return Err(ConversionError::Range);
            }
            let (far, near) = if x.x == lower || (x.x != upper && x.x < midpoint) {
                (&upper, &lower)
            } else {
                (&lower, &upper)
            };
            let trial = vertex(base, &x, &w, &v, &reference)
                .filter(|u| lower <= *u && *u <= upper)
                .map(|u| {
                    // Probe either side of a nearly stationary point so a
                    // repeated vertex can still shrink the interval.
                    if cx.sub(&u, &x.x).abs() < probe {
                        if far > &x.x {
                            cx.add(&x.x, &probe)
                        } else {
                            cx.sub(&x.x, &probe)
                        }
                    } else {
                        u
                    }
                })
                .filter(|u| lower < *u && *u < upper && *u != x.x);
            let u = if let Some(u) = trial {
                reference = previous;
                u
            } else if let Some(u) = golden(&mut cx, &x.x, far)? {
                reference = cx.sub(far, &x.x).abs();
                u
            } else if let Some(u) = golden(&mut cx, &x.x, near)? {
                reference = cx.sub(near, &x.x).abs();
                u
            } else {
                break MinimumStop::Resolution;
            };
            previous = cx.sub(&u, &x.x).abs();
            let next = evaluate(u)?;
            iterations += 1;

            // Keep the better sample and cut at the worse one.
            if next.y < x.y {
                if next.x < x.x {
                    upper = x.x.clone();
                } else {
                    lower = x.x.clone();
                }
                v = w;
                w = x;
                x = next;
            } else {
                if next.x < x.x {
                    lower = next.x.clone();
                } else {
                    upper = next.x.clone();
                }
                if next.y <= w.y {
                    v = w;
                    w = next;
                } else if next.y <= v.y || w.x == v.x {
                    v = next;
                }
            }
        };
        Ok(BrentMinimum {
            estimate: x.x,
            value: x.y,
            bracket: Interval::new(lower, upper)?,
            iterations,
            stop,
        })
    }
}

mod simplex;
pub use simplex::{NelderMeadMinimum, SimplexStop};

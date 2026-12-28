//! Certified decimal multiples of π. Extract the fractional part and
//! nearest half-integer exactly before enclosing the reduced angle.

mod sinc;

use num_integer::Integer;

use super::{Angle, SignedBounds, orientation};
use crate::{
    BigUint, Context, Decimal, Status,
    coeff::ten,
    math::{MATH_PLACES, constants::circle},
};

/// One right angle in units of π.
const HALF: Decimal = Decimal::new(5, 1);
/// Distance halfway between two neighboring axes.
const QUARTER: Decimal = Decimal::new(25, 2);
/// Upper reflection threshold in the fractional part.
const THREE_QUARTERS: Decimal = Decimal::new(75, 2);

/// Requested result. Only tangent needs division.
#[derive(Clone, Copy)]
enum Function {
    /// Sine of the half-turn argument.
    Sine,
    /// Cosine of the half-turn argument.
    Cosine,
    /// Tangent of the half-turn argument.
    Tangent,
}

/// Exact non-axis half-turn reduction of |x|.
struct Turn {
    /// Nearest multiple of π/2, modulo four.
    quadrant: u8,
    /// Signed distance in units of π. Its magnitude is at most 1/4.
    d: Decimal,
}

/// Floor of the magnitude times 10^(w−a). The shift is at most w
/// since a is either zero for a fraction or the adjusted exponent of x.
fn grid(x: &Decimal, w: usize, a: i64) -> BigUint {
    let shift = x.exp - a + w as i64;
    if shift < 0 {
        x.coeff.discard(-shift, false).0.big()
    } else {
        x.coeff.scale(shift as usize).big()
    }
}

/// Enclose π|x| times 10^(w−adjusted(x)). The lower endpoint must
/// be large enough to subtract a unit before taking reciprocals.
fn normalized(x: &Decimal, w: usize) -> Option<(BigUint, BigUint)> {
    let scale = ten(w);
    let pi = circle(w, 1, 1);
    let m = grid(x, w, x.adjusted());
    let lo = &m * pi.lo / &scale;
    let hi = ((m + 1u8) * pi.hi).div_ceil(&scale);
    if lo <= BigUint::from(1u8) {
        return None;
    }
    Some((lo, hi))
}

impl Turn {
    /// Reflect the fractional part about a half or one. Each subtraction
    /// involves operands in [1/4, 1], avoiding large exponent gaps.
    fn reduce(f: Decimal, odd: bool) -> Option<Self> {
        let mut exact = Context::UNLIMITED;
        let (axis, d) = if f <= QUARTER {
            (0, f)
        } else if f < THREE_QUARTERS {
            (1, exact.sub(&f, &HALF))
        } else {
            (2, exact.sub(&f, &Decimal::ONE))
        };
        if !exact.status().is_empty() || !d.is_finite() || d.is_zero() {
            return None;
        }
        Some(Self {
            quadrant: (axis + 2 * u8::from(odd)) % 4,
            d,
        })
    }

    /// Convert to the radian kernel's grid. Truncation of |d| costs
    /// less than π units and the product division loses less than one.
    fn angle(&self, w: usize) -> Angle {
        let scale = ten(w);
        let pi = circle(w, 1, 1);
        let magnitude = grid(&self.d, w, 0) * &pi.lo / &scale;
        Angle {
            scale,
            quadrant: self.quadrant,
            negative: self.d.neg,
            magnitude,
            error: pi.hi - pi.lo + 5u8,
        }
    }

    /// For a tiny distance, enclose the first term relative to its own
    /// decade. The next term in either odd series costs < 1 scaled unit.
    fn tiny(&self, cx: &mut Context, w: usize, neg: bool, op: Function) -> Option<Decimal> {
        let tangent = matches!(op, Function::Tangent);
        let (even, sign) = orientation(
            self.quadrant,
            self.d.neg,
            neg,
            matches!(op, Function::Cosine),
        );
        if !tangent && even {
            // 0 < 1 − cos(t) < t² < 10^(−w−2), strictly inside
            // half the finer spacing at one in the destination.
            return Some(cx.near(&Decimal::ONE.with_sign(sign), !sign));
        }

        let a = self.d.adjusted();
        let (mut lo, mut hi) = normalized(&self.d, w)?;
        // t = π|d|, t·10^−a < 40 and t² < 10^(−w−2).
        // t−t³ < sin(t) < t < tan(t) < t+t³ for 0 < t < 1/2.
        let mut exponent = a - w as i64;
        let negative = if tangent {
            hi += 1u8;
            if even {
                // At an odd quadrant the magnitude is cot(t).
                let square = ten(2 * w);
                (lo, hi) = (&square / hi, square.div_ceil(&lo));
                exponent = -a - w as i64;
            }
            neg ^ self.d.neg ^ even
        } else {
            lo -= 1u8;
            sign
        };
        SignedBounds { negative, lo, hi }.project_at(cx, exponent)
    }

    /// Near a quarter-integer, tangent lies on a known side of ±1.
    /// Its derivative with respect to the turn is < 4π < 16 here.
    fn near_unit(&self, cx: &mut Context, neg: bool) -> Option<Decimal> {
        if self.d.adjusted() != -1 {
            return None;
        }
        let mut exact = Context::UNLIMITED;
        let gap = exact.sub(&QUARTER, &self.d.abs());
        if !exact.status().is_empty() || gap.is_zero() || gap.adjusted() > -(cx.p as i64) - 3 {
            return None;
        }
        let above = self.quadrant & 1 != 0;
        let negative = neg ^ self.d.neg ^ above;
        Some(cx.near(&Decimal::ONE.with_sign(negative), negative == above))
    }
}

impl Context {
    /// Correctly round sin(πx). Integers give zero with the sign of x.
    /// Half-integers give ±1. See [`Self::sin_pi_certified_with_limit`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status};
    /// let mut cx = Context::new(4)?;
    /// assert_eq!(cx.sin_pi_certified(&Decimal::new(-25, 1)), -Decimal::ONE);
    /// assert_eq!(cx.status(), Status::EMPTY);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn sin_pi_certified(&mut self, x: &Decimal) -> Decimal {
        self.sin_pi_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::sin_pi_certified`] with at most `max_precision` working
    /// places, capped at 100,000. Fractional reduction can require the
    /// full input coefficient. Products use up to twice the working
    /// places plus carry space. NaNs propagate, infinite arguments are
    /// invalid and exact cases bypass the budget.
    ///
    /// Other arguments require a finite-precision context with precision
    /// at most the budget. Exhaustion or unresolved rounding returns a
    /// quiet NaN and raises only [`Status::INSUFFICIENT_STORAGE`].
    pub fn sin_pi_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certified_turn(x, Function::Sine, max_precision)
    }

    /// Correctly round cos(πx). Integers give ±1. Half-integers give
    /// positive zero. See [`Self::sin_pi_certified_with_limit`] for limits.
    pub fn cos_pi_certified(&mut self, x: &Decimal) -> Decimal {
        self.cos_pi_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::cos_pi_certified`] with the work and exhaustion
    /// contract of [`Self::sin_pi_certified_with_limit`].
    pub fn cos_pi_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certified_turn(x, Function::Cosine, max_precision)
    }

    /// Correctly round tan(πx). At integers and half-integers use
    /// [`Self::tan_pi`]'s signs for zero and infinity and raise
    /// [`Status::DIVISION_BY_ZERO`] at poles. Odd quarter-integers
    /// give ±1. See [`Self::sin_pi_certified_with_limit`] for limits.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status};
    /// let mut cx = Context::new(6)?;
    /// assert_eq!(cx.tan_pi_certified(&Decimal::new(15, 1)), -Decimal::INFINITY);
    /// assert_eq!(cx.status(), Status::DIVISION_BY_ZERO);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn tan_pi_certified(&mut self, x: &Decimal) -> Decimal {
        self.tan_pi_certified_with_limit(x, MATH_PLACES)
    }

    /// As [`Self::tan_pi_certified`] with the work and exhaustion
    /// contract of [`Self::sin_pi_certified_with_limit`].
    pub fn tan_pi_certified_with_limit(&mut self, x: &Decimal, max_precision: usize) -> Decimal {
        self.certified_turn(x, Function::Tangent, max_precision)
    }

    /// Exclude all rational answers before the inexact agreement test.
    fn certified_turn(&mut self, x: &Decimal, op: Function, limit: usize) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_infinite() {
            return self.invalid();
        }
        let odd = x.exp <= 0 && x.coeff.discard(-x.exp, false).0.odd();
        if x.is_integer() {
            return self.round(&match op {
                Function::Sine => Decimal::ZERO.with_sign(x.neg),
                Function::Cosine => Decimal::ONE.with_sign(odd),
                Function::Tangent => Decimal::ZERO.with_sign(x.neg ^ odd),
            });
        }
        let places = (-x.exp).min(x.precision() as i64) as usize;
        let f = Decimal::raw(false, x.coeff.low(places), x.exp);
        if f == HALF {
            return match op {
                Function::Sine => self.round(&Decimal::ONE.with_sign(x.neg ^ odd)),
                Function::Cosine => self.round(&Decimal::ZERO),
                Function::Tangent => {
                    self.raise(Status::DIVISION_BY_ZERO);
                    Decimal::INFINITY.with_sign(x.neg ^ odd)
                }
            };
        }
        if matches!(op, Function::Tangent) && (f == QUARTER || f == THREE_QUARTERS) {
            return self.round(&Decimal::ONE.with_sign(x.neg ^ (f > HALF)));
        }
        let limit = limit.min(MATH_PLACES);
        if self.exact || self.p > limit {
            return self.limit();
        }
        let Some(turn) = Turn::reduce(f, odd) else {
            return self.limit();
        };
        if matches!(op, Function::Tangent)
            && let Some(y) = turn.near_unit(self, x.neg)
        {
            return y;
        }
        let mut w = (self.p + 16).min(limit);
        loop {
            let y = if 2 * i128::from(turn.d.adjusted()) + 6 <= -(w as i128) {
                turn.tiny(self, w, x.neg, op)
            } else {
                let a = turn.angle(w);
                match op {
                    Function::Sine => a.component(self, w, x.neg, false),
                    Function::Cosine => a.component(self, w, x.neg, true),
                    Function::Tangent => a.tangent(self, w, x.neg),
                }
            };
            if let Some(y) = y {
                return y;
            }
            if w == limit {
                return self.limit();
            }
            w = (2 * w).min(limit);
        }
    }
}

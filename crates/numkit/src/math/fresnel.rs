//! Normalized Fresnel integrals from directed Taylor and oscillatory tails.

use super::{finer, oscillatory};
use crate::{
    Context, Decimal, Operand, Rounding, Status,
    coeff::{fits, ten},
};

/// Both limits at positive infinity.
const HALF: Decimal = Decimal::new(5, 1);

/// Directed bound for the magnitudes in one of the Taylor series.
/// Write z=πx²/2. Before integration the nth term is z^n/n!.
struct Side {
    /// Isolated working context.
    c: Context,
    /// Bound on |x|, the factor outside the sum.
    x: Decimal,
    /// Bound on z².
    square: Decimal,
    /// Bound on z^n/n!.
    power: Decimal,
    /// Bound on z^n/(n! (2n+1)).
    term: Decimal,
    /// Signed bound on the accumulated terms.
    sum: Decimal,
}

impl Side {
    /// Start at n=0 for C or n=1 for S.
    fn new(mut c: Context, x: &Decimal, sine: bool) -> Self {
        let x = c.round(x);
        let square = c.mul(&x, &x);
        let half_pi = c.frac_pi_2();
        let z = c.mul(&half_pi, &square);
        let square = c.mul(&z, &z);
        let (power, term) = if sine {
            let term = c.div(&z, &Decimal::from(3));
            (z, term)
        } else {
            (Decimal::ONE, Decimal::ONE)
        };
        Self {
            c,
            x,
            square,
            power,
            term,
            sum: Decimal::ZERO,
        }
    }

    /// Include a signed term, reversing the bound on subtraction.
    fn include(&mut self, other: &Self, negative: bool) {
        self.sum = if negative {
            self.c.sub(&self.sum, &other.term)
        } else {
            self.c.add(&self.sum, &self.term)
        };
    }

    /// Advance from degree n−2 to degree n of the trigonometric expansion.
    fn advance(&mut self, divisor: &Decimal, n: u64) {
        self.power = self.c.mul_div(&self.power, &self.square, divisor);
        self.term = self
            .c
            .div(&self.power, &Decimal::from(2 * u128::from(n) + 1));
    }
}

/// Bound the first term x or πx³/6 separately from its negative
/// correction. Keep the decimal exponent out of the cube.
fn leading(mut c: Context, x: &Decimal, sine: bool) -> Decimal {
    let mut u = c.round(&Context::mantissa(x));
    if sine {
        let square = c.mul(&u, &u);
        let cube = c.mul(&square, &u);
        let half_pi = c.frac_pi_2();
        u = c.mul_div(&cube, &half_pi, &Decimal::from(3));
        u.exp += 3 * x.adjusted();
    } else {
        u.exp += x.adjusted();
    }
    u
}

/// Once z² ≤ (n+1)(n+2), successive magnitudes decrease. The
/// alternating tail has the first omitted sign and is no larger.
fn taylor(x: &Decimal, sine: bool, p: usize) -> Option<(Decimal, Decimal, bool)> {
    let c = Context {
        p,
        ..Context::DEFAULT
    };
    let down = c.with_rounding(Rounding::Floor);
    let up = c.with_rounding(Rounding::Ceiling);
    if 4 * (x.adjusted() + 1) < -(p as i64 + 8) {
        // In each series the relative correction is below x^4. It
        // lies strictly below the last place of either leading bound.
        return Some((leading(down, x, sine), leading(up, x, sine), true));
    }
    let mut lo = Side::new(down, x, sine);
    let mut hi = Side::new(up, x, sine);
    let cutoff = hi.term.adjusted() - p as i64;
    let mut n = u64::from(sine);
    let mut negative = false;
    loop {
        lo.include(&hi, negative);
        hi.include(&lo, negative);
        n = n.checked_add(2)?;
        let divisor = Decimal::from(u128::from(n) * u128::from(n - 1));
        lo.advance(&divisor, n);
        hi.advance(&divisor, n);
        if hi.term.adjusted() < cutoff && hi.square <= divisor {
            if negative {
                hi.sum = hi.c.add(&hi.sum, &hi.term);
            } else {
                lo.sum = lo.c.sub(&lo.sum, &hi.term);
            }
            // Resolve cancellation before multiplying two positive
            // intervals. If positivity is undecided, try more digits.
            if lo.sum <= Decimal::ZERO {
                return None;
            }
            let a = lo.c.mul(&lo.sum, &lo.x);
            let b = hi.c.mul(&hi.sum, &hi.x);
            return Some((a, b, false));
        }
        negative = !negative;
    }
}

/// At integer x, x²/2 modulo two is either zero or one half. For a
/// fractional input compute only the residue needed by the half-turn
/// kernel, with no large integer part in the squared phase.
fn half_turn(x: &Decimal, odd: Option<bool>) -> Option<Decimal> {
    if let Some(odd) = odd {
        return Some(if odd { HALF } else { Decimal::ZERO });
    }
    let places = usize::try_from(-2 * x.exp).ok()?;
    if !fits(2 * places as u64 + 8) {
        return None;
    }
    let modulus = ten(places) * 4u8;
    let residue = x.coeff.big() % &modulus;
    let mut value = Decimal::from((residue.pow(2) % modulus) * 5u8);
    value.exp = -(places as i64) - 1;
    Some(value)
}

/// The rotated tail has reciprocal phase 2/(πx²) and prefactor
/// 1/(πx). Use reciprocals before squaring to avoid phase overflow.
fn tail(out: &mut Context, x: &Decimal, sine: bool, p: usize, neg: bool) -> Option<Decimal> {
    let odd = if x.exp > 0 {
        Some(false)
    } else if x.is_integer() {
        Some(x.coeff.discard(-x.exp, false).0.odd())
    } else {
        None
    };
    if let Some(odd) = odd
        && x.adjusted() > p as i64
    {
        // A and B in the rotated tail are strictly positive. On the
        // axes that fixes the side of ±1/2, even if 1/x² underflows.
        return Some(out.near(&HALF.with_sign(neg), (sine || !odd) ^ neg));
    }
    let phase = half_turn(x, odd)?;
    let mut work = Context {
        p,
        ..Context::DEFAULT
    };
    let sin = oscillatory::outward(&mut work, |c| c.sin_pi_certified(&phase)).ok()?;
    let cos = oscillatory::outward(&mut work, |c| c.cos_pi_certified(&phase)).ok()?;
    let half_pi = oscillatory::outward(&mut work, Context::frac_pi_2).ok()?;
    let inverse_x = oscillatory::outward(&mut work, |c| c.div(&Decimal::ONE, x)).ok()?;
    let inverse = inverse_x
        .square_with(&mut work)
        .ok()?
        .div_with(&half_pi, &mut work)
        .ok()?;
    let scale = inverse_x
        .mul_with(&oscillatory::point(HALF).ok()?, &mut work)
        .ok()?
        .div_with(&half_pi, &mut work)
        .ok()?;
    let part = oscillatory::components(&inverse, &sin, &cos, true, sine, &mut work).ok()?;
    let correction = part.mul_with(&scale, &mut work).ok()?;
    let (lo, hi) = oscillatory::point(HALF)
        .ok()?
        .sub_with(&correction, &mut work)
        .ok()?
        .into_bounds();
    oscillatory::project(out, lo, hi, neg)
}

impl Context {
    /// Normalized Fresnel integral C(x), the integral of cos(πt²/2)
    /// from zero to x. Preserves signed zeros and maps ±∞ to ±1/2.
    ///
    /// Working digits and the number of terms follow the argument and
    /// requested precision. An exact context or exhausted storage returns
    /// NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(10)?;
    /// assert_eq!(cx.fresnel_c(&Decimal::ONE).to_string(), "0.7798934004");
    /// assert_eq!(cx.fresnel_s(&Decimal::ONE).to_string(), "0.4382591474");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn fresnel_c(&mut self, x: &impl Operand) -> Decimal {
        self.fresnel(&x.as_decimal(), false)
    }

    /// Normalized Fresnel integral S(x), the integral of sin(πt²/2)
    /// from zero to x. Preserves signed zeros and maps ±∞ to ±1/2.
    /// The same work limits apply as for [`Self::fresnel_c`].
    pub fn fresnel_s(&mut self, x: &impl Operand) -> Decimal {
        self.fresnel(&x.as_decimal(), true)
    }

    /// Both integrals are odd. Work with positive magnitudes until the
    /// final rounding so floor and ceiling act on the signed endpoints.
    fn fresnel(&mut self, x: &Decimal, sine: bool) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_zero() {
            return self.round(x);
        }
        if x.is_infinite() {
            return self.round(&HALF.with_sign(x.neg));
        }
        let u = x.abs();
        let Some(mut p) = self.places(16) else {
            return self.limit();
        };
        if sine && 3 * u.adjusted() + 4 < self.etiny() - 2 {
            // In this range 0 < S(u) < u³, far below one subnormal unit.
            return self.extreme(x.neg, false);
        }
        // Two inexpensive squares select the tail and size the series.
        // A lower square saturated by overflow still selects the tail.
        let mut down = Context::DEFAULT.with_rounding(Rounding::Floor);
        let mut up = Context::DEFAULT.with_rounding(Rounding::Ceiling);
        let a = down.round(&u);
        let b = up.round(&u);
        let lower_square = down.mul(&a, &a);
        let upper_square = up.mul(&b, &b);
        loop {
            // π/2 > 4/3, so this implies πu²/2 > 16p.
            let result = if lower_square >= Decimal::from(12 * p as u64) {
                tail(self, &u, sine, p, x.neg)
            } else {
                let Some(extra) = usize::try_from(&up.ceil(&upper_square)).ok() else {
                    return self.limit();
                };
                // exp(πu²/2) < 10^(u²). Reserve the cancellation
                // digits and check space for directed products.
                let Some(w) = p
                    .checked_add(extra)
                    .filter(|w| *w <= Context::MAX_PRECISION && fits(4 * *w as u64 + 32))
                else {
                    return self.limit();
                };
                taylor(&u, sine, w).and_then(|(a, b, tiny)| {
                    if tiny {
                        self.fresnel_tiny(a, b, x.neg)
                    } else {
                        oscillatory::project(self, a, b, x.neg)
                    }
                })
            };
            if let Some(value) = result {
                return value;
            }
            let Some(next) = finer(p) else {
                return self.limit();
            };
            p = next;
        }
    }

    /// Each leading endpoint is displaced towards zero by less than one
    /// working unit. The leading upper endpoint is itself excluded.
    fn fresnel_tiny(&mut self, a: Decimal, b: Decimal, negative: bool) -> Option<Decimal> {
        let round = |magnitude: &Decimal| {
            let mut out = *self;
            out.clear_status();
            let v = magnitude.clone().with_sign(negative);
            let z = out.near(&v, !negative);
            (z, out.status())
        };
        let (lo, flags) = round(&a);
        let (hi, other) = round(&b);
        if flags.contains(Status::INEXACT) && flags == other && lo.total_cmp(&hi).is_eq() {
            // Establish inexactness, too. In the tiny path
            // the magnitude is strictly below b and cannot
            // cross the preceding working digit below a.
            let y = lo.abs();
            if y < a || y >= b {
                self.raise(flags);
                return Some(lo);
            }
        }
        None
    }
}

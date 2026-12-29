//! Certify log_b(x) without dividing two already-rounded logarithms.

use num_integer::Integer;

use super::bounds;
use crate::{BigUint, Context, Decimal, Status};

/// The exact rational test can require linearly many divisions of
/// multiprecision integers. Bound their size independently of exponents.
pub(super) const COEFFICIENT_DIGITS: usize = 4096;

/// x = 2^u 5^v a, with gcd(a,10) = 1. Keep the exponent symbolic.
fn factors(x: &Decimal) -> (i128, i128, BigUint) {
    let mut a = x.coeff.big();
    let twos = a.trailing_zeros().unwrap_or(0);
    a >>= twos;
    let e = i128::from(x.exp);
    let mut v = e;
    while &a % 5u8 == BigUint::ZERO {
        a /= 5u8;
        v += 1;
    }
    (e + i128::from(twos), v, a)
}

/// Maintain the original residuals as a^p b^q and a^s b^t. A common
/// integer root implies divisibility at every subtraction of exponents.
/// Each step at least halves a residual and both stay above one, so
/// both row sums are bounded by the original coefficient bit lengths.
fn common_power(mut a: BigUint, mut b: BigUint) -> Option<(i128, i128)> {
    let (mut p, mut q, mut s, mut t) = (1, 0, 0, 1);
    while a != b {
        if a > b {
            let (next, r) = a.div_rem(&b);
            if r != BigUint::ZERO {
                return None;
            }
            a = next;
            q += p;
            t += s;
        } else {
            let (next, r) = b.div_rem(&a);
            if r != BigUint::ZERO {
                return None;
            }
            b = next;
            p += q;
            s += t;
        }
    }
    Some((p + q, s + t))
}

/// For x,base distinct from one, log_base(x)=n/d iff x^d=base^n.
/// Decimal exponents have magnitude below 10^19, so even products of
/// two valuations fit i128 under the coefficient limit.
fn rational(x: &Decimal, base: &Decimal) -> Option<(i128, i128)> {
    let (u, v, a) = factors(x);
    let (s, t, b) = factors(base);
    let (n, d) = match (a == BigUint::ONE, b == BigUint::ONE) {
        (true, true) if s != 0 => (u, s),
        (true, true) => (v, t),
        (false, false) => common_power(a, b)?,
        _ => return None,
    };
    (u * d == s * n && v * d == t * n).then_some((n, d))
}

/// Bound the absolute logarithm in common units of 10^-places.
/// Refine if the enclosure still touches zero.
fn magnitudes(x: &Decimal, places: usize) -> Option<(Decimal, Decimal)> {
    let (lo, hi) = bounds(x, places, false);
    let (lo, hi) = if *x < Decimal::ONE {
        (-hi, -lo)
    } else {
        (lo, hi)
    };
    (lo > crate::BigInt::ZERO).then(|| (Decimal::from(lo), Decimal::from(hi)))
}

mod two;

/// Request enclosing magnitudes for an ordinary logarithm ratio.
fn attempt(cx: Context, x: &Decimal, b: &Decimal, places: usize) -> Option<(Decimal, Status)> {
    let neg = (*x < Decimal::ONE) != (*b < Decimal::ONE);
    ratio(cx, magnitudes(x, places)?, b, places, neg)
}

/// Round both extremal quotients in the actual destination. Sign the
/// numerators before division so directed and signed tie rules apply.
pub(super) fn ratio(
    cx: Context,
    (xl, xh): (Decimal, Decimal),
    b: &Decimal,
    places: usize,
    neg: bool,
) -> Option<(Decimal, Status)> {
    quotient(cx, (xl, xh), magnitudes(b, places)?, neg)
}

/// Positive numerator and denominator intervals with a common scale.
fn quotient(
    cx: Context,
    (xl, xh): (Decimal, Decimal),
    (bl, bh): (Decimal, Decimal),
    neg: bool,
) -> Option<(Decimal, Status)> {
    let round = |n: Decimal, d: Decimal| {
        let mut out = cx;
        out.clear_status();
        let value = out.div(&n.with_sign(neg), &d);
        (value, out.status())
    };
    let (a, left) = round(xl, bh);
    let (z, right) = round(xh, bl);
    (left == right && left.contains(Status::INEXACT) && a.total_cmp(&z).is_eq())
        .then_some((a, left))
}

impl Context {
    /// Certified logarithm of x to a positive finite base other than one.
    /// Follows [`Self::log_base`] at signed zeros, infinities and domain
    /// errors. Rational answers use one context division. For irrational
    /// answers both enclosing quotients must agree on value and flags.
    ///
    /// At most 4,096 coefficient digits per operand for the rational test
    /// and by default 100,000 fractional working places for the logarithms. Exhaustion
    /// gives a quiet NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context,Decimal,Rounding,Status};
    /// let mut cx=Context::new(5)?.with_rounding(Rounding::Ceiling);
    /// assert_eq!(cx.log_base_certified(&Decimal::from(9),&Decimal::from(81)).to_string(), "0.5");
    /// assert_eq!(cx.status(),Status::EMPTY);
    /// assert_eq!(cx.log_base_certified(&Decimal::from(3),&Decimal::from(2)).to_string(),"1.5850");
    /// # Ok::<(),numkit::InvalidContext>(())
    /// ```
    pub fn log_base_certified(&mut self, x: &Decimal, base: &Decimal) -> Decimal {
        self.log_base_certified_with_limit(x, base, self.math_places())
    }

    /// As [`Self::log_base_certified`], with an explicit limit on fractional
    /// working places for both natural logarithms. Special cases and exact
    /// rational classification bypass this budget. In an exact context a
    /// repeating rational follows [`Self::div`] and an irrational result
    /// signals [`Status::INSUFFICIENT_STORAGE`].
    pub fn log_base_certified_with_limit(
        &mut self,
        x: &Decimal,
        base: &Decimal,
        max_precision: usize,
    ) -> Decimal {
        if let Some(z) = self.nan(&[x, base]) {
            return z;
        }
        if !base.is_finite()
            || *base <= Decimal::ZERO
            || *base == Decimal::ONE
            || *x < Decimal::ZERO
        {
            return self.invalid();
        }
        let reverse = *base < Decimal::ONE;
        if x.is_infinite() || x.is_zero() {
            return Decimal::INFINITY.with_sign(reverse ^ x.is_zero());
        }
        if *x == Decimal::ONE {
            return self.round(&Decimal::ZERO.with_sign(reverse));
        }
        if x == base {
            return self.round(&Decimal::ONE);
        }
        if x.is_power_of_ten() && base.is_power_of_ten() {
            return self.div(
                &Decimal::from(x.adjusted()),
                &Decimal::from(base.adjusted()),
            );
        }
        if x.precision().max(base.precision()) > COEFFICIENT_DIGITS {
            return self.limit();
        }
        if let Some((n, d)) = rational(x, base) {
            return self.div(&Decimal::from(n), &Decimal::from(d));
        }
        let limit = max_precision.min(Self::MAX_PRECISION);
        if self.exact || limit < self.p {
            return self.limit();
        }
        let mut places = (self.p + 16).min(limit);
        loop {
            if let Some((z, flags)) = attempt(*self, x, base, places) {
                self.raise(flags);
                return z;
            }
            if places == limit {
                return self.limit();
            }
            places = (2 * places).min(limit);
        }
    }
}

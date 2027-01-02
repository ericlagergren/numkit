//! Real polylogarithms at positive integer orders.

use num_integer::Integer;

use super::certified_log;
use crate::{
    BigInt, BigUint, Context, ConversionError, Decimal, Interval, Operand, Status, coeff::ten,
};

/// Boundary for direct geometric summation.
const DIRECT: Decimal = Decimal::new(75, 2);

/// Private decimal enclosures at the current precision.
type Bounds = Interval<Decimal>;
/// An interval or a failed working operation.
type Evaluation = Result<Bounds, ConversionError>;

/// Small exact integer.
fn point(n: u32) -> Evaluation {
    Bounds::singleton(Decimal::from(n))
}

/// Interval endpoints on the 10^-w grid.
fn interval(lo: BigInt, hi: BigInt, w: usize) -> Evaluation {
    let endpoint = |n| {
        let mut v = Decimal::from(n);
        v.exp = -(w as i64);
        v
    };
    Bounds::new(endpoint(lo), endpoint(hi))
}

/// Scale a nonnegative argument bounded by one, rounding outwards.
fn grid(x: &Decimal, w: usize, up: bool) -> BigUint {
    let shift = x.exp + w as i64;
    if shift >= 0 {
        return x.coeff.scale(shift as usize).big();
    }
    let (q, lost, _) = x.coeff.discard(-shift, false);
    q.big() + u8::from(up && lost)
}

/// Enclose ln(x) at both endpoints of a strictly positive interval.
fn logarithm(x: &Bounds, w: usize) -> Evaluation {
    let (a, b) = x.as_bounds();
    if *a <= Decimal::ZERO {
        return Err(ConversionError::Range);
    }
    let (lo, _) = certified_log::bounds(a, w, false);
    let (_, hi) = certified_log::bounds(b, w, false);
    interval(lo, hi, w)
}

/// For 0 < u ≤ 3/4, sum the series with u factored out to preserve
/// tiny leading terms. Return the positive magnitude for either sign.
fn direct(u: &Bounds, s: u32, alternating: bool, c: &mut Context) -> Evaluation {
    let w = c.p;
    let unit = ten(w);
    let (a, b) = u.as_bounds();
    let (a, b) = (grid(a, w, false), grid(b, w, true));
    let mut lo = BigInt::ZERO;
    let mut hi = BigInt::ZERO;
    let mut left = unit.clone();
    let mut right = unit.clone();
    for k in 1..=10 * w {
        let d = BigUint::from(k).pow(s);
        let h = right.div_ceil(&d);
        let subtract = alternating && k % 2 == 0;
        if k > 1 && h <= BigUint::from(1u8) {
            // Alternating remainder or geometric majorant with ratio 3/4.
            if subtract {
                lo -= BigInt::from(h);
            } else if alternating {
                hi += BigInt::from(h);
            } else {
                hi += BigInt::from(h * 4u8);
            }
            return u.mul_with(&interval(lo, hi, w)?, c);
        }
        let l = &left / d;
        if subtract {
            lo -= BigInt::from(h);
            hi -= BigInt::from(l);
        } else {
            lo += BigInt::from(l);
            hi += BigInt::from(h);
        }
        left = left * &a / &unit;
        right = (right * &b).div_ceil(&unit);
    }
    Err(ConversionError::Range)
}

/// Euler acceleration for −Li_s(−u), 0 < u ≤ 1. The coefficient of
/// (−1)^(k−1) u^k / k^s after N terms, scaled by 2^N, is the sum of
/// binomial(N,j) from j=k to N. The scaled omitted tail lies in (0,1).
fn alternating(u: &Bounds, s: u32, w: usize) -> Evaluation {
    let n = 4 * w;
    let unit = ten(w);
    let (a, b) = u.as_bounds();
    let (a, b) = (grid(a, w, false), grid(b, w, true));
    let mut left = a.clone();
    let mut right = b.clone();
    let mut weight = BigUint::from(1u8) << n;
    let mut choose = BigUint::from(1u8);
    let mut lo = BigInt::ZERO;
    let mut hi = BigInt::ZERO;
    for k in 1..=n {
        weight -= &choose;
        choose *= n + 1 - k;
        choose /= k;
        let d = BigUint::from(k).pow(s);
        let l = BigInt::from(&weight * &left / &d);
        let h = BigInt::from((&weight * &right).div_ceil(&d));
        if k % 2 == 0 {
            lo -= h;
            hi -= l;
        } else {
            lo += l;
            hi += h;
        }
        if a != unit {
            left = left * &a / &unit;
        }
        if b != unit {
            right = (right * &b).div_ceil(&unit);
        }
    }
    hi += BigInt::from(unit);
    interval(lo >> n, -((-hi) >> n), w)
}

/// Li_s(1) = −Li_s(−1)/(1−2^(1−s)) for s ≥ 2.
fn at_one(s: u32, c: &mut Context) -> Evaluation {
    let factor = BigUint::from(1u8) << (s - 1);
    let eta = alternating(&point(1)?, s, c.p)?;
    eta.mul_with(&Bounds::singleton(Decimal::from(factor.clone()))?, c)?
        .div_with(&Bounds::singleton(Decimal::from(factor - 1u8))?, c)
}

/// Duplicate until the argument admits geometric summation. At s ≥ 3,
/// the residual after d duplications is less than 2 · 2^(-2d).
fn duplicate(mut u: Bounds, s: u32, c: &mut Context) -> Evaluation {
    let mut sum = point(0)?;
    let mut weight = point(1)?;
    let divisor = Bounds::singleton(Decimal::from(BigUint::from(1u8) << (s - 1)))?;
    for _ in 0..2 * c.p {
        if *u.as_bounds().1 <= DIRECT {
            let remainder = direct(&u, s, false, c)?;
            return weight.mul_add_with(&remainder, &sum, c);
        }
        let term = alternating(&u, s, c.p)?;
        sum = weight.mul_add_with(&term, &sum, c)?;
        weight = weight.div_with(&divisor, c)?;
        u = u.square_with(c)?;
    }
    weight.mul_add_with(&point(0)?.hull(point(2)?), &sum, c)
}

/// Put F_s(t) = -Li_s(-exp(t)). Then P_s(t) = F_s(t) +
/// (-1)^s F_s(-t) satisfies P_s'(t) = P_{s-1}(t), P_0 = 1.
/// P_s(0) is 2 eta(s) for even s and zero otherwise. Horner evaluation
/// of the integrated polynomial uses the exact integer divisors.
fn inverted(u: &Bounds, s: u32, c: &mut Context) -> Evaluation {
    let reciprocal = point(1)?.div_with(u, c)?;
    let tail = if u64::from(s) >= 4 * c.p as u64 {
        // 0 < v - F_s(ln v) < v² / 2^s ≤ 10^-p for v = 1/u.
        let epsilon = interval(BigInt::ZERO, BigInt::from(1), c.p)?;
        reciprocal.sub_with(&epsilon, c)?
    } else if *reciprocal.as_bounds().1 <= DIRECT {
        direct(&reciprocal, s, true, c)?
    } else {
        alternating(&reciprocal, s, c.p)?
    };
    let t = logarithm(u, c.p)?;
    let mut sum = point(1)?;
    for j in 1..=s {
        sum = sum.mul_with(&t, c)?.div_with(&point(s - j + 1)?, c)?;
        if j % 2 == 0 {
            let eta = if u64::from(j) >= 4 * c.p as u64 {
                let epsilon = interval(BigInt::ZERO, BigInt::from(1), c.p)?;
                point(1)?.sub_with(&epsilon, c)?
            } else {
                alternating(&point(1)?, j, c.p)?
            };
            sum = sum.add_with(&eta.add_with(&eta, c)?, c)?;
        }
    }
    if s.is_multiple_of(2) {
        tail.sub_with(&sum, c)
    } else {
        sum.add_with(&tail, c)?.try_neg()
    }
}

/// Reduce orders one and two by the logarithm, reflection and inversion.
fn bounds(x: &Decimal, s: u32, p: usize) -> Evaluation {
    let c = &mut Context {
        p,
        ..Context::DEFAULT
    };
    let exact = Bounds::singleton(x.clone())?;
    let u = Bounds::singleton(x.abs())?.round_with(c)?;
    if *u.as_bounds().1 <= DIRECT {
        let magnitude = direct(&u, s, x.neg, c)?;
        return if x.neg {
            magnitude.try_neg()
        } else {
            Ok(magnitude)
        };
    }
    if s == 1 {
        let complement = point(1)?.sub_with(&exact, c)?;
        return logarithm(&complement, p)?.try_neg();
    }
    if *x == Decimal::ONE {
        return at_one(s, c);
    }
    if x.neg {
        if *x >= -Decimal::ONE {
            return alternating(&u, s, p)?.try_neg();
        }
        if s > 2 {
            return inverted(&u, s, c);
        }
        // Li₂(−u) + Li₂(−1/u) = −Li₂(1) − ln²(u)/2.
        let reciprocal = point(1)?.div_with(&u, c)?;
        let magnitude = if *reciprocal.as_bounds().1 <= DIRECT {
            direct(&reciprocal, 2, true, c)?
        } else {
            alternating(&reciprocal, 2, p)?
        };
        let square = logarithm(&u, p)?.square_with(c)?;
        return magnitude
            .sub_with(&at_one(2, c)?, c)?
            .sub_with(&square.div_with(&point(2)?, c)?, c);
    }
    if s == 2 && *x > Decimal::ONE {
        let log = logarithm(&u, p)?;
        let endpoint = at_one(2, c)?;
        if *x < Decimal::new(15, 1) {
            // Re Li₂(x) = ζ(2) − ln(x) ln(x−1) − Li₂(1−x).
            // Take the displacement from the exact argument near 1.
            let d = exact.sub_with(&point(1)?, c)?;
            let product = log.mul_with(&logarithm(&d, p)?, c)?;
            return endpoint
                .sub_with(&product, c)?
                .add_with(&direct(&d, 2, true, c)?, c);
        }
        // Re Li₂(x) = 2ζ(2) − ln²(x)/2 − Li₂(1/x), with 1/x ≤ 2/3.
        let reciprocal = point(1)?.div_with(&u, c)?;
        let correction = log.square_with(c)?.div_with(&point(2)?, c)?;
        return endpoint
            .add_with(&endpoint, c)?
            .sub_with(&correction, c)?
            .sub_with(&direct(&reciprocal, 2, false, c)?, c);
    }
    if s == 2 {
        // Compute the complement before rounding x near one.
        let complement = point(1)?.sub_with(&exact, c)?;
        let product = logarithm(&u, p)?.mul_with(&logarithm(&complement, p)?, c)?;
        return at_one(2, c)?
            .sub_with(&product, c)?
            .sub_with(&direct(&complement, 2, false, c)?, c);
    }
    if *u.as_bounds().1 == Decimal::ONE {
        // 0 < Li_s(1) − Li_s(x) < 2(1−x) by 1−x^k ≤ k(1−x)
        // and ζ(s−1) < 2. Avoid repeated squaring near one.
        let endpoint = at_one(s, c)?;
        let width = point(1)?.sub_with(&u, c)?.mul_with(&point(2)?, c)?;
        return endpoint.sub_with(&width, c);
    }
    duplicate(u, s, c)
}

impl Context {
    /// Real dilogarithm Li₂(x) on x ≤ 1. See [`Self::polylog`] for
    /// special cases, rounding and resource limits.
    pub fn dilog(&mut self, x: &impl Operand) -> Decimal {
        self.polylog(2, x)
    }

    /// Real part of the dilogarithm on the entire real axis.
    /// Unlike [`Self::dilog`], this continues across the branch cut at 1.
    /// Both infinities give negative infinity. The same precision limits
    /// as [`Self::polylog`] apply.
    pub fn dilog_real(&mut self, x: &impl Operand) -> Decimal {
        let x = x.as_decimal();
        if x.is_nan() || *x <= Decimal::ONE {
            return self.dilog(&*x);
        }
        if x.is_infinite() {
            return Decimal::NEG_INFINITY;
        }
        self.polylog_series(2, &x)
    }

    /// Real polylogarithm Liₛ(x) for positive integer orders.
    /// On |x| < 1 its defining series sums xᵏ/kˢ over k ≥ 1.
    /// All orders support finite x ≤ 1. Both zero signs are preserved. At x = 1,
    /// Li₁ returns +∞ with division by zero. At −∞ every supported
    /// order gives −∞. Arguments above one cross the real branch cut
    /// and signal invalid operation.
    ///
    /// Order zero, exhausted workspace and unresolved evaluations return quiet
    /// NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut c = Context::new(10)?;
    /// assert_eq!(c.dilog(&Decimal::ONE).to_string(), "1.644934067");
    /// assert_eq!(c.polylog(3, &Decimal::ONE).to_string(), "1.202056903");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn polylog(&mut self, s: u32, x: &impl Operand) -> Decimal {
        let x = x.as_decimal();
        if let Some(nan) = self.nan(&[&x]) {
            return nan;
        }
        if s == 0 {
            return self.limit();
        }
        if *x > Decimal::ONE {
            return self.invalid();
        }
        if x.is_zero() {
            return self.round(&x);
        }
        if x.is_infinite() {
            return Decimal::NEG_INFINITY;
        }
        if s == 1 && *x == Decimal::ONE {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY;
        }
        self.polylog_series(s, &x)
    }

    /// Refine a finite nonzero argument until both endpoints round together.
    fn polylog_series(&mut self, s: u32, x: &Decimal) -> Decimal {
        if self.exact {
            return self.limit();
        }
        // Near zero the magnitude is below 2|x|, with the same sign.
        // Project below the destination grid before a scratch operation
        // can enclose the nonzero argument by an interval touching zero.
        if x.adjusted() < self.etiny() - 2 {
            return self.signal_underflow(x.neg);
        }
        let Some(mut p) = self.places(0) else {
            return self.limit();
        };
        // For 0 < x ≤ 1 the tail is bounded by 3 x² / 2^s for s ≥ 2
        // (first term plus integral). For x < 0, use the integral for
        // -Li_s(-u) with u = |x| and bound 1 - 1/(1+t) by t.
        // A strict positive perturbation smaller than the input and
        // output grids suffices even at a directed rounding boundary.
        let places = x.precision().max(self.p) as i64 + x.adjusted().max(0) + 10;
        if i64::from(s) / 4 >= places {
            return self.near(x, false);
        }
        loop {
            let Ok(estimate) = bounds(x, s, p) else {
                return self.limit();
            };
            if !estimate.contains_zero() {
                let (lo, hi) = estimate.as_bounds();
                let round = |v, upper| {
                    let mut c = *self;
                    c.clear_status();
                    let z = c.near(v, upper);
                    (z, c.status())
                };
                let (a, flags) = round(lo, false);
                let (b, other) = round(hi, true);
                if (a <= *lo || a >= *hi)
                    && a.total_cmp(&b).is_eq()
                    && flags == other
                    && flags.contains(Status::INEXACT)
                {
                    self.raise(flags);
                    return a;
                }
            }
            let Some(next) = crate::math::finer(p) else {
                return self.limit();
            };
            p = next;
        }
    }
}

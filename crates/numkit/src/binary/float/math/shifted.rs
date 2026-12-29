//! Directed binary shifted logarithms and exponentials.

mod exponential;

use super::{
    BigUint, Context, Float, Rounding, Status,
    logaddexp::{correction, series},
};

/// Test a normalized significand against 5^k. The bit length rules
/// out sparse exponents before exponentiation.
fn power_of_five(m: &BigUint, k: i64) -> bool {
    if k <= 0 || 2 * k >= m.bits() as i64 {
        return false;
    }
    let mut m = m.clone();
    crate::coeff::fives(&mut m, k as u64) == k as u64 && m == BigUint::ONE
}

/// For a nonzero dyadic x, 1+x can equal 10^k only at a positive
/// integer k. Powers of two also allow negative exponents.
fn exact_exponent(x: &Float, decimal: bool) -> Option<i64> {
    if decimal {
        if x.neg || x.exp != 0 {
            return None;
        }
        let n = &x.sig + 1u8;
        let k = n.trailing_zeros()? as i64;
        return power_of_five(&(n >> k), k).then_some(k);
    }
    let width = x.sig.bits() as i64;
    if x.sig.trailing_ones() != x.sig.bits() {
        return None;
    }
    if x.neg {
        (x.exp == -width).then_some(-width)
    } else {
        (x.exp == 0).then_some(width)
    }
}

/// For −1/2 < x < 1, keep the leading power of two of |x| separate.
/// This protects the relative accuracy even below the working context's
/// smallest normal exponent. The remaining factor uses z = |x|/(2+x).
fn small(x: &Float, down: &mut Context, up: &mut Context) -> Option<(Float, Float, i64)> {
    let two = Float::from(2);
    let a = down.add(&two, x);
    let b = up.add(&two, x);
    let abs = x.abs();
    let lo = down.div(&abs, &b);
    let hi = up.div(&abs, &a);
    let (l, h) = series(&lo, &hi, down, up)?;
    let k = x.adjusted();
    let m = Float::finite(false, x.sig.clone(), x.exp - k + 1);
    let left = down.div(&m, &b);
    let right = up.div(&m, &a);
    let lo = down.mul(&left, &l);
    let hi = up.mul(&right, &h);
    Some(if x.neg { (-hi, -lo, k) } else { (lo, hi, k) })
}

/// Write 1+x = 2^k (1+t), with 0 ≤ t ≤ 2. Near −1 the exact
/// subtraction needs only the original significand width. For x ≥ 1
/// add 2^−k to the reduced mantissa with directed sticky alignment.
fn reduced(x: &Float, down: &mut Context, up: &mut Context) -> (Float, Float, i64) {
    let (m, k, extra) = if x.neg {
        let v = Float::finite(false, (BigUint::ONE << x.precision()) - &x.sig, x.exp);
        let k = v.adjusted();
        (Float::finite(false, v.sig, v.exp - k), k, Float::ZERO)
    } else {
        let k = x.adjusted();
        (
            Float::finite(false, x.sig.clone(), x.exp - k),
            k,
            Float::finite(false, BigUint::ONE, -k),
        )
    };
    let lo = down.sub(&m, &Float::ONE);
    let hi = up.sub(&m, &Float::ONE);
    (down.add(&lo, &extra), up.add(&hi, &extra), k)
}

/// Return endpoints scaled by the same power of two, still unrounded
/// to the destination. The base conversion uses ln(10) = 3 ln(2) + ln(5/4).
fn bounds(x: &Float, decimal: bool, bits: usize) -> Option<(Float, Float, i64)> {
    let c = Context::new(bits).ok()?;
    let mut down = c.with_rounding(Rounding::Floor);
    let mut up = c.with_rounding(Rounding::Ceiling);
    let (l2, h2) = correction(&Float::ONE, &Float::ONE, &mut down, &mut up)?;
    let direct = if x.neg {
        x.adjusted() < -1
    } else {
        x.adjusted() < 0
    };
    let (lo, hi, scale) = if direct {
        small(x, &mut down, &mut up)?
    } else {
        let (a, b, k) = reduced(x, &mut down, &mut up);
        let (l, h) = correction(&a, &b, &mut down, &mut up)?;
        let n = Float::from(k);
        let (al, ah) = if k < 0 { (&h2, &l2) } else { (&l2, &h2) };
        (down.fma(&n, al, &l), up.fma(&n, ah, &h), 0)
    };
    let (a, b) = base_log(l2, h2, decimal, &mut down, &mut up)?;
    let (left, right) = if x.neg { (a, b) } else { (b, a) };
    Some((down.div(&lo, &left), up.div(&hi, &right), scale))
}

/// Convert the enclosure of ln 2 to ln 10 when requested.
fn base_log(
    l2: Float,
    h2: Float,
    decimal: bool,
    down: &mut Context,
    up: &mut Context,
) -> Option<(Float, Float)> {
    if !decimal {
        return Some((l2, h2));
    }
    let quarter = Float::finite(false, BigUint::ONE, -2);
    let (l, h) = correction(&quarter, &quarter, down, up)?;
    let three = Float::from(3);
    Some((down.fma(&three, &l2, &l), up.fma(&three, &h2, &h)))
}

impl Context {
    /// Round log₂(1+x) directly, preserving signed zero. An input of −1
    /// raises [`Status::DIVISION_BY_ZERO`]. Smaller inputs are invalid.
    /// Exact powers are recognized before rounding. Series require a
    /// finite precision and at least one extra working bit. Unresolved
    /// cases return NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::binary::{Context, Float};
    /// let mut c = Context::UNLIMITED;
    /// assert_eq!(c.log2p1(&Float::from(7)), Float::from(3));
    /// ```
    pub fn log2p1(&mut self, x: &Float) -> Float {
        self.shifted_log(x, false)
    }

    /// Round log₁₀(1+x) directly. Special values and work limits follow
    /// [`Self::log2p1`]. Exact powers of ten bypass the series.
    pub fn log10p1(&mut self, x: &Float) -> Float {
        self.shifted_log(x, true)
    }

    /// Recognize exact integer answers first. All other finite answers
    /// are irrational, so the final endpoints must agree on inexactness.
    fn shifted_log(&mut self, x: &Float, decimal: bool) -> Float {
        if x.is_nan() || x.is_zero() || *x == Float::INFINITY {
            return self.round(x);
        }
        if *x < -Float::ONE {
            return self.invalid();
        }
        if *x == -Float::ONE {
            self.flags |= Status::DIVISION_BY_ZERO;
            return -Float::INFINITY;
        }
        if let Some(k) = exact_exponent(x, decimal) {
            return self.round(&Float::from(k));
        }
        if self.exact {
            return self.storage();
        }
        // For x = base^k, 0 < log_base(1+x) − k < 2^(1−k).
        // Avoid chasing a tiny correction to a representable integer.
        if !x.neg && x.exp > self.precision() as i64 + 5 {
            let power = if decimal {
                power_of_five(&x.sig, x.exp)
            } else {
                x.sig == BigUint::ONE
            };
            if power {
                return self.near(&Float::from(x.exp), false);
            }
        }
        self.refine_shifted(|bits| bounds(x, decimal, bits), Self::round)
    }

    /// Project both endpoints, including any final subtraction, to
    /// independent copies of the destination. All exact cases and
    /// midpoints must have been handled before entering this loop.
    fn refine_shifted(
        &mut self,
        enclose: impl Fn(usize) -> Option<(Float, Float, i64)>,
        project: fn(&mut Self, &Float) -> Float,
    ) -> Float {
        let precision = self.precision();
        for bits in self.refinement_bits().filter(|&bits| bits > precision) {
            if !Self::fits_bits(2 * bits + 1) {
                break;
            }
            let Some((mut lo, mut hi, shift)) = enclose(bits) else {
                break;
            };
            lo.exp += shift;
            hi.exp += shift;
            let mut left = *self;
            let mut right = *self;
            left.clear_status();
            right.clear_status();
            let a = project(&mut left, &lo);
            let b = project(&mut right, &hi);
            if a.total_cmp(&b).is_eq()
                && left.status() == right.status()
                && left.status().contains(Status::INEXACT)
            {
                self.flags |= left.status();
                return a;
            }
        }
        self.storage()
    }
}

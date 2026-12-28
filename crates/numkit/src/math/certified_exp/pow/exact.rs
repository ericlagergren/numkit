//! Powers with an integer certificate. Keep preferred integer exponents
//! distinct from the full-width decimal fractional-power convention.

use num_integer::Integer;

use crate::{Context, Decimal, MAX_EXPONENT, Small, Status};

/// Clipping this far outside the global range cannot affect a final
/// projection. All retained coefficients are much shorter than the gap.
fn bounded(e: i128) -> i64 {
    const B: i128 = 2 * MAX_EXPONENT as i128;
    e.clamp(-B, B) as i64
}

/// For an integer exponent produce an exact product or reciprocal when
/// it could terminate at p digits. None proves an inexact projection.
pub(super) fn integer(
    cx: &mut Context,
    x: &Decimal,
    y: &Decimal,
    neg: bool,
    limit: usize,
) -> Option<Decimal> {
    let zeros = x.trailing_zeros();
    let digits = x.precision() - zeros;
    let ten = digits == 1 && x.coeff.digit(zeros) == 1;
    // An unrepresentable exponent exceeds every product budget and
    // saturates every nonzero base-ten exponent after multiplication.
    let n = i64::try_from(y).unwrap_or(if y.neg { i64::MIN } else { i64::MAX });
    if n == 1 {
        return Some(cx.round(x));
    }
    let count = n.unsigned_abs();
    let cap = limit.min(4 * cx.p);
    if !ten && count > (cap / digits) as u64 {
        // For the stripped coefficient m > 1, m ≥ 2^digits. For a
        // terminating reciprocal, m is 2^r or 5^r with r ≥ digits,
        // so its stripped coefficient also grows at least this fast.
        // If the explicit budget intervenes before that proof applies,
        // an approximation would risk adding spurious inexactness.
        let short = count < (4 * cx.p).div_ceil(digits) as u64;
        return (cx.exact || short).then(|| cx.limit());
    }
    let e = i128::from(x.exp) + zeros as i128;
    let product = if ten {
        Small(1)
    } else {
        x.coeff.discard(zeros as i64, false).0.pow(count as usize)
    };
    let exp = bounded(e * i128::from(count));
    if y.neg {
        let denominator = Decimal::raw(neg, product, exp);
        return Some(cx.div(&Decimal::ONE, &denominator));
    }
    // Keep at most one extra zero past precision to signal Rounded.
    // Exact contexts must retain every preferred zero.
    let pad = zeros.saturating_mul(usize::try_from(count).unwrap_or(usize::MAX));
    let keep = if cx.exact {
        if product.digits().saturating_add(pad) > limit {
            return Some(cx.limit());
        }
        pad
    } else {
        pad.min((cx.p + 1).saturating_sub(product.digits()))
    };
    Some(cx.finish(
        Decimal::raw(neg, product.scale(keep), exp - keep as i64),
        false,
    ))
}

/// Return a small reduced fraction. After removing trailing zeros
/// the denominator is at least 2^k when k fractional places remain.
fn ratio(y: &Decimal) -> Option<(i32, u32)> {
    let zeros = y.trailing_zeros();
    let k = -(y.exp + zeros as i64);
    if !(1..=10).contains(&k) || y.precision() - zeros > 20 {
        return None;
    }
    let Small(m) = y.coeff.discard(zeros as i64, false).0 else {
        return None;
    };
    let d = 10u128.pow(k as u32);
    let gcd = m.gcd(&d);
    let n = d / gcd;
    if n > 1024 {
        return None;
    }
    let m = i32::try_from(m / gcd).ok()?;
    Some((if y.neg { -m } else { m }, n as u32))
}

/// Recognize integral k·y for x = 10^k even when the reduced denominator
/// exceeds the root-degree cap. The denominator must divide |k|.
fn shift(x: &Decimal, y: &Decimal, limit: usize) -> Option<i64> {
    if !x.is_power_of_ten() {
        return None;
    }
    let zeros = y.trailing_zeros();
    let cut = -(y.exp + zeros as i64);
    if cut > 63 || y.precision() - zeros > limit.min(84) {
        return None;
    }
    let k = x.adjusted();
    let m = y.coeff.discard(zeros as i64, false).0;
    let (q, lost, _) = m
        .mul(&Small(u128::from(k.unsigned_abs())))
        .discard(cut, false);
    if lost {
        return None;
    }
    let e = match q {
        Small(v) => v.min(2 * MAX_EXPONENT as u128) as i64,
        _ => 2 * MAX_EXPONENT,
    };
    Some(if y.neg ^ (k < 0) { -e } else { e })
}

/// Use the integer root kernel when both its powered radicand and its
/// final guard scaling are within budget. Test the domain before calling
/// this function since Decimal power rejects all fractional negative bases.
pub(super) fn fractional(
    cx: &mut Context,
    x: &Decimal,
    y: &Decimal,
    limit: usize,
) -> Option<Decimal> {
    let mut trial = *cx;
    trial.clear_status();
    // Full padding already puts the result below Etop. A clamp on an
    // intermediate exact root would introduce a spurious condition.
    trial.clamp = false;
    let mut z = if let Some(e) = shift(x, y, limit) {
        trial.finish(Decimal::raw(false, Small(1), e), false)
    } else {
        let (m, n) = ratio(y)?;
        let zeros = x.trailing_zeros();
        let digits = x.precision() - zeros;
        let power = m.unsigned_abs() as usize;
        let degree = n as usize;
        let exp = x.exp + zeros as i64;
        let pad = (i128::from(exp) * power as i128).rem_euclid(i128::from(n)) as usize;
        if power > limit.saturating_sub(pad) / digits {
            return None;
        }
        let size = power * digits + pad;
        let extra = if y.neg {
            (cx.p + size.div_ceil(degree)) * degree + 1
        } else {
            (cx.p + 1) * degree
        };
        let base = Decimal::raw(false, x.coeff.discard(zeros as i64, false).0, exp);
        if extra <= limit {
            trial.pow_ratio(&base, m, n)
        } else {
            // The powered radicand fits. An exact positive power needs
            // no further guard scaling. Probe it independently of the
            // denominator division to avoid a nonterminating reciprocal.
            let mut exact = Context::UNLIMITED;
            let root = exact.pow_ratio(&base, m.abs(), n);
            if !root.is_finite()
                || root.is_zero()
                || !(exact.status().is_empty() || exact.status() == Status::SUBNORMAL)
            {
                return None;
            }
            if y.neg {
                trial.div(&Decimal::ONE, &root)
            } else {
                trial.round(&root)
            }
        }
    };
    let flags = trial.status();
    if flags.intersects(Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE) {
        return None;
    }
    if z.is_finite() && !z.is_zero() {
        let room = usize::try_from(z.exp - cx.etiny()).unwrap_or(usize::MAX);
        let add = room.min(cx.p - z.precision());
        z.coeff = z.coeff.scale(add);
        z.exp -= add as i64;
    }
    // Decimal fractional powers signal both conditions even for
    // representable values. Tininess is detected before rounding.
    cx.raise(flags | Status::ROUNDED | Status::INEXACT);
    if flags.contains(Status::SUBNORMAL) {
        cx.raise(Status::UNDERFLOW);
    }
    Some(z)
}

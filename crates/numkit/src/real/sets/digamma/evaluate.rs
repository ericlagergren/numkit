//! Directed digamma via a finite shift and the signed Binet remainder.

use crate::{
    Context, Decimal, Rounding,
    discrete::bernoulli,
    real::{Bounds, RealError},
};

/// Largest working precision for an endpoint near a zero of ψ.
const WORK: usize = 320;

/// Largest Bernoulli index pair used in a single attempt.
const TERMS: u32 = 96;

/// Exact integer singleton.
fn integer(n: u32) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(Decimal::from(n))?)
}

/// Choose k in 0..=64 minimizing |x+k| over supported arguments.
pub(super) fn nearest(x: &Decimal) -> i32 {
    (0..64)
        .find(|&j| *x >= Decimal::new(i128::from(-10 * j - 5), 1))
        .unwrap_or(64)
}

/// Return t and the corrections in ψ(x) = ψ(t) − Σ 1/(x+j).
/// Compute the displacement from the nearest pole before rounding
/// x. Keep its reciprocal separate so the regular part retains its
/// sign even when it is much smaller than the pole term.
fn shift(x: &Decimal, work: Context) -> Result<(Bounds, Bounds, Bounds), RealError> {
    let target = 3 * work.precision() as i32;
    if *x >= Decimal::from(target) {
        return Ok((Bounds::singleton(x.clone())?, integer(0)?, integer(0)?));
    }
    let offset = nearest(x);
    let mut down = work.with_rounding(Rounding::Floor);
    let mut up = work.with_rounding(Rounding::Ceiling);
    let a = down.add(x, &Decimal::from(offset));
    let b = up.add(x, &Decimal::from(offset));
    if a <= Decimal::ZERO && b >= Decimal::ZERO {
        return Err(RealError::Limit);
    }
    let first = down.div(&Decimal::ONE, &b);
    let last = up.div(&Decimal::ONE, &a);
    if !first.is_finite() || !last.is_finite() {
        return Err(RealError::Limit);
    }
    let principal = Bounds::new(first, last)?;
    let mut lo = Decimal::ZERO;
    let mut hi = Decimal::ZERO;
    let steps = target + 64;
    for j in 0..steps {
        if j == offset {
            continue;
        }
        // Each remaining denominator has magnitude at least 1/2.
        let k = Decimal::from(j - offset);
        let left = down.add(&a, &k);
        let right = up.add(&b, &k);
        if left <= Decimal::ZERO && right >= Decimal::ZERO {
            return Err(RealError::Limit);
        }
        let low = down.div(&Decimal::ONE, &right);
        let high = up.div(&Decimal::ONE, &left);
        lo = down.add(&lo, &low);
        hi = up.add(&hi, &high);
    }
    if !lo.is_finite() || !hi.is_finite() {
        return Err(RealError::Limit);
    }
    let k = Decimal::from(steps - offset);
    let t = Bounds::new(down.add(&a, &k), up.add(&b, &k))?;
    Ok((t, Bounds::new(lo, hi)?, principal))
}

/// Natural log on positive t, with an explicit certification budget.
pub(super) fn log(t: &Bounds, work: Context) -> Result<Bounds, RealError> {
    let (a, b) = t.as_bounds();
    let bound = |x, mode| work.with_rounding(mode).ln_certified_with_limit(x, 1024);
    let lo = bound(a, Rounding::Floor);
    let hi = bound(b, Rounding::Ceiling);
    if !lo.is_finite() || !hi.is_finite() {
        return Err(RealError::Limit);
    }
    Ok(Bounds::new(lo, hi)?)
}

/// For positive t, expand 1/(s²+t²) in Binet's integral (DLMF
/// 5.9.15). The first omitted correction bounds the remainder in
/// both magnitude and sign, even if the last term is not small.
fn asymptotic(t: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
    let u = integer(1)?.div_with(t, cx)?;
    let square = u.square_with(cx)?;
    let mut power = integer(1)?;
    let mut sum = log(t, *cx)?.sub_with(&u.div_with(&integer(2)?, cx)?, cx)?;
    let cutoff = 8 - cx.precision() as i64;
    for r in 1..=TERMS {
        power = power.mul_with(&square, cx)?;
        let coefficient = Bounds::from_rational(&bernoulli(2 * r)?, cx)?;
        let term = coefficient
            .mul_with(&power, cx)?
            .div_with(&integer(2 * r)?, cx)?;
        let (lo, hi) = term.as_bounds();
        let small = |x: &Decimal| x.is_zero() || x.adjusted() < cutoff;
        if r == TERMS || (small(lo) && small(hi)) {
            return Ok(sum.sub_with(&term.hull(integer(0)?), cx)?);
        }
        sum = sum.sub_with(&term, cx)?;
    }
    Err(RealError::Limit)
}

/// Recompute near zeros to recover digits lost in cancellation. A
/// wider enclosure at the cap still bounds the whole point image.
pub(super) fn endpoint(x: &Decimal, mut out: Context) -> Result<Bounds, RealError> {
    let p = out.precision();
    let mut digits = p + 24;
    loop {
        let mut work = Context::new(digits).map_err(|_| RealError::Limit)?;
        let (t, correction, principal) = shift(x, work)?;
        let regular = asymptotic(&t, &mut work)?.sub_with(&correction, &mut work)?;
        let y = regular.sub_with(&principal, &mut work)?;
        let (lo, hi) = y.as_bounds();
        if digits == WORK
            || (!y.contains_zero()
                && lo.adjusted().min(hi.adjusted()) + digits as i64 >= p as i64 + 12)
        {
            return Ok(y.round_with(&mut out)?);
        }
        digits = (2 * digits).min(WORK);
    }
}

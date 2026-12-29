//! Positive series and integral bounds for the gamma and beta tails.
//! All partial sums, scale factors and omitted tails are rounded outward.
use crate::{Context, ConversionError, Decimal, Interval, Rounding, interval::directed};

#[cfg(test)]
mod tests;

/// Bounds at one working precision.
type B = Interval<Decimal>;
/// A range failure propagates. Inexact requests another pass.
type Pass = Result<B, ConversionError>;

/// Evaluate the arguments giving the lower and upper bound, respectively.
/// The caller chooses their order according to the function's monotonicity.
pub(super) fn directed_bounds(
    c: &mut Context,
    (left, right): (&Decimal, &Decimal),
    f: impl Fn(&mut Context, &Decimal) -> Decimal,
) -> Pass {
    B::new(
        directed(c, Rounding::Floor, |c| f(c, left))?,
        directed(c, Rounding::Ceiling, |c| f(c, right))?,
    )
}

/// Directed logarithm of gamma, with arguments ordered by the caller.
fn log_gamma_bounds(c: &mut Context, ends: (&Decimal, &Decimal)) -> Pass {
    directed_bounds(c, ends, |c, x| c.log_gamma(x).0)
}

/// Directed logarithm of gamma at an exact shape.
pub(super) fn log_gamma(c: &mut Context, x: &Decimal) -> Pass {
    log_gamma_bounds(c, (x, x))
}

/// Positive integer, including zero.
fn int(n: usize) -> B {
    B::finite_point(Decimal::from(n))
}

/// Difference from one, retaining both directed endpoints.
pub(super) fn complement(c: &mut Context, b: &B) -> Pass {
    B::decimal_point(1, 0).sub_with(b, c)
}

/// Clip to the probability domain before complementing.
fn finish(c: &mut Context, b: B, flip: bool) -> Pass {
    let b = b.intersection(B::UNIT).ok_or(ConversionError::Invalid)?;
    if flip { complement(c, &b) } else { Ok(b) }
}

/// A series of positive terms. Given t_n and an upper bound r<1
/// on all following ratios, the remaining sum is at most t_n*r/(1-r).
/// For the beta series, `ab` encloses the sum of the shapes.
fn series(c: &mut Context, x: &B, a: &B, ab: Option<&B>) -> Pass {
    let mut sum = B::decimal_point(1, 0);
    let mut term = sum.clone();
    let mut k = 0usize;
    loop {
        let next = k.checked_add(1).ok_or(ConversionError::Range)?;
        let den = a.add_with(&int(next), c)?;
        let ratio = if let Some(ab) = ab {
            ab.add_with(&int(k), c)?.mul_with(x, c)?.div_with(&den, c)?
        } else {
            x.div_with(&den, c)?
        };
        // The beta ratios decrease to x for b>=1, and increase to x otherwise.
        let mut r = ratio.as_bounds().1;
        if ab.is_some() && r < x.as_bounds().1 {
            r = x.as_bounds().1;
        }
        let last = term.as_bounds().1;
        if r < &Decimal::ONE
            && (last.is_zero() || last.adjusted() < sum.as_bounds().0.adjusted() - (c.p as i64))
        {
            let gap = c.with_rounding(Rounding::Floor).sub(&Decimal::ONE, r);
            let mut up = c.with_rounding(Rounding::Ceiling);
            let rem = up.div(last, &gap);
            let (lo, hi) = sum.into_bounds();
            return B::new(lo, up.add(&hi, &rem));
        }
        term = term.mul_with(&ratio, c)?;
        sum = sum.add_with(&term, c)?;
        k = next;
    }
}

/// H = integral exp(-xt) (1+t)^(a-1) dt over [0,infinity).
/// Let J_n insert (t/(1+t))^n into this integral. Integration by
/// parts gives J_n/J_(n-1) = n/(x+2n+1-a-(n+1-a)J_(n+1)/J_n).
/// The omitted ratio is in [0,1]. All denominators are positive
/// for x>=a. Repeat from farther out until the width is small.
fn upper(c: &mut Context, x: &B, a: &B) -> Pass {
    let base = x.sub_with(a, c)?.add_with(&B::decimal_point(1, 0), c)?;
    let mut depth = 8usize;
    loop {
        let mut r = B::UNIT;
        for n in (0..depth).rev() {
            let offset = int(n + 1).sub_with(a, c)?;
            let d = base
                .add_with(&int(2 * n), c)?
                .sub_with(&offset.mul_with(&r, c)?, c)?;
            if d.contains_zero() {
                return Err(ConversionError::Inexact);
            }
            r = int(n.max(1)).div_with(&d, c)?;
            if n != 0 {
                r = finish(c, r, false)?;
            }
        }
        let width = r.width_with(c)?;
        if width.is_zero()
            || width.adjusted() < r.as_bounds().0.adjusted() - (c.p.saturating_sub(10) as i64)
        {
            return Ok(r);
        }
        depth = depth.checked_mul(2).ok_or(ConversionError::Range)?;
    }
}

/// Gamma probability for finite positive operands.
pub(super) fn gamma(c: &mut Context, x: &Decimal, a: &Decimal, q: bool) -> Pass {
    let value = B::finite_point(x.clone());
    let shape = B::finite_point(a.clone());
    let mut log = value
        .ln_with(c)?
        .mul_with(&shape, c)?
        .sub_with(&value, c)?
        .sub_with(&log_gamma(c, a)?, c)?;
    // Near the center the positive series is much faster than the
    // fraction. If x is small, recomputing a complement costs at most
    // a few extra digits unless the shape itself approaches zero.
    let high = x > a
        && *x >= Decimal::new(5, 1)
        && (*x > Decimal::from(c.p / 3) || a.adjusted() < -(c.p as i64));
    let factor = if high {
        upper(c, &value, &shape)?
    } else {
        log = log.sub_with(&shape.ln_with(c)?, c)?;
        series(c, &value, &shape, None)?
    };
    let result = log.exp_with(c)?.mul_with(&factor, c)?;
    finish(c, result, high != q)
}

/// Enclose log gamma of a sum, using monotonicity above two and
/// recurrence if the interval lies near the minimum.
fn log_sum(c: &mut Context, s: &B) -> Pass {
    let (lo, hi) = s.as_bounds();
    if s.is_singleton() {
        return log_gamma(c, lo);
    }
    if lo >= &Decimal::from(2) {
        return log_gamma_bounds(c, (lo, hi));
    }
    let shifted = s.add_with(&B::decimal_point(2, 0), c)?;
    log_gamma_bounds(c, shifted.as_bounds())?
        .sub_with(&s.ln_with(c)?, c)?
        .sub_with(&s.add_with(&B::decimal_point(1, 0), c)?.ln_with(c)?, c)
}

/// Reciprocal beta normalization in logarithmic form.
pub(super) fn beta_normalization(c: &mut Context, a: &Decimal, b: &Decimal) -> Pass {
    let sum = B::finite_point(a.clone()).add_with(&B::finite_point(b.clone()), c)?;
    log_beta(c, a, b, &sum)
}

/// Normalize with the same enclosure of a+b used by the beta series.
fn log_beta(c: &mut Context, a: &Decimal, b: &Decimal, sum: &B) -> Pass {
    log_sum(c, sum)?
        .sub_with(&log_gamma(c, a)?, c)?
        .sub_with(&log_gamma(c, b)?, c)
}

/// Euler transformation of the incomplete beta hypergeometric series.
/// The prefactor is x^a (1-x)^b / (a B(a,b)).
pub(super) fn beta(c: &mut Context, x: &Decimal, a: &Decimal, b: &Decimal, q: bool) -> Pass {
    let flip = x > &Decimal::new(5, 1);
    let (a, b) = if flip { (b, a) } else { (a, b) };
    let (u, v) = (B::finite_point(a.clone()), B::finite_point(b.clone()));
    let x = B::finite_point(x.clone());
    let one_minus_x = complement(c, &x)?;
    let (z, other) = if flip {
        (one_minus_x, x)
    } else {
        (x, one_minus_x)
    };
    let sum = u.add_with(&v, c)?;
    let log = log_beta(c, a, b, &sum)?
        .sub_with(&u.ln_with(c)?, c)?
        .add_with(&z.ln_with(c)?.mul_with(&u, c)?, c)?
        .add_with(&other.ln_with(c)?.mul_with(&v, c)?, c)?;
    let factor = series(c, &z, &u, Some(&sum))?;
    let result = log.exp_with(c)?.mul_with(&factor, c)?;
    finish(c, result, flip != q)
}

/// Turn an untrusted quantile proposal into a proved interval. Widen it
/// on a coarser grid and check both inequalities independently using the
/// forward enclosure. At an open support endpoint use the known limit.
pub(super) fn verify(
    c: &mut Context,
    x: &Decimal,
    target: &Decimal,
    upper: bool,
    unit: bool,
    mut evaluate: impl FnMut(&mut Context, &Decimal) -> Pass,
) -> Pass {
    if x.neg || !x.is_finite() {
        return Err(ConversionError::Range);
    }
    let mut grid =
        Context::new(c.p.saturating_sub((c.p / 4).max(12))).map_err(|_| ConversionError::Range)?;
    // A proposal just above the bounded support may still give a valid
    // bracket when pinned to the endpoint and verified on the open side.
    let mid = if unit && *x > Decimal::ONE {
        Decimal::ONE
    } else {
        grid.round(x)
    };
    let left = if mid.is_zero() {
        Decimal::ZERO
    } else {
        grid.next_minus(&mid)
    };
    let right = if unit && mid >= Decimal::ONE {
        Decimal::ONE
    } else {
        grid.next_plus(&mid)
    };
    let bracket = B::new(left, right)?;
    let (left, right) = bracket.as_bounds();
    if !left.is_zero() {
        let y = evaluate(c, left)?;
        let (l, h) = y.as_bounds();
        if if upper { l <= target } else { h >= target } {
            return Err(ConversionError::Inexact);
        }
    }
    if !unit || right < &Decimal::ONE {
        let y = evaluate(c, right)?;
        let (l, h) = y.as_bounds();
        if if upper { h >= target } else { l <= target } {
            return Err(ConversionError::Inexact);
        }
    }
    Ok(bracket)
}

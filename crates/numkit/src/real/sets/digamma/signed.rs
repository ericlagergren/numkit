//! Gamma on the real branches separated by nonpositive integer poles.

use super::{PROJECTION, evaluate::nearest, near};
use crate::{
    Context, ConversionError, Decimal, Rounding,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// Left endpoints of certified ψ-zero brackets in (−n, 1−n), n = 1..64.
const LEFT: &str = include_str!("gamma_roots.txt");
/// Exact width of every stationary point bracket.
const WIDTH: Decimal = Decimal::new(1, 50);

/// Recover the stationary point bracket of the nth negative strip.
fn bracket(n: i32) -> Result<(Decimal, Decimal), RealError> {
    let s = LEFT.lines().nth((n - 1) as usize).ok_or(RealError::Limit)?;
    let a: Decimal = s.parse().map_err(|_| RealError::Limit)?;
    let mut exact = Context::UNLIMITED;
    let b = exact.add(&a, &WIDTH);
    Ok((a, b))
}

/// Preserve the nearest pole displacement before rounding x. For
/// t = x+k with |t| ≤ 1/2, |Γ(x)| = Γ(1+t)/(|t| ∏(j−t)), j = 1..k.
fn magnitude(x: &Decimal, work: &mut Context) -> Result<Bounds, RealError> {
    let point = |n| Bounds::singleton(Decimal::from(n));
    let k = nearest(x);
    let t = Bounds::singleton(x.clone())?.add_with(&point(k)?, work)?;
    if t.contains_zero() {
        return Err(RealError::Limit);
    }
    let y = RealSet::from(point(1)?.add_with(&t, work)?);
    let SetImage::Defined(top) = y.gamma_at(work.precision())? else {
        return Err(RealError::Limit);
    };
    let mut product = if *t.as_bounds().0 < Decimal::ZERO {
        t.clone().try_neg()?
    } else {
        t.clone()
    };
    for j in 1..=k {
        product = product.mul_with(&point(j)?.sub_with(&t, work)?, work)?;
    }
    if product.contains_zero() {
        return Err(RealError::Limit);
    }
    Ok(top.div_with(&product, work)?)
}

/// Lower bound for |Γ| on the indicated strip segment. Its unique
/// minimum lies in [l, r]. Throughout this bracket ψ′ ≤ 128 and
/// |ψ| ≤ 128·WIDTH, so |Γ(min)| ≥ |Γ(l)|(1 − 128·WIDTH²).
fn minimum(
    a: &Decimal,
    b: &Decimal,
    l: &Decimal,
    r: &Decimal,
    work: &mut Context,
) -> Result<Decimal, RealError> {
    if b < l || a > r {
        return Ok(magnitude(if b < l { b } else { a }, work)?.into_bounds().0);
    }
    let mut down = work.with_rounding(Rounding::Floor);
    let y = magnitude(l, work)?.into_bounds().0;
    let factor = down.sub(&Decimal::ONE, &Decimal::new(128, 100));
    Ok(down.mul(&y, &factor))
}

/// A closed segment inside the open strip. Convexity of ln |Γ|
/// puts the maximum magnitude at one of the two endpoints.
fn regular(
    n: i32,
    a: &Decimal,
    b: &Decimal,
    work: &mut Context,
    mut out: Context,
) -> Result<SetImage, RealError> {
    let mut y = magnitude(a, work)?;
    if a != b {
        y = y.hull(magnitude(b, work)?);
        let (l, r) = bracket(n)?;
        if *b >= l && *a <= r {
            y = y.hull(Bounds::singleton(minimum(a, b, &l, &r, work)?)?);
        }
    }
    if n % 2 != 0 {
        y = y.try_neg()?;
    }
    Ok(SetImage::Defined(y.round_with(&mut out)?))
}

/// Each strip touching a pole supplies one ray, with sign (−1)^n.
/// Once the first three nonempty strips have been processed, any
/// later negative strip is dominated by a complete strip two steps
/// to its left, since |Γ(x−2)| < |Γ(x)| for x < 0.
fn image(input: &RealSet, lo: &Decimal, hi: &Decimal, p: usize) -> Result<SetImage, RealError> {
    if *lo < Decimal::from(-64) {
        return Err(RealError::Limit);
    }
    if *lo >= Decimal::ZERO {
        return input.gamma_at(p);
    }
    let mut down = Context::new(p)
        .map_err(|_| RealError::Limit)?
        .with_rounding(Rounding::Floor);
    let mut work = Context::new(p + 16).map_err(|_| RealError::Limit)?;
    let mut positive = if *hi > Decimal::ZERO {
        let SetImage::Partial(PartialRange::AtLeast(low)) = input.gamma_at(p)? else {
            return Err(RealError::Unresolved);
        };
        Some(low)
    } else {
        None
    };
    let mut negative = None;
    let mut count = 0;
    for n in (1..=64).rev() {
        let left = Decimal::from(-n);
        let right = Decimal::from(1 - n);
        if *lo >= right || *hi <= left {
            continue;
        }
        if *lo > left && *hi < right {
            return regular(n, lo, hi, &mut work, down);
        }
        let a = if *lo > left { lo } else { &left };
        let b = if *hi < right { hi } else { &right };
        let (l, r) = bracket(n)?;
        let y = down.round(&minimum(a, b, &l, &r, &mut work)?);
        let best = if n % 2 == 0 {
            &mut positive
        } else {
            &mut negative
        };
        if best.as_ref().is_none_or(|v| *v > y) {
            *best = Some(y);
        }
        count += 1;
        if count == 3 {
            break;
        }
    }
    let rays = match (negative, positive) {
        (None, None) => return Ok(SetImage::Undefined),
        (Some(x), None) => PartialRange::AtMost(-x),
        (None, Some(y)) => PartialRange::AtLeast(y),
        (Some(x), Some(y)) => PartialRange::Split {
            left_upper: -x,
            right_lower: y,
        },
    };
    Ok(SetImage::Partial(rays))
}

/// Project measured inputs outward without introducing spurious poles.
fn range(input: &RealSet, p: usize) -> Result<SetImage, RealError> {
    if !(1..=80).contains(&p) {
        return Err(RealError::Limit);
    }
    let b = match input {
        RealSet::Empty => return Ok(SetImage::Empty),
        RealSet::Interval(i) => {
            let (lo, hi) = i.as_bounds();
            return image(input, lo, hi, p);
        }
        RealSet::Ball(b) if b.is_singleton() => return image(input, b.center(), b.center(), p),
        RealSet::Ball(b) if b.center() >= b.radius() => return input.gamma_at(p),
        RealSet::Ball(b) => b,
    };
    let mut digits = p + 32;
    loop {
        let work = Context::new(digits).map_err(|_| RealError::Limit)?;
        let mut down = work.with_rounding(Rounding::Floor);
        let mut up = work.with_rounding(Rounding::Ceiling);
        let lo = down.sub(b.center(), b.radius());
        let hi = up.add(b.center(), b.radius());
        if !lo.is_finite() || lo < Decimal::from(-64) || hi.is_nan() {
            return Err(RealError::Limit);
        }
        let spurious = |x: &Decimal| *x <= Decimal::ZERO && x.is_integer() && !b.contains(x);
        let retry = spurious(&lo) || spurious(&hi);
        if digits == PROJECTION {
            if retry {
                return Err(RealError::Unresolved);
            }
        } else if retry || near(&lo, down, p) || near(&hi, up, p) {
            digits = (2 * digits).min(PROJECTION);
            continue;
        }
        return image(input, &lo, &hi, p);
    }
}

impl RealSet {
    /// Enclose the signed real gamma function on x ≥ −64, excluding
    /// nonpositive integer poles. A measurement meeting a pole and
    /// valid inputs yields one or two rays. For a restriction to
    /// positive inputs use [`Self::gamma_at`].
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(-Decimal::ONE, Decimal::ZERO)?);
    /// let ray = PartialRange::AtMost(Decimal::new(-35446, 4));
    /// assert_eq!(x.gamma_real_at(5)?, SetImage::Partial(ray));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires 1 through 80 significant digits. Unsupported precision,
    /// x below −64, failed certification and unrepresentable magnitudes
    /// give [`RealError::Limit`]. A projected pole absent from the
    /// measurement after 8192 digits gives [`RealError::Unresolved`].
    /// Other arithmetic errors propagate. Bounds need not be adjacent.
    pub fn gamma_real_at(&self, precision: usize) -> Result<SetImage, RealError> {
        match range(self, precision) {
            Err(RealError::Arithmetic(ConversionError::Range)) => Err(RealError::Limit),
            other => other,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::{Context, Decimal, LEFT, RealError, WIDTH, bracket};
    use crate::real::sets::digamma::evaluate::endpoint;

    #[test]
    fn negative_stationary_brackets() -> Result<(), RealError> {
        assert_eq!(LEFT.lines().count(), 64);
        let mut exact = Context::UNLIMITED;
        let out = Context::new(15).map_err(|_| RealError::Limit)?;
        for n in 1..=64 {
            let (a, b) = bracket(n)?;
            assert_eq!(exact.sub(&b, &a), WIDTH);
            assert!(Decimal::new(i128::from(1 - 10 * n), 1) <= a);
            assert!(b <= Decimal::new(i128::from(9 - 10 * n), 1));
            assert!(*endpoint(&a, out)?.as_bounds().1 < Decimal::ZERO);
            assert!(*endpoint(&b, out)?.as_bounds().0 > Decimal::ZERO);
        }
        Ok(())
    }
}

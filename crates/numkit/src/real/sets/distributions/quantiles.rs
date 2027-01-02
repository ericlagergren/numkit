//! Classify original measured probabilities for laws with support
//! starting at zero and unbounded above.

use crate::{
    Context, Decimal, DecimalSum, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// Positions in increasing CDF order, even for an inverse survival input.
#[derive(PartialEq)]
enum Position {
    /// Below the CDF domain.
    Below,
    /// At the closed lower endpoint.
    Zero,
    /// Strictly between zero and one.
    Interior {
        /// Enclosure of the smaller tail probability.
        small: Bounds,
        /// Whether the smaller tail is the survival probability.
        survival: bool,
    },
    /// At the open upper endpoint.
    One,
    /// Above the CDF domain.
    Above,
}

/// Enclose 1 − (c + r) from the original components, including signed
/// ball offsets. A rounded probability may already have lost the gap.
fn complement(c: &Decimal, r: &Decimal, cx: &mut Context) -> Result<Bounds, RealError> {
    if *c == Decimal::ONE {
        return Ok(Bounds::singleton(-r)?.round_with(cx)?);
    }
    if r.is_zero() || c.is_zero() {
        let value = if r.is_zero() { c } else { r };
        let point = Bounds::singleton(value.clone())?;
        return Ok(Bounds::singleton(Decimal::ONE)?.sub_with(&point, cx)?);
    }
    let mut sum = DecimalSum::new();
    sum.push(&Decimal::ONE)?;
    sum.push(&-c)?;
    sum.push(&-r)?;
    let lo = sum.finish_round(&mut cx.with_rounding(Rounding::Floor));
    let hi = sum.finish_round(&mut cx.with_rounding(Rounding::Ceiling));
    Ok(Bounds::new(lo, hi)?)
}

/// With 0 and 1 representable, floor(p) < 0 detects strict negativity
/// and ceil(p) > 1 detects strict excess. Both bounds must coincide at
/// an exact boundary. A single rounded contact never proves equality.
fn classify_position(
    c: &Decimal,
    r: &Decimal,
    upper: bool,
    cx: &mut Context,
) -> Result<Position, RealError> {
    let mut down = cx.with_rounding(Rounding::Floor);
    let mut up = cx.with_rounding(Rounding::Ceiling);
    let lo = down.add(c, r);
    let hi = up.add(c, r);
    let failed = Status::INVALID_OPERATION | Status::INSUFFICIENT_STORAGE;
    if (down.status() | up.status()).intersects(failed) {
        return Err(RealError::Limit);
    }
    let position = if lo < Decimal::ZERO {
        Position::Below
    } else if hi.is_zero() {
        Position::Zero
    } else if hi > Decimal::ONE {
        Position::Above
    } else if lo == Decimal::ONE {
        Position::One
    } else {
        let reflect = lo >= Decimal::new(5, 1);
        let small = if reflect {
            complement(c, r, cx)?
        } else {
            Bounds::new(lo, hi)?
        };
        if small.contains_zero() {
            return Err(RealError::Unresolved);
        }
        Position::Interior {
            small,
            survival: upper ^ reflect,
        }
    };
    if !upper {
        return Ok(position);
    }
    Ok(match position {
        Position::Below => Position::Above,
        Position::Zero => Position::One,
        Position::One => Position::Zero,
        Position::Above => Position::Below,
        interior => interior,
    })
}

/// Enclose quantiles with finite x = 0 at CDF zero and an open limit
/// at CDF one. Evaluate finite positive endpoints from their smaller
/// tail, rounding the result once to the requested precision.
pub(super) fn enclose(
    input: &RealSet,
    upper: bool,
    precision: usize,
    work: usize,
    mut quantile: impl FnMut(&Bounds, bool, &mut Context) -> Result<Bounds, RealError>,
) -> Result<SetImage, RealError> {
    let mut cx = Context::new(work).map_err(|_| RealError::Limit)?;
    let (lo, hi) = match input {
        RealSet::Empty => return Ok(SetImage::Empty),
        RealSet::Interval(x) => {
            let (a, b) = x.as_bounds();
            let left = classify_position(a, &Decimal::ZERO, upper, &mut cx)?;
            let right = classify_position(b, &Decimal::ZERO, upper, &mut cx)?;
            (left, right)
        }
        RealSet::Ball(b) => {
            let left = classify_position(b.center(), &-b.radius(), upper, &mut cx)?;
            let right = classify_position(b.center(), b.radius(), upper, &mut cx)?;
            (left, right)
        }
    };
    let (left, right) = if upper { (hi, lo) } else { (lo, hi) };
    if matches!(left, Position::One | Position::Above) || right == Position::Below {
        return Ok(SetImage::Undefined);
    }
    let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
    let mut finite = |p: &Position| -> Result<Bounds, RealError> {
        match p {
            Position::Below | Position::Zero => Ok(Bounds::singleton(Decimal::ZERO)?),
            Position::Interior { small, survival } => {
                let x = quantile(small, *survival, &mut cx)?;
                Ok(x.round_with(&mut out)?)
            }
            _ => Err(RealError::Unresolved),
        }
    };
    let first = finite(&left)?;
    if matches!(right, Position::One | Position::Above) {
        let ray = PartialRange::AtLeast(first.into_bounds().0);
        return Ok(SetImage::Partial(ray));
    }
    let range = if left == right {
        first
    } else {
        let last = finite(&right)?;
        Bounds::new(first.into_bounds().0, last.into_bounds().1)?
    };
    Ok(if left == Position::Below {
        SetImage::Partial(PartialRange::Bounded(range))
    } else {
        SetImage::Defined(range)
    })
}

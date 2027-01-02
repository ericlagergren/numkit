#![no_std]
#![doc = include_str!("../README.md")]

extern crate alloc;

use core::cmp::Ordering;

pub use numkit::ConversionError;
use numkit::{QuadDouble, Rational};

mod arithmetic;
use arithmetic::{Bounds, Scalar};

mod hull;
pub use hull::{HullPolicy, convex_hull};

mod delaunay;
pub use delaunay::{Delaunay, DelaunayError, delaunay};

/// Cartesian coordinates `[x, y]`, with y increasing upwards.
pub type Point = [f64; 2];

/// Return the exact orientation of a, b, c in that order.
///
/// Counterclockwise gives [`Ordering::Greater`], clockwise gives
/// [`Ordering::Less`] and collinearity gives [`Ordering::Equal`].
///
/// # Errors
///
/// Returns [`ConversionError::NonFinite`] if any coordinate is infinite or NaN.
pub fn orient2d(a: Point, b: Point, c: Point) -> Result<Ordering, ConversionError> {
    evaluate(a, b, c, None).map(|(sign, _)| sign)
}

/// Sign of the determinant with rows (x, y, x² + y², 1) for a, b, c, d.
///
/// For counterclockwise a, b, c, [`Ordering::Greater`] means d lies inside
/// the circumcircle, [`Ordering::Less`] means outside and
/// [`Ordering::Equal`] means on it. Clockwise order reverses inside and
/// outside signs. For collinear a, b, c the determinant still has an
/// exact sign but there is no unique circumcircle. Check [`orient2d`]
/// first when a geometric classification is required.
///
/// # Errors
///
/// Returns [`ConversionError::NonFinite`] if any coordinate is infinite or NaN.
pub fn incircle(a: Point, b: Point, c: Point, d: Point) -> Result<Ordering, ConversionError> {
    evaluate(a, b, c, Some(d)).map(|(sign, _)| sign)
}

mod spatial;
pub use spatial::{Point3, insphere, orient3d};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Tier {
    Filter,
    Expansion,
    Rational,
}

fn evaluate(
    a: Point,
    b: Point,
    c: Point,
    d: Option<Point>,
) -> Result<(Ordering, Tier), ConversionError> {
    if [a, b, c]
        .into_iter()
        .chain(d)
        .flatten()
        .any(|x| !x.is_finite())
    {
        return Err(ConversionError::NonFinite);
    }
    classify(
        determinant::<Bounds>(a, b, c, d),
        || determinant::<QuadDouble>(a, b, c, d),
        || determinant::<Rational>(a, b, c, d),
    )
}

// Only invoke a more expensive tier if the previous one cannot decide.
fn classify(
    filter: Result<Bounds, ConversionError>,
    expansion: impl FnOnce() -> Result<QuadDouble, ConversionError>,
    rational: impl FnOnce() -> Result<Rational, ConversionError>,
) -> Result<(Ordering, Tier), ConversionError> {
    if let Ok(bounds) = filter
        && let Some(sign) = bounds.strict_sign()
    {
        return Ok((sign, Tier::Filter));
    }
    // The leading component is nearest to the exact sum. All components
    // are multiples of 2⁻¹⁰⁷⁴, so a zero leader implies an exact zero sum.
    if let Ok(expansion) = expansion()
        && let Some(sign) = expansion.hi().partial_cmp(&0.0)
    {
        return Ok((sign, Tier::Expansion));
    }
    let exact = rational()?;
    Ok((exact.cmp(&Rational::ZERO), Tier::Rational))
}

fn cross<T: Scalar>(u: &[T; 2], v: &[T; 2]) -> Result<T, ConversionError> {
    u[0].mul(&v[1])?.sub(&u[1].mul(&v[0])?)
}

fn lift<T: Scalar>(u: &[T; 2]) -> Result<T, ConversionError> {
    u[0].mul(&u[0])?.add(&u[1].mul(&u[1])?)
}

// Translate the last row to zero inside each arithmetic tier. A rounded
// binary64 difference would irreversibly change the input geometry.
fn determinant<T: Scalar>(
    a: Point,
    b: Point,
    c: Point,
    d: Option<Point>,
) -> Result<T, ConversionError> {
    let origin = d.unwrap_or(c);
    let translate = |p: Point| -> Result<_, ConversionError> {
        Ok([
            T::difference(p[0], origin[0])?,
            T::difference(p[1], origin[1])?,
        ])
    };
    let u = translate(a)?;
    let v = translate(b)?;
    let uv = cross(&u, &v)?;
    if d.is_none() {
        return Ok(uv);
    }
    let w = translate(c)?;
    let first = lift(&u)?.mul(&cross(&v, &w)?)?;
    let second = lift(&v)?.mul(&cross(&w, &u)?)?;
    first.add(&second)?.add(&lift(&w)?.mul(&uv)?)
}

#[cfg(test)]
mod tests {
    use core::cmp::Ordering::{Equal, Greater, Less};

    use super::{ConversionError, QuadDouble, Tier, determinant, evaluate};

    const A: [f64; 2] = [1.0, 0.0];
    const B: [f64; 2] = [0.0, 1.0];
    const C: [f64; 2] = [-1.0, 0.0];
    const ZERO: [f64; 2] = [0.0, 0.0];

    #[test]
    fn strict_signs_use_filter() {
        assert_eq!(evaluate(A, B, C, None), Ok((Greater, Tier::Filter)));
        assert_eq!(evaluate(A, B, C, Some(ZERO)), Ok((Greater, Tier::Filter)));
        assert_eq!(
            evaluate(A, B, C, Some([0.0, -2.0])),
            Ok((Less, Tier::Filter))
        );
    }

    #[test]
    fn cancellation_and_exact_zero_use_expansions() {
        let e = f64::EPSILON;
        let a = [1.0 + e, 1.0];
        let b = [1.0, 1.0 - e];
        // Both binary64 products round to 1. The exact difference is −e².
        assert_eq!(evaluate(a, b, ZERO, None), Ok((Less, Tier::Expansion)));
        assert_eq!(evaluate(A, C, ZERO, None), Ok((Equal, Tier::Expansion)));
        for (y, sign) in [(-1.0, Equal), (-1.0 + e, Greater), (-1.0 - e, Less)] {
            assert_eq!(
                evaluate(A, B, C, Some([0.0, y])),
                Ok((sign, Tier::Expansion))
            );
        }
    }

    #[test]
    fn expansion_capacity_retries_exactly() {
        // The lifted products require more than four separated parts.
        // All terms here are multiples of 2⁻⁸⁴⁰ and far below overflow.
        let d = [f64::from_bits((1023 - 210) << 52), -1.0 + f64::EPSILON];
        assert_eq!(
            determinant::<QuadDouble>(A, B, C, Some(d)),
            Err(ConversionError::Inexact)
        );
        assert_eq!(evaluate(A, B, C, Some(d)), Ok((Greater, Tier::Rational)));
    }

    #[test]
    fn extreme_products_retry_exactly() {
        for size in [f64::from_bits(1), f64::MAX] {
            let a = [size, 0.0];
            let b = [0.0, size];
            let c = [-size, 0.0];
            assert_eq!(evaluate(a, b, ZERO, None), Ok((Greater, Tier::Rational)));
            assert_eq!(evaluate(a, b, c, Some(ZERO)), Ok((Greater, Tier::Rational)));
            assert_eq!(
                evaluate(a, b, c, Some([0.0, -size])),
                Ok((Equal, Tier::Rational))
            );
        }
    }
}

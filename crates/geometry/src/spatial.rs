//! Orientation of four points and sphere tests on five points in 3D.
use core::cmp::Ordering;

use super::{Bounds, ConversionError, QuadDouble, Rational, Scalar, Tier, classify, cross, lift};

/// Cartesian coordinates `[x, y, z]` in a right-handed coordinate system.
pub type Point3 = [f64; 3];

/// Exact sign of the determinant with rows (x, y, z, 1) for a, b, c, d.
///
/// Equivalently, take the scalar triple product of a−d, b−d and c−d.
/// With the normal (b−a) × (c−a), [`Ordering::Greater`] puts d on the
/// negative side of the plane, [`Ordering::Less`] on the positive side.
/// [`Ordering::Equal`] means the points are coplanar.
///
/// # Errors
///
/// Returns [`ConversionError::NonFinite`] if any coordinate is infinite or NaN.
pub fn orient3d(a: Point3, b: Point3, c: Point3, d: Point3) -> Result<Ordering, ConversionError> {
    evaluate(a, b, c, d, None).map(|(sign, _)| sign)
}

/// Exact sign of the determinant with rows (x, y, z, x²+y²+z², 1)
/// for a, b, c, d, e.
///
/// When [`orient3d`] of the first four points gives [`Ordering::Greater`],
/// [`Ordering::Greater`] here means e is inside their circumsphere,
/// [`Ordering::Less`] means outside and [`Ordering::Equal`] means on it.
/// A negative orientation reverses inside and outside. If the first four
/// points are coplanar, the determinant still has a sign but they define
/// no unique sphere.
///
/// # Errors
///
/// Returns [`ConversionError::NonFinite`] if any coordinate is infinite or NaN.
pub fn insphere(
    a: Point3,
    b: Point3,
    c: Point3,
    d: Point3,
    e: Point3,
) -> Result<Ordering, ConversionError> {
    evaluate(a, b, c, d, Some(e)).map(|(sign, _)| sign)
}

fn evaluate(
    a: Point3,
    b: Point3,
    c: Point3,
    d: Point3,
    e: Option<Point3>,
) -> Result<(Ordering, Tier), ConversionError> {
    if [a, b, c, d]
        .into_iter()
        .chain(e)
        .flatten()
        .any(|x| !x.is_finite())
    {
        return Err(ConversionError::NonFinite);
    }
    classify(
        determinant::<Bounds>(a, b, c, d, e),
        || determinant::<QuadDouble>(a, b, c, d, e),
        || determinant::<Rational>(a, b, c, d, e),
    )
}

struct Vector<T> {
    xy: [T; 2],
    z: T,
}

impl<T: Scalar> Vector<T> {
    // Restart from the original inputs in every tier. Subtracting the
    // origin in binary64 first can make distinct points coincide.
    fn difference(p: Point3, origin: Point3) -> Result<Self, ConversionError> {
        Ok(Self {
            xy: [
                T::difference(p[0], origin[0])?,
                T::difference(p[1], origin[1])?,
            ],
            z: T::difference(p[2], origin[2])?,
        })
    }

    fn norm_sqr(&self) -> Result<T, ConversionError> {
        lift(&self.xy)?.add(&self.z.mul(&self.z)?)
    }
}

fn triple<T: Scalar>(a: &Vector<T>, b: &Vector<T>, c: &Vector<T>) -> Result<T, ConversionError> {
    let first = a.z.mul(&cross(&b.xy, &c.xy)?)?;
    let second = b.z.mul(&cross(&c.xy, &a.xy)?)?;
    first.add(&second)?.add(&c.z.mul(&cross(&a.xy, &b.xy)?)?)
}

fn determinant<T: Scalar>(
    a: Point3,
    b: Point3,
    c: Point3,
    d: Point3,
    e: Option<Point3>,
) -> Result<T, ConversionError> {
    let origin = e.unwrap_or(d);
    let translate = |p| Vector::<T>::difference(p, origin);
    let a = translate(a)?;
    let b = translate(b)?;
    let c = translate(c)?;
    let abc = triple(&a, &b, &c)?;
    if e.is_none() {
        return Ok(abc);
    }
    // Translation adds only a linear combination of the other columns
    // to the lifted column. Expand that column after removing the origin.
    let d = translate(d)?;
    let last = d.norm_sqr()?.mul(&abc)?;
    let third = c.norm_sqr()?.mul(&triple(&a, &b, &d)?)?;
    let second = b.norm_sqr()?.mul(&triple(&a, &c, &d)?)?;
    let first = a.norm_sqr()?.mul(&triple(&b, &c, &d)?)?;
    last.sub(&third)?.add(&second.sub(&first)?)
}

#[cfg(test)]
mod tests {
    use core::cmp::Ordering::{Equal, Greater, Less};

    use super::{Point3, Tier, evaluate};

    const A: Point3 = [1.0, 0.0, 0.0];
    const B: Point3 = [0.0, 1.0, 0.0];
    const C: Point3 = [0.0, 0.0, 1.0];
    const ZERO: Point3 = [0.0; 3];

    #[test]
    fn strict_interior_and_exterior_use_filter() {
        assert_eq!(evaluate(A, B, C, ZERO, None), Ok((Greater, Tier::Filter)));
        for (x, sign) in [(0.5, Greater), (2.0, Less)] {
            assert_eq!(
                evaluate(A, B, C, ZERO, Some([x; 3])),
                Ok((sign, Tier::Filter))
            );
        }
    }

    #[test]
    fn exact_expansions_recover_cancellation_and_cospherical_points() {
        let e = f64::EPSILON;
        let a = [1.0 + e, 1.0, 0.0];
        let b = [1.0, 1.0 - e, 0.0];
        assert_eq!(evaluate(a, b, C, ZERO, None), Ok((Less, Tier::Expansion)));
        for (x, sign) in [(1.0 - e, Greater), (1.0, Equal), (1.0 + e, Less)] {
            assert_eq!(
                evaluate(A, B, C, ZERO, Some([x, 1.0, 1.0])),
                Ok((sign, Tier::Expansion))
            );
        }
    }

    #[test]
    fn extreme_scales_need_exact_rationals() {
        for s in [f64::from_bits(1), f64::MAX] {
            let a = [s, 0.0, 0.0];
            let b = [0.0, s, 0.0];
            let c = [0.0, 0.0, s];
            assert_eq!(evaluate(a, b, c, ZERO, None), Ok((Greater, Tier::Rational)));
            assert_eq!(
                evaluate(a, b, c, ZERO, Some([s; 3])),
                Ok((Equal, Tier::Rational))
            );
        }
    }
}

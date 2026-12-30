//! Complex determinants against Gaussian integers and exhaustive endpoint choices.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::{Complex, Decimal as D, Interval};
use numkit_arrays::{DeterminantError, VerifiedComplexDeterminant};

type I = Interval<D>;
type Z = Complex<I>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn real(x: i128) -> I {
    I::singleton(D::from(x)).unwrap()
}

fn point(x: i128, y: i128) -> Z {
    Z::new(real(x), real(y))
}

fn span(a: i128, b: i128) -> I {
    I::new(D::from(a), D::from(b)).unwrap()
}

// Exact Gaussian integer arithmetic independent of the decimal operations.
type Gaussian = (i128, i128);

fn mul((a, b): Gaussian, (c, d): Gaussian) -> Gaussian {
    (a * c - b * d, a * d + b * c)
}

fn sub((a, b): Gaussian, (c, d): Gaussian) -> Gaussian {
    (a - c, b - d)
}

// Units are hundredths. The largest guaranteed pivot is in column
// two, with a real part containing zero. Both axes vary independently.
const MID: [Gaussian; 9] = [
    (11, -7),
    (0, 610),
    (34, 16),
    (301, 42),
    (9, 61),
    (-3, 23),
    (11, -12),
    (-27, 8),
    (307, -11),
];

fn family() -> [Z; 9] {
    let axis = |x| I::new(D::new(x - 1, 2), D::new(x + 1, 2)).unwrap();
    MID.map(|(x, y)| Z::new(axis(x), axis(y)))
}

fn corner_hull() -> Z {
    // Compute each component's extrema over 2¹⁸ independent endpoints.
    let mut re = (i128::MAX, i128::MIN);
    let mut im = re;
    for mask in 0..(1u32 << 18) {
        let offset = |b| if mask & (1u32 << b) == 0 { -1 } else { 1 };
        let [a, b, c, d, e, f, g, h, i] = core::array::from_fn(|k| {
            let (x, y) = MID[k];
            (x + offset(k * 2), y + offset(k * 2 + 1))
        });
        let first = mul(a, sub(mul(e, i), mul(f, h)));
        let second = mul(b, sub(mul(d, i), mul(f, g)));
        let third = mul(c, sub(mul(e, g), mul(d, h)));
        let (x, y) = sub(sub(first, second), third);
        re = (re.0.min(x), re.1.max(x));
        im = (im.0.min(y), im.1.max(y));
    }
    let axis = |(lo, hi)| I::new(D::new(lo, 6), D::new(hi, 6)).unwrap();
    Z::new(axis(re), axis(im))
}

fn corners(matrix: &impl VerifiedComplexDeterminant) -> Test {
    let hull = corner_hull();
    for p in [1, 6, 40] {
        let z = matrix.verified_complex_determinant(p)?;
        for axis in [&z.re, &z.im] {
            let (a, b) = axis.as_bounds();
            assert!(a.precision() <= p && b.precision() <= p);
        }
        assert!(z.re.encloses(hull.re.clone()));
        assert!(z.im.encloses(hull.im.clone()));
        assert!(!z.im.contains_zero());
    }
    Ok(())
}

// The Leibniz formula via the sign of each column permutation.
fn permutations(a: &[[Gaussian; 5]; 5], row: usize, used: u32) -> Gaussian {
    if row == a.len() {
        return (1, 0);
    }
    let mut sum = (0, 0);
    for j in 0..a.len() {
        if used & (1 << j) == 0 {
            let term = mul(a[row][j], permutations(a, row + 1, used | (1 << j)));
            let sign = if (used >> (j + 1)).count_ones().is_multiple_of(2) {
                1
            } else {
                -1
            };
            sum.0 += sign * term.0;
            sum.1 += sign * term.1;
        }
    }
    sum
}

fn repeated_pivots(build: impl Fn([[Z; 5]; 5]) -> Box<dyn VerifiedComplexDeterminant>) -> Test {
    for seed in 0..8 {
        let a = core::array::from_fn(|i| {
            core::array::from_fn(|j| {
                let (i, j) = (i as i128, j as i128);
                (
                    (13 * i + 29 * j + seed) % 17 - 8,
                    (7 * i + 2 * j + 3 * i * j + seed) % 11 - 5,
                )
            })
        });
        let (x, y) = permutations(&a, 0, 0);
        let matrix = build(a.map(|row| row.map(|(r, i)| point(r, i))));
        let z = matrix.verified_complex_determinant(18)?;
        assert!(z.re.contains(D::from(x)));
        assert!(z.im.contains(D::from(y)));
        if (x, y) != (0, 0) {
            assert!(!z.re.contains_zero() || !z.im.contains_zero());
        }
    }
    Ok(())
}

fn limits(build: impl Fn(usize, usize, Z) -> Box<dyn VerifiedComplexDeterminant>) -> Test {
    let outside = I::singleton(D::new(1, -4097))?;
    assert_eq!(
        build(2, 3, Z::new(real(0), outside.clone())).verified_complex_determinant(0),
        Err(DeterminantError::NonSquare {
            rows: 2,
            columns: 3
        })
    );
    for (rows, p, z) in [(0, 0, point(0, 0)), (0, usize::MAX, point(0, 0))] {
        assert_eq!(
            build(rows, rows, z).verified_complex_determinant(p),
            Err(DeterminantError::Limit)
        );
    }
    assert_eq!(
        build(1, 1, Z::new(real(0), outside.clone())).verified_complex_determinant(16)?,
        Z::new(real(0), outside)
    );
    assert_eq!(
        build(33, 33, point(0, 0)).verified_complex_determinant(16)?,
        point(0, 0)
    );
    assert_eq!(
        build(0, 0, point(0, 0)).verified_complex_determinant(4097)?,
        point(1, 0)
    );
    assert_eq!(
        build(1, 1, Z::new(I::singleton(D::new(1, 4097))?, real(0)))
            .verified_complex_determinant(16)?,
        Z::new(I::singleton(D::new(1, 4097))?, real(0))
    );
    let long: D = "9".repeat(4097).parse()?;
    let det_long = build(1, 1, Z::new(real(0), I::singleton(long.clone())?))
        .verified_complex_determinant(4097)?;
    assert_eq!(det_long, Z::new(real(0), I::singleton(long)?));
    assert_eq!(
        build(0, 0, point(0, 0)).verified_complex_determinant(4096)?,
        point(1, 0)
    );
    let extreme = Z::new(I::singleton(D::new(0, i32::MAX))?, span(-123, 456));
    assert_eq!(
        build(1, 1, extreme).verified_complex_determinant(2)?,
        Z::new(real(0), span(-130, 460))
    );
    Ok(())
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, arr2, s};

    use super::{
        Test, VerifiedComplexDeterminant, Z, corners, family, limits, point, real, repeated_pivots,
        span,
    };

    #[test]
    fn transposed_corners_pivots_and_limits() -> Test {
        let a = Array2::from_shape_vec((3, 3), family().to_vec())?;
        corners(&a.t())?;
        repeated_pivots(|data| Box::new(arr2(&data)))?;
        limits(|r, c, z| Box::new(Array2::from_elem((r, c), z)))
    }

    #[test]
    fn no_divisor_through_the_order_limit() -> Test {
        for n in [3, 8, 9, 32] {
            let mut a = Array2::from_shape_fn((n, n), |(i, j)| {
                if i != j {
                    point(0, 0)
                } else if n == 9 {
                    Z::new(span(-3, 3), span(-4, 4))
                } else {
                    Z::new(real(0), span(0, 1))
                }
            });
            let expected = match n {
                3 => Z::new(real(0), span(-1, 0)),
                8 => Z::new(span(0, 1), real(0)),
                9 => Z::new(span(-1953125, 1953125), span(-1953125, 1953125)),
                _ => Z::new(span(-1, 1), span(-1, 1)),
            };
            assert_eq!(a.verified_complex_determinant(12)?, expected);
            a.row_mut(0).fill(point(0, 0));
            assert_eq!(a.verified_complex_determinant(12)?, point(0, 0));
        }
        Ok(())
    }

    #[test]
    fn imaginary_pivot_and_reversed_rows() -> Test {
        let z = point(0, 0);
        let a = arr2(&[
            [z.clone(), point(0, -9), z.clone()],
            [point(2, 1), z.clone(), z.clone()],
            [z.clone(), z, point(3, -1)],
        ]);
        // −(−9i)(2+i)(3−i) = −9 + 63i.
        assert_eq!(a.verified_complex_determinant(12)?, point(-9, 63));
        assert_eq!(
            a.slice(s![..;-1,..]).verified_complex_determinant(12)?,
            point(9, -63)
        );
        Ok(())
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix2, Matrix3};

    use super::{
        D, I, Test, VerifiedComplexDeterminant, Z, corners, family, limits, point, real,
        repeated_pivots,
    };

    #[test]
    fn stepped_fixed_size_pivots_and_limits() -> Test {
        let entries = family();
        let a = DMatrix::from_fn(5, 5, |i, j| {
            if i % 2 == 0 && j % 2 == 0 {
                entries[(i / 2) * 3 + j / 2].clone()
            } else {
                point(100, 100)
            }
        });
        corners(&a.view_with_steps((0, 0), (3, 3), (1, 1)))?;
        corners(&Matrix3::from_row_slice(&entries))?;
        repeated_pivots(|a| Box::new(DMatrix::from_fn(5, 5, |i, j| a[i][j].clone())))?;
        limits(|r, c, z| Box::new(DMatrix::from_element(r, c, z)))
    }

    #[test]
    fn cancellation_and_refinement() -> Test {
        let x = D::new(1, -120);
        let a = Matrix2::new(
            Z::new(real(0), I::singleton(&x + D::ONE)?),
            Z::new(real(0), I::singleton(x.clone())?),
            Z::new(I::singleton(x.clone())?, real(0)),
            Z::new(I::singleton(&x - D::ONE)?, real(0)),
        );
        let coarse = a.verified_complex_determinant(4)?;
        assert!(coarse.im.contains_zero() && coarse.im.contains(-D::ONE));
        assert_eq!(a.verified_complex_determinant(250)?, point(0, -1));
        Ok(())
    }
}

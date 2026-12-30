//! Independent integer corner determinants, complete pivoting and division-free tails.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::{Decimal as D, Interval};
use numkit_arrays::{DeterminantError, VerifiedDeterminant};

type I = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn point(x: i128) -> I {
    I::singleton(D::from(x)).unwrap()
}

fn span(lo: i128, hi: i128) -> I {
    I::new(D::from(lo), D::from(hi)).unwrap()
}

// Units are hundredths. The first case needs a pivot exchange and
// the second has no safe divisor. The third includes a weak pivot.
const CASES: [[(i128, i128); 9]; 3] = [
    [
        (-1, 1),
        (201, 207),
        (-400, -395),
        (101, 102),
        (501, 508),
        (-101, -99),
        (299, 300),
        (98, 102),
        (400, 401),
    ],
    [
        (-11, 1),
        (0, 12),
        (-4, 0),
        (-4, 5),
        (0, 11),
        (-14, 20),
        (-9, 0),
        (-5, 3),
        (0, 2),
    ],
    [
        (1, 500),
        (-3, 1),
        (-1001, -995),
        (-501, -497),
        (-111, -109),
        (0, 1),
        (5, 6),
        (258, 260),
        (400, 403),
    ],
];

fn entries(case: &[(i128, i128); 9]) -> [I; 9] {
    case.map(|(a, b)| I::new(D::new(a, 2), D::new(b, 2)).unwrap())
}

fn corners(matrix: &impl VerifiedDeterminant, case: &[(i128, i128); 9]) -> Test {
    for p in [1, 5, 36] {
        let bounds = matrix.verified_determinant(p)?;
        let (lo, hi) = bounds.as_bounds();
        assert!(lo.precision() <= p && hi.precision() <= p);
        if *case != CASES[1] {
            assert!(!bounds.contains_zero(), "{bounds}");
        }
        for mask in 0..512 {
            let [a, b, c, d, e, f, g, h, i] = core::array::from_fn(|k| {
                if mask & (1 << k) == 0 {
                    case[k].0
                } else {
                    case[k].1
                }
            });
            let det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g);
            let expected = D::new(det, 6);
            assert!(
                *lo <= expected && expected <= *hi,
                "corner {mask}: {expected} outside {bounds}"
            );
        }
    }
    Ok(())
}

fn limits(make: impl Fn(usize, usize, I) -> Box<dyn VerifiedDeterminant>) -> Test {
    let outside = I::singleton(D::new(1, -4097))?;
    assert_eq!(
        make(1, 2, outside.clone()).verified_determinant(0),
        Err(DeterminantError::NonSquare {
            rows: 1,
            columns: 2
        })
    );
    for (n, p, value) in [(0, 0, point(1)), (0, usize::MAX, point(1))] {
        assert_eq!(
            make(n, n, value).verified_determinant(p),
            Err(DeterminantError::Limit)
        );
    }
    assert_eq!(
        make(1, 1, outside.clone()).verified_determinant(2)?,
        outside
    );
    assert_eq!(make(33, 33, point(1)).verified_determinant(20)?, point(0));
    assert_eq!(make(0, 0, point(0)).verified_determinant(4097)?, point(1));
    assert_eq!(
        make(1, 1, I::singleton(D::new(1, 4097))?).verified_determinant(2)?,
        I::singleton(D::new(1, 4097))?
    );
    let long: D = "9".repeat(4097).parse()?;
    let det_long = make(1, 1, I::singleton(long.clone())?).verified_determinant(4097)?;
    assert_eq!(det_long, I::singleton(long)?);
    assert_eq!(make(0, 0, point(0)).verified_determinant(4096)?, point(1));
    assert_eq!(
        make(1, 1, I::singleton(D::new(0, i32::MAX))?).verified_determinant(1)?,
        point(0)
    );
    assert_eq!(
        make(1, 1, span(-129, 117)).verified_determinant(2)?,
        span(-130, 120)
    );
    Ok(())
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, arr2, s};

    use super::{CASES, I, Test, VerifiedDeterminant, corners, entries, limits, point, span};

    #[test]
    fn transposed_corners_and_limits() -> Test {
        for case in &CASES {
            let data = Array2::from_shape_vec((3, 3), entries(case).to_vec())?;
            corners(&data.t(), case)?;
        }
        limits(|r, c, x| Box::new(Array2::from_elem((r, c), x)))
    }

    #[test]
    fn exchange_parity_singularity_and_reversed_rows() -> Test {
        for (data, det) in [
            ([[0, 7, 0], [1, 0, 0], [0, 0, 3]], -21),
            ([[0, 1, 0], [-7, 0, 0], [0, 0, 3]], 21),
            ([[0, 0, 2], [3, 0, 1], [0, 4, 1]], 24),
            ([[1, 2, 3], [2, 4, 6], [1, 2, 4]], 0),
        ] {
            let data = arr2(&data).mapv(point);
            assert_eq!(data.verified_determinant(15)?, point(det));
            assert_eq!(
                data.slice(s![..;-1,..]).verified_determinant(15)?,
                point(-det)
            );
        }
        Ok(())
    }

    #[test]
    fn repeated_pivoting_against_exact_corners() -> Test {
        use numkit::Rational;
        use numkit_arrays::ExactDeterminant;

        let base = [
            [2, 3, 4, 5, -8],
            [-3, 45, -7, 2, -4],
            [5, -2, 6, 3, 100],
            [-1, 0, 57, 2, -1],
            [-4, 5, 4, 67, -4],
        ];
        let uncertain = [
            (0, 0),
            (0, 4),
            (1, 1),
            (2, 4),
            (3, 2),
            (4, 3),
            (3, 0),
            (4, 2),
        ];
        let mut data = arr2(&base).mapv(point);
        for &(i, j) in &uncertain {
            data[(i, j)] = span(base[i][j], base[i][j] + 1);
        }
        let bounds = data.verified_determinant(8)?;
        let (lo, hi) = bounds.into_bounds();
        let (lo, hi) = (lo.to_rational()?, hi.to_rational()?);
        for mask in 0..256 {
            let mut matrix = arr2(&base);
            for (bit, &index) in uncertain.iter().enumerate() {
                matrix[index] += (mask >> bit) & 1;
            }
            let witness = matrix.mapv(Rational::from_integer).exact_determinant()?;
            assert!(lo <= witness && witness <= hi);
        }
        Ok(())
    }

    #[test]
    fn fallback_after_pivoting_and_at_order_limit() -> Test {
        // Eliminate a single certain off-diagonal pivot. A triangular
        // trailing block through order 8 keeps its one-sided sign.
        for n in [3, 4, 9, 10, 32] {
            let a = Array2::<I>::from_shape_fn((n, n), |(i, j)| match (i, j) {
                (0, 1) => point(3),
                (1, 0) => span(0, 2),
                _ if i == j && i >= 2 => span(0, 1),
                _ => point(0),
            });
            let expected = if n <= 9 { span(-6, 0) } else { span(-6, 6) };
            assert_eq!(a.verified_determinant(4)?, expected);
        }
        Ok(())
    }

    #[test]
    fn hadamard_non_square_norm_and_zero_row() -> Test {
        // An 8 × 8 sign Hadamard matrix and one last unit entry are
        // admissible, as is a row swap. Both extrema must be covered.
        let mut a = Array2::from_shape_fn((9, 9), |(i, j)| {
            if (i < 8 && j < 8) || (i == 8 && j == 8) {
                span(-1, 1)
            } else {
                point(0)
            }
        });
        assert_eq!(a.verified_determinant(4)?, span(-4096, 4096));
        a[(8, 0)] = span(0, 1);
        assert_eq!(a.verified_determinant(4)?, span(-5793, 5793));
        a.row_mut(8).fill(point(0));
        assert_eq!(a.verified_determinant(4)?, point(0));
        Ok(())
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix2, Matrix3};

    use super::{CASES, Test, VerifiedDeterminant, corners, entries, limits, point, span};

    #[test]
    fn stepped_and_fixed_size_corners_and_limits() -> Test {
        for case in &CASES {
            let values = entries(case);
            let data = DMatrix::from_fn(5, 5, |i, j| {
                if i % 2 == 0 && j % 2 == 0 {
                    values[(i / 2) * 3 + j / 2].clone()
                } else {
                    point(100)
                }
            });
            corners(&data.view_with_steps((0, 0), (3, 3), (1, 1)), case)?;
            corners(&Matrix3::from_row_slice(&values), case)?;
        }
        limits(|r, c, x| Box::new(DMatrix::from_element(r, c, x)))
    }

    #[test]
    fn cancellation_can_require_more_precision_to_resolve_the_sign() -> Test {
        use numkit::{Decimal, Interval};

        let x = Decimal::new(1, -120);
        let data = Matrix2::new(
            Interval::singleton(&x + Decimal::ONE)?,
            Interval::singleton(x.clone())?,
            Interval::singleton(x.clone())?,
            Interval::singleton(&x - Decimal::ONE)?,
        );
        let coarse = data.verified_determinant(6)?;
        assert!(coarse.contains_zero() && coarse.encloses(point(-1)));
        assert_eq!(data.verified_determinant(250)?, point(-1));
        Ok(())
    }

    #[test]
    fn uncertain_column_and_repeated_columns() -> Test {
        let a = Matrix2::new(span(-1, 1), point(2), span(-2, 3), point(-3));
        assert_eq!(a.verified_determinant(2)?, span(-9, 7));
        // The entries vary independently even if they have identical bounds.
        let b = Matrix2::from_element(span(1, 2));
        assert_eq!(b.verified_determinant(3)?, span(-3, 3));
        Ok(())
    }
}

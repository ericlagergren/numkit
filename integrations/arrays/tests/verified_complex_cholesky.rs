//! Gaussian integer and interval checks of Hermitian Cholesky factors.
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]

use numkit::{Complex, Decimal as D, Interval, MAX_EXPONENT, Rational as Q};
use numkit_arrays::{
    CholeskyError as Error, CholeskyVerification as Outcome, SolveError, VerifiedComplexCholesky,
};

type Axis = Interval<D>;
type Entry = Complex<Axis>;
type Pivot = (Q, Q);
type Test = Result<(), Box<dyn std::error::Error>>;

fn run(m: usize, n: usize, data: &[Entry], precision: usize) -> Result<Outcome<Vec<Entry>>, Error> {
    macro_rules! verify {
        ($matrix:expr) => {{
            $matrix
                .verified_complex_cholesky(precision)
                .map(|outcome| match outcome {
                    Outcome::Certified { lower, pivots } => {
                        let mut entries = Vec::new();
                        for i in 0..m {
                            for j in 0..n {
                                entries.push(lower[(i, j)].clone());
                            }
                        }
                        Outcome::Certified {
                            lower: entries,
                            pivots,
                        }
                    }
                    Outcome::NonPositive { column, pivot } => {
                        Outcome::NonPositive { column, pivot }
                    }
                    Outcome::Unresolved { column, pivot } => Outcome::Unresolved { column, pivot },
                })
        }};
    }
    #[cfg(feature = "ndarray")]
    let nd = verify!(ndarray::ArrayView2::from_shape((m, n), data).unwrap());
    #[cfg(feature = "nalgebra")]
    let na = verify!(nalgebra::DMatrix::from_row_slice(m, n, data));
    #[cfg(all(feature = "ndarray", feature = "nalgebra"))]
    assert_eq!(nd, na);
    #[cfg(feature = "ndarray")]
    {
        nd
    }
    #[cfg(not(feature = "ndarray"))]
    {
        na
    }
}

fn pair(a: i128, b: i128) -> Axis {
    Axis::new(D::from(a), D::from(b)).unwrap()
}
fn point(a: i128, b: i128) -> Entry {
    Entry::new(pair(a, a), pair(b, b))
}

fn certificate(result: Outcome<Vec<Entry>>) -> (Vec<Entry>, Vec<Pivot>) {
    let Outcome::Certified { lower, pivots } = result else {
        panic!("expected certificate, got {result:?}");
    };
    for (lo, hi) in &pivots {
        assert!(lo > &Q::ZERO && lo <= hi);
    }
    (lower, pivots)
}

fn signed_square(x: &D) -> Q {
    let q = x.to_rational().unwrap();
    if q < Q::ZERO { -(&q * &q) } else { &q * &q }
}

fn encloses(x: &Axis, q: &Q) {
    let (lo, hi) = x.as_bounds();
    assert!(
        &signed_square(lo) <= q && q <= &signed_square(hi),
        "{x:?} misses signed square {q}"
    );
}

#[test]
fn exact_gaussian_integer_factor_and_signed_rounding() -> Test {
    // L = [[2,0,0],[1−i,2,0],[−1+2i,3+4i,1]].
    let data = [
        point(4, 0),
        point(2, 2),
        point(-2, -4),
        point(2, -2),
        point(6, 0),
        point(3, -9),
        point(-2, 4),
        point(3, 9),
        point(31, 0),
    ];
    let (lower, pivots) = certificate(run(3, 3, &data, 1)?);
    assert_eq!(
        lower,
        [
            point(2, 0),
            point(0, 0),
            point(0, 0),
            point(1, -1),
            point(2, 0),
            point(0, 0),
            point(-1, 2),
            point(3, 4),
            point(1, 0)
        ]
    );
    let four = Q::new(4, 1)?;
    assert_eq!(
        pivots,
        [
            (four.clone(), four.clone()),
            (four.clone(), four),
            (Q::ONE, Q::ONE)
        ]
    );

    let data = [point(2, 0), point(1, 1), point(1, -1), point(2, 0)];
    let (lower, _) = certificate(run(2, 2, &data, 1)?);
    assert_eq!(lower[2].re, Axis::new(D::new(7, 1), D::new(8, 1))?);
    assert_eq!(lower[2].im, Axis::new(D::new(-8, 1), D::new(-7, 1))?);
    assert_eq!(lower[3], point(1, 0));
    Ok(())
}

#[test]
fn all_corners_against_bordered_minors() -> Test {
    // Lower triangle a, z, b, w, t, c (z, w, t complex).
    let axes: [(i128, i128); 9] = [
        (20, 22),
        (-5, 1),
        (-5, -1),
        (0, 4),
        (-2, 4),
        (18, 20),
        (-4, -2),
        (-3, 1),
        (15, 17),
    ];
    let get = |i: usize| pair(axes[i].0, axes[i].1);
    let real = |i| Entry::new(get(i), pair(0, 0));
    let z = |i: usize| Entry::new(get(i), get(i + 1));
    let conj = |i: usize| Entry::new(get(i), pair(-axes[i + 1].1, -axes[i + 1].0));
    let data = [
        real(0),
        conj(1),
        conj(3),
        z(1),
        real(5),
        conj(6),
        z(3),
        z(6),
        real(8),
    ];
    let mut first = None;
    for precision in [1, 18] {
        let (lower, pivots) = certificate(run(3, 3, &data, precision)?);
        assert_eq!(&pivots, first.get_or_insert_with(|| pivots.clone()));
        for j in [1, 2, 5] {
            assert_eq!(lower[j], point(0, 0));
        }
        for j in [0, 4, 8] {
            assert_eq!(lower[j].im, pair(0, 0));
        }
        for bits in 0..512 {
            let [a, zr, zi, wr, wi, b, tr, ti, c] = core::array::from_fn(|i| {
                if bits & (1 << i) == 0 {
                    axes[i].0
                } else {
                    axes[i].1
                }
            });
            let minor = a * b - zr * zr - zi * zi;
            let u = a * tr - wr * zr - wi * zi;
            let v = a * ti - wi * zr + wr * zi;
            let scale = a * minor;
            let last = (a * c - wr * wr - wi * wi) * minor - u * u - v * v;
            assert!(minor > 0 && last > 0);
            let diagonal = [
                Q::new(a, 1)?,
                Q::new(minor, a.unsigned_abs())?,
                Q::new(last, scale.unsigned_abs())?,
            ];
            for (i, q) in diagonal.iter().enumerate() {
                let (lo, hi) = &pivots[i];
                assert!(lo <= q && q <= hi);
                encloses(&lower[4 * i].re, q);
            }
            for (j, x, y, d) in [(3, zr, zi, a), (6, wr, wi, a), (7, u, v, scale)] {
                encloses(&lower[j].re, &Q::new(x * x.abs(), d.unsigned_abs())?);
                encloses(&lower[j].im, &Q::new(y * y.abs(), d.unsigned_abs())?);
            }
        }
    }
    Ok(())
}

#[test]
fn squared_modulus_and_pivot_classification() -> Test {
    // Both coordinates cross zero. The squared modulus is in [0,5],
    // and the imaginary part of each diagonal stays exactly zero.
    let z = Entry::new(pair(-1, 1), pair(-2, 2));
    let data = [point(2, 0), z.clone(), z, point(3, 0)];
    let (lower, pivots) = certificate(run(2, 2, &data, 6)?);
    assert_eq!(pivots[1], (Q::new(1, 2)?, Q::new(3, 1)?));
    assert_eq!(lower[0].im, pair(0, 0));
    assert_eq!(lower[3].im, pair(0, 0));
    assert!(lower[2].re.contains_zero() && lower[2].im.contains_zero());
    let family = |a: i128, b: i128| {
        [
            point(5, 0),
            Entry::new(pair(3, 3), pair(-b, -a)),
            Entry::new(pair(3, 3), pair(a, b)),
            point(5, 0),
        ]
    };
    for p in [1, 1024] {
        assert_eq!(
            run(2, 2, &family(3, 4), p)?,
            Outcome::Unresolved {
                column: 1,
                pivot: (Q::ZERO, Q::new(7, 5)?)
            }
        );
        assert_eq!(
            run(2, 2, &family(4, 5), p)?,
            Outcome::NonPositive {
                column: 1,
                pivot: (Q::new(-9, 5)?, Q::ZERO)
            }
        );
        assert_eq!(
            run(2, 2, &family(4, 4), p)?,
            Outcome::NonPositive {
                column: 1,
                pivot: (Q::ZERO, Q::ZERO)
            }
        );
    }
    Ok(())
}

#[test]
fn diagonal_conjugacy_and_limits() -> Test {
    let (lower, pivots) = certificate(run(0, 0, &[], 1)?);
    assert!(lower.is_empty() && pivots.is_empty());
    let invalid = Err(Error::NotSymmetric { row: 0, column: 0 });
    for im in [pair(1, 1), pair(-1, 1), pair(-1, 0)] {
        assert_eq!(run(1, 1, &[Entry::new(pair(2, 2), im)], 4), invalid);
    }
    let mut data = [point(6, 0), point(2, -3), point(2, 3), point(6, 0)];
    let off = Err(Error::NotSymmetric { row: 1, column: 0 });
    data[1].im = pair(-4, -2);
    assert_eq!(run(2, 2, &data, 3), off);
    data[2].im = pair(2, 4);
    assert!(matches!(run(2, 2, &data, 3)?, Outcome::Certified { .. }));
    data[2].re = pair(1, 3);
    assert_eq!(run(2, 2, &data, 3), off);
    assert_eq!(
        run(1, 2, &data[..2], 4),
        Err(Error::Shape(SolveError::NonSquare {
            rows: 1,
            columns: 2
        }))
    );
    let mut diag17 = vec![point(0, 0); 289];
    for i in 0..17 {
        diag17[18 * i] = point(4, 0);
    }
    assert!(matches!(
        run(17, 17, &diag17, 4)?,
        Outcome::Certified { .. }
    ));
    let x = |e| D::from_parts(false, 1u8.into(), e).unwrap();
    let over = Entry::new(pair(0, 0), Axis::singleton(x(MAX_EXPONENT))?);
    assert_eq!(run(1, 1, &[over], 4), Err(Error::Limit));
    // The exact second pivot 1−10⁻³⁰⁷¹ exceeds the old reduced bit cap.
    let tiny = x(-1024);
    let high = Entry::new(Axis::singleton(x(1023))?, pair(0, 0));
    let pos = Entry::new(pair(0, 0), Axis::singleton(tiny.clone())?);
    let neg = Entry::new(pair(0, 0), Axis::singleton(-tiny)?);
    assert!(matches!(
        run(2, 2, &[high, neg, pos, point(1, 0)], 4)?,
        Outcome::Certified { .. }
    ));
    Ok(())
}

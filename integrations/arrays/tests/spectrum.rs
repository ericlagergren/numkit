//! Independent checks of the spectrum of Q T Q⁻¹ and its distance to A.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]
use core::ops::Index;

use numkit::{Context, Decimal as D, Interval, Rational as Q};
use numkit_arrays::{DecimalSpectrum, SchurSpectrum};

fn d(n: i128) -> D {
    D::new(n, 0)
}
fn bounds(x: &Interval<D>) -> (Q, Q) {
    let (l, u) = x.as_bounds();
    (l.to_rational().unwrap(), u.to_rational().unwrap())
}

// Solve [Q | I] by exact row elimination independently of the
// orthogonality estimate. Work only on the small test matrices.
fn inverse(n: usize, q: impl Fn(usize, usize) -> Q) -> Vec<Vec<Q>> {
    let mut rows: Vec<Vec<Q>> = (0..n)
        .map(|i| {
            (0..2 * n)
                .map(|j| {
                    if j < n {
                        q(i, j)
                    } else if j == n + i {
                        Q::ONE
                    } else {
                        Q::ZERO
                    }
                })
                .collect()
        })
        .collect();
    for k in 0..n {
        let pivot = (k..n).find(|&i| rows[i][k] != Q::ZERO).unwrap();
        rows.swap(k, pivot);
        let scale = rows[k][k].clone();
        for x in &mut rows[k] {
            *x = &*x / &scale;
        }
        let row = rows[k].clone();
        for (i, r) in rows.iter_mut().enumerate() {
            if i != k {
                let value = r[k].clone();
                for (x, y) in r.iter_mut().zip(&row) {
                    *x -= &value * y;
                }
            }
        }
    }
    rows.into_iter().map(|mut row| row.split_off(n)).collect()
}

fn verify<
    M: Index<(usize, usize), Output = D>,
    A: DecimalSpectrum<Output = M> + Index<(usize, usize), Output = D>,
>(
    n: usize,
    a: &A,
    tolerance: &D,
    steps: usize,
    cx: &mut Context,
) -> SchurSpectrum<M> {
    let report = a.decimal_spectrum(tolerance, steps, cx).unwrap();
    let s = &report.schur;
    let q = |i, j| s.q[(i, j)].to_rational().unwrap();
    let t = |i, j| s.t[(i, j)].to_rational().unwrap();
    let inv = inverse(n, q);
    let mut error = Q::ZERO;
    for i in 0..n {
        let qt: Vec<Q> = (0..n)
            .map(|j| (0..n).map(|k| q(i, k) * t(k, j)).sum())
            .collect();
        for j in 0..n {
            let nearby: Q = (0..n).map(|k| &qt[k] * &inv[k][j]).sum();
            let delta = a[(i, j)].to_rational().unwrap() - nearby;
            error += &delta * &delta;
        }
    }
    assert!(error <= report.backward_error_squared_upper);
    let order = Q::from_integer(n as i128);
    let norm = &order * s.max_residual.to_rational().unwrap();
    let margin = Q::ONE - order * s.max_orthogonality_error.to_rational().unwrap();
    assert_eq!(&report.backward_error_squared_upper * margin, &norm * &norm);

    // For a conjugate pair, the two component conditions reconstruct
    // the trace and enclose the determinant of the associated block.
    let roots = &report.eigenvalues;
    assert_eq!(roots.len(), n);
    let mut i = 0;
    while i < n {
        let z = &roots[i];
        let (x, x_hi) = bounds(&z.re);
        assert_eq!(x, x_hi);
        let j = i + 1;
        if j == n || t(j, i) == Q::ZERO {
            assert_eq!(x, t(i, i));
            assert_eq!(bounds(&z.im), (Q::ZERO, Q::ZERO));
            i += 1;
        } else {
            assert_eq!(z.re, roots[j].re);
            assert_eq!(&x + &x, t(i, i) + t(j, j));
            let (lo, hi) = bounds(&z.im);
            assert!(lo > Q::ZERO);
            assert_eq!(bounds(&roots[j].im), (-&hi, -&lo));
            let determinant = t(i, i) * t(j, j) - t(i, j) * t(j, i);
            assert!(&x * &x + &lo * &lo <= determinant);
            assert!(&x * &x + &hi * &hi >= determinant);
            i += 2;
        }
    }
    report
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, arr2};
    use numkit::{Rounding, Status};
    use numkit_arrays::{HessenbergError, SchurError};

    use super::{Context, D, DecimalSpectrum, Q, d, verify};

    #[test]
    fn narrow_context_still_encloses_both_imaginary_signs() {
        // The factors fit at etiny = −1. The center 0.35 and imaginary
        // magnitude sqrt(0.0075) need a wider exponent range.
        let a = arr2(&[[5, 1], [-3, 2]]).mapv(|v| D::new(v, 1));
        let mut cx = Context::new(2)
            .unwrap()
            .with_exponents(0, 0)
            .unwrap()
            .with_rounding(Rounding::Floor)
            .with_traps(Status::INEXACT);
        cx.raise(Status::OVERFLOW);
        let r = verify(2, &a, &D::ZERO, 0, &mut cx);
        assert_eq!(r.backward_error_squared_upper, Q::ZERO);
        let pair = &r.eigenvalues;
        assert_eq!(pair[0].re.as_bounds(), (&D::new(35, 2), &D::new(35, 2)));
        assert_eq!(pair[0].im.as_bounds(), (&D::new(86, 3), &D::new(87, 3)));
        assert_eq!(pair[1].im.as_bounds(), (&D::new(-87, 3), &D::new(-86, 3)));
        assert!(cx.status().contains(Status::INEXACT | Status::OVERFLOW));
        assert!(!cx.status().contains(Status::UNDERFLOW));
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert_eq!(cx.exponents(), (0, 0));
        assert_eq!(cx.rounding, Rounding::Floor);
    }

    #[test]
    fn directed_irrational_pair_at_both_scale_extremes() {
        for scale in [-512, 512] {
            let a = arr2(&[[D::ONE, D::new(1, scale)], [D::new(-2, scale), D::ONE]]);
            let r = verify(2, &a, &D::ZERO, 0, &mut Context::new(3).unwrap());
            assert_eq!(
                r.eigenvalues[0].im.as_bounds(),
                (&D::new(141, scale + 2), &D::new(142, scale + 2))
            );
            assert_eq!(
                r.eigenvalues[1].im.as_bounds(),
                (&D::new(-142, scale + 2), &D::new(-141, scale + 2))
            );
        }
    }

    #[test]
    fn repeated_real_and_identical_nonreal_blocks() {
        let mut a = Array2::from_elem((6, 6), D::ZERO);
        for i in [0, 2] {
            a[(i, i)] = d(7);
            a[(i + 1, i + 1)] = d(7);
            a[(i, i + 1)] = D::new(1, -512);
            a[(i + 1, i)] = D::new(-1, 512);
        }
        a[(4, 4)] = d(-8);
        a[(4, 5)] = d(1);
        a[(5, 5)] = d(-8);
        let r = verify(6, &a, &D::ZERO, 0, &mut Context::new(1).unwrap());
        assert_eq!(r.schur.complex_pairs, 2);
        assert_eq!(r.backward_error_squared_upper, Q::ZERO);
        assert_eq!(r.eigenvalues[0], r.eigenvalues[2]);
        assert_eq!(r.eigenvalues[0].im.as_bounds(), (&D::ONE, &D::ONE));
        assert_eq!(r.eigenvalues[4], r.eigenvalues[5]);
    }

    #[test]
    fn nonzero_backward_error_and_empty_shape() {
        let a = arr2(&[[0, 0, 6], [1, 0, -11], [0, 1, 6]]).mapv(d);
        let r = verify(3, &a, &D::new(1, 10), 128, &mut Context::new(12).unwrap());
        assert!(r.backward_error_squared_upper > Q::ZERO);
        let z = Array2::from_elem((0, 0), D::ZERO);
        let r = verify(0, &z, &D::ZERO, 0, &mut Context::new(18).unwrap());
        assert_eq!(r.backward_error_squared_upper, Q::ZERO);
        assert!(r.eigenvalues.is_empty());
    }

    #[test]
    fn inherited_solver_and_basis_limits() {
        let a = Array2::from_shape_fn((9, 9), |(_, j)| if j == 0 { D::ONE } else { D::ZERO });
        let mut low = Context::new(1).unwrap();
        assert!(matches!(
            a.decimal_spectrum(&D::ZERO, 1, &mut low),
            Err(SchurError::Hessenberg(HessenbergError::UnresolvedBasis))
        ));
        let a = arr2(&[[D::new(1, 513)]]);
        assert!(matches!(
            a.decimal_spectrum(&D::ZERO, 0, &mut low),
            Err(SchurError::Hessenberg(HessenbergError::Limit))
        ));
        let a = arr2(&[[0, -1], [1, 0]]).mapv(d);
        assert!(matches!(
            a.decimal_spectrum(&D::ZERO, 513, &mut low),
            Err(SchurError::Hessenberg(HessenbergError::Limit))
        ));
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix3};

    use super::{Context, D, Q, d, verify};
    #[test]
    fn exact_and_rounded_nonsymmetric_inputs() {
        let a = Matrix3::from_row_slice(&[0, -15, 20, 15, 32, 24, -20, 24, 18].map(d));
        let mut cx = Context::new(22).unwrap();
        let r = verify(3, &a, &D::ZERO, 0, &mut cx);
        assert_eq!(r.eigenvalues[0].im.as_bounds(), (&d(25), &d(25)));
        assert_eq!(r.eigenvalues[2].re.as_bounds(), (&d(50), &d(50)));
        assert_eq!(r.backward_error_squared_upper, Q::ZERO);
        let a = DMatrix::from_row_slice(
            4,
            4,
            &[0, 0, 0, 1, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0].map(d),
        );
        let r = verify(4, &a, &D::new(1, 18), 100, &mut cx);
        assert_eq!(r.schur.complex_pairs, 1);
        assert!(r.backward_error_squared_upper > Q::ZERO);
    }
}

//! Independent rational diagnostics of square factors and padded values.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]
use core::ops::Index;

use numkit::{Context, Decimal as D, Rational as Q};
use numkit_arrays::{DecimalFullSvd, FullSvd};

fn d(n: i128) -> D {
    D::new(n, 0)
}

fn abs(x: Q) -> Q {
    if x < Q::ZERO { -x } else { x }
}

fn basis<M: Index<(usize, usize), Output = D>>(
    d: usize,
    full: &M,
    retained: usize,
    compact: &M,
    error: &D,
) {
    let q = |i, j| full[(i, j)].to_rational().unwrap();
    let mut maximum = Q::ZERO;
    for i in 0..d {
        for j in 0..d {
            if j < retained {
                assert!(full[(i, j)].total_cmp(&compact[(i, j)]).is_eq());
            }
            if retained == 0 {
                assert_eq!(full[(i, j)], if i == j { D::ONE } else { D::ZERO });
            }
            let mut dot: Q = (0..d).map(|k| q(k, i) * q(k, j)).sum();
            if i == j {
                dot -= Q::ONE;
            }
            maximum = maximum.max(abs(dot));
        }
    }
    assert_eq!(maximum, error.to_rational().unwrap());
    assert!(Q::from_integer(d as i128) * maximum < Q::ONE);
}

fn verify<T>(
    a: &T,
    (m, n): (usize, usize),
    cutoff: &D,
    cx: &mut Context,
) -> FullSvd<<T as numkit_arrays::DecimalSvd>::Output>
where
    T: DecimalFullSvd,
    T: Index<(usize, usize), Output = D>,
    <T as numkit_arrays::DecimalSvd>::Output: Index<(usize, usize), Output = D>,
{
    let tolerance = D::new(1, 20);
    let mut original = *cx;
    let compact = a
        .decimal_svd(&tolerance, cutoff, 24, &mut original)
        .unwrap();
    let full = a.decimal_full_svd(&tolerance, cutoff, 24, cx).unwrap();
    assert_eq!(full.retained, compact.singular_values.len());
    assert_eq!(full.singular_values.len(), m.min(n));
    assert_eq!(
        (full.sweeps, full.rotations),
        (compact.sweeps, compact.rotations)
    );
    assert!(
        full.max_correlation
            .total_cmp(&compact.max_correlation)
            .is_eq()
    );
    assert!(full.max_residual.total_cmp(&compact.max_residual).is_eq());
    basis(
        m,
        &full.u,
        full.retained,
        &compact.u,
        &full.max_u_orthogonality_error,
    );
    basis(
        n,
        &full.v,
        full.retained,
        &compact.v,
        &full.max_v_orthogonality_error,
    );
    for (j, x) in full.singular_values.iter().enumerate() {
        if j < full.retained {
            assert!(x.total_cmp(&compact.singular_values[j]).is_eq());
        } else {
            assert_eq!(*x, D::ZERO);
        }
    }
    let mut max = Q::ZERO;
    for i in 0..m {
        for j in 0..n {
            let mut delta = a[(i, j)].to_rational().unwrap();
            for (k, s) in full.singular_values.iter().enumerate() {
                delta -= full.u[(i, k)].to_rational().unwrap()
                    * s.to_rational().unwrap()
                    * full.v[(j, k)].to_rational().unwrap();
            }
            max = max.max(abs(delta));
        }
    }
    assert_eq!(max, full.max_residual.to_rational().unwrap());
    full
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, arr2, s};
    use numkit::{Rounding, Status};
    use numkit_arrays::{DecimalSvd, FullSvdError, SvdError};

    use super::{Context, D, DecimalFullSvd, d, verify};

    #[test]
    fn repeated_values_and_cutoff_on_strided_tall_and_wide_inputs() {
        let tiny = D::new(1, 512);
        let mut a = Array2::from_elem((8, 6), D::NAN);
        a.slice_mut(s![..;2,..;2])
            .assign(&arr2(&[[3, -4, 0], [4, 3, 0], [0, 0, 0], [0, 0, 0]]).mapv(d));
        a[(4, 4)] = tiny.clone();
        let view = a.slice(s![..;2,..;2]);
        let mut cx = Context::new(24).unwrap();
        for x in [view, view.t()] {
            let r = verify(&x, x.dim(), &tiny, &mut cx);
            assert_eq!(r.retained, 2);
            assert_eq!(r.singular_values, [d(5), d(5), D::ZERO]);
            assert_eq!(r.max_residual, tiny);
            assert_eq!(r.u.dim(), (x.nrows(), x.nrows()));
            assert_eq!(r.v.dim(), (x.ncols(), x.ncols()));
            // The first unused axes have equal scores.
            assert_eq!(r.u[(2, 2)], D::ONE);
            assert_eq!(r.v[(2, 2)], D::ONE);
            let uncut = verify(&x, x.dim(), &D::ZERO, &mut cx);
            assert_eq!(uncut.retained, 3);
            assert_eq!(uncut.singular_values[2], tiny);
            assert_eq!(uncut.max_residual, D::ZERO);
        }
    }

    #[test]
    fn zero_rank_and_empty_shapes() {
        for shape in [(0, 0), (3, 0), (0, 5), (4, 6), (16, 1)] {
            let a = Array2::from_elem(shape, D::ZERO);
            let r = verify(&a, shape, &D::ZERO, &mut Context::new(1).unwrap());
            assert_eq!(r.retained, 0);
            assert_eq!(r.u.dim(), (shape.0, shape.0));
            assert_eq!(r.v.dim(), (shape.1, shape.1));
        }
    }

    #[test]
    fn strict_independence_check_and_precision() {
        let a = Array2::from_elem((5, 1), D::ONE);
        let mut low = Context::new(1).unwrap();
        // The retained column rounds to [0.4;5]. Its squared norm is
        // 0.8, making 5 times this diagonal error exactly one.
        let compact = a.decimal_svd(&D::ZERO, &D::ZERO, 0, &mut low).unwrap();
        assert_eq!(compact.max_u_orthogonality_error, D::new(2, 1));
        assert!(matches!(
            a.decimal_full_svd(&D::ZERO, &D::ZERO, 0, &mut low),
            Err(FullSvdError::UnresolvedBasis)
        ));
        let r = verify(&a, a.dim(), &D::ZERO, &mut Context::new(96).unwrap());
        assert!(r.max_u_orthogonality_error < D::new(1, 94));

        let correlated = arr2(&[[1, 1], [0, 1]]).mapv(d);
        let mut cx = Context::new(30).unwrap();
        assert!(matches!(
            correlated.decimal_full_svd(&D::new(8, 1), &D::ZERO, 0, &mut cx),
            Err(FullSvdError::UnresolvedBasis)
        ));
        assert!(matches!(
            correlated.decimal_full_svd(&D::ZERO, &D::ZERO, 0, &mut cx),
            Err(FullSvdError::Svd(SvdError::NoConvergence { sweeps: 0, .. }))
        ));
    }

    #[test]
    fn exact_independence_threshold_for_a_square_output() {
        // No columns are discarded. With two digits the normalized
        // second column has a first coordinate 0.24 or 0.25.
        let mut cx = Context::new(2).unwrap();
        let tolerance = D::new(26, 2);
        for (component, expected) in [(404, 24), (387, 25)] {
            let mut a = arr2(&[[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]).mapv(d);
            a[(1, 1)] = D::new(component, 2);
            a[(0, 1)] = D::ONE;
            let compact = a.decimal_svd(&tolerance, &D::ZERO, 0, &mut cx).unwrap();
            assert_eq!(compact.max_u_orthogonality_error, D::new(expected, 2));
            let full = a.decimal_full_svd(&tolerance, &D::ZERO, 0, &mut cx);
            if expected == 25 {
                assert!(matches!(full, Err(FullSvdError::UnresolvedBasis)));
            } else {
                assert_eq!(full.unwrap().retained, 4);
            }
        }
    }

    #[test]
    fn added_columns_collect_output_conditions() {
        let a = Array2::from_elem((4, 1), D::ONE);
        let mut cx = Context::new(20)
            .unwrap()
            .with_rounding(Rounding::Floor)
            .with_traps(Status::INEXACT);
        cx.raise(Status::OVERFLOW);
        let r = verify(&a, a.dim(), &D::ZERO, &mut cx);
        assert_eq!(cx.rounding, Rounding::Floor);
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert!(cx.status().contains(Status::OVERFLOW));
        assert_eq!(r.max_residual, D::ZERO);
        assert!(r.max_u_orthogonality_error > D::ZERO);

        // The compact ±0.5 entries fit exactly. The additional
        // directions require inexact subnormal rounding.
        let mut narrow = Context::new(2).unwrap().with_exponents(0, 0).unwrap();
        a.decimal_svd(&D::ZERO, &D::ZERO, 0, &mut narrow).unwrap();
        assert!(!narrow.status().contains(Status::UNDERFLOW));
        assert!(matches!(
            a.decimal_full_svd(&D::ZERO, &D::ZERO, 0, &mut narrow),
            Err(FullSvdError::Svd(SvdError::Arithmetic(_)))
        ));
        assert!(
            narrow
                .status()
                .contains(Status::UNDERFLOW | Status::INEXACT)
        );
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix3x2};

    use super::{Context, D, d, verify};

    #[test]
    fn deficient_rank_reconstruction_and_orthogonality() {
        let a = Matrix3x2::from_row_slice(&[1, 1, 2, 2, -3, -3].map(d));
        let mut cx = Context::new(40).unwrap();
        let cutoff = D::new(1, 45);
        let r = verify(&a, a.shape(), &cutoff, &mut cx);
        assert_eq!(r.retained, 1);
        assert_eq!(r.u.shape(), (3, 3));
        assert_eq!(r.v.shape(), (2, 2));
        assert!(r.max_residual < D::new(1, 38));
        let wide = a.transpose();
        let t = verify(&wide, wide.shape(), &cutoff, &mut cx);
        assert_eq!(t.u, r.v);
        assert_eq!(t.v, r.u);
    }

    #[test]
    fn zero_shapes_and_cutoff_discards_every_direction() {
        let mut cx = Context::new(32).unwrap();
        for (m, n) in [(0, 0), (4, 0), (0, 4), (6, 4)] {
            let a = DMatrix::from_element(m, n, D::ONE);
            let r = verify(&a, (m, n), &d(3), &mut cx);
            assert_eq!(r.retained, 0);
            assert_eq!(r.u.shape(), (m, m));
            assert_eq!(r.v.shape(), (n, n));
            assert_eq!(r.max_residual, if m * n == 0 { D::ZERO } else { D::ONE });
        }
    }
}

//! Exact checks on all singular positions, including discarded columns.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::{Decimal as D, Interval, Rational as Q};
use numkit_arrays::{SingularValueBounds, SvdError, VerifiedSingularValues};

type I = Interval<D>;

fn span(l: i128, h: i128) -> I {
    I::new(D::new(l, 0), D::new(h, 0)).unwrap()
}

fn point(x: i128) -> I {
    span(x, x)
}

fn q(x: &D) -> Q {
    x.to_rational().unwrap()
}

fn verify_radii<M>(r: &SingularValueBounds<M>, m: usize, n: usize) {
    let s = &r.approximation;
    let retained = Q::from_integer(s.singular_values.len() as i128);
    let a = &retained * q(&s.max_u_orthogonality_error);
    let b = &retained * q(&s.max_v_orthogonality_error);
    let (l, h) = r.factor_bounds.as_bounds();
    let (l, h) = (q(l), q(h));
    assert!(Q::ZERO <= l && l <= Q::ONE && Q::ONE <= h);
    let lower = (Q::ONE - &a).max(Q::ZERO) * (Q::ONE - &b).max(Q::ZERO);
    assert!(&l * &l <= lower);
    assert!(&h * &h >= (Q::ONE + a) * (Q::ONE + b));
    let residual = q(&s.max_residual);
    let error = q(&r.residual_radius);
    assert!(error >= Q::ZERO);
    assert!(&error * &error >= Q::from_integer((m * n) as i128) * &residual * residual);
    let delta = error + q(&r.input_radius);
    assert_eq!(r.values.len(), m.min(n));
    for (i, x) in r.values.iter().enumerate() {
        let value = s.singular_values.get(i).map_or(Q::ZERO, q);
        let (lo, hi) = x.as_bounds();
        assert!(lo >= &D::ZERO && q(lo) <= (&value * &l - &delta).max(Q::ZERO));
        assert!(q(hi) >= &value * &h + &delta);
    }
}

// Enclose both exact eigenvalues of the 2×2 Gram matrix. Compare squared
// singular endpoints after moving the trace term to the other side.
fn gram(values: &[I], a: i128, b: i128, c: i128) {
    let r = Q::from_integer((a - c).pow(2) + 4 * b * b);
    let shift = |x: &D| Q::from_integer(2) * q(x) * q(x) - Q::from_integer(a + c);
    for (i, x) in values.iter().enumerate() {
        let (lo, hi) = x.as_bounds();
        let (l, h) = if i == 0 {
            (shift(lo), shift(hi))
        } else {
            (-shift(hi), -shift(lo))
        };
        assert!(l <= Q::ZERO || &l * &l <= r);
        assert!(h >= Q::ZERO && &h * &h >= r);
    }
}

fn corners<M: VerifiedSingularValues>(matrix: &impl Fn(usize, usize, Vec<I>) -> M) {
    let mid = [3, 1, 0, 1, 0, 5];
    let entries: Vec<_> = mid.iter().map(|&x| span(x - 1, x + 1)).collect();
    let transposed = [0, 3, 1, 4, 2, 5].map(|i| entries[i].clone());
    let wide = matrix(2, 3, entries);
    let tall = matrix(3, 2, transposed.to_vec());
    for digits in [1, 2, 7, 16, 41] {
        for cutoff in [D::ZERO, D::from(4), D::from(9)] {
            let solve = |a: &M| {
                a.verified_singular_values(
                    &D::new(1, i32::try_from(digits).unwrap()),
                    &cutoff,
                    8,
                    digits,
                )
                .unwrap()
            };
            let x = solve(&wide);
            let y = solve(&tall);
            verify_radii(&x, 2, 3);
            verify_radii(&y, 3, 2);
            assert_eq!(x.values, y.values);
            assert_eq!(x.rank_bounds(), y.rank_bounds());
            let beta = q(&x.input_radius);
            assert!(&beta * &beta >= Q::from_integer(6));
            for bits in 0..64 {
                let [u, v, w, p, q, r] =
                    core::array::from_fn(|i| mid[i] + if bits & (1 << i) == 0 { -1 } else { 1 });
                let a = u * u + v * v + w * w;
                let b = u * p + v * q + w * r;
                let c = p * p + q * q + r * r;
                gram(&x.values, a, b, c);
                let rank = if a * c > b * b { 2 } else { 1 };
                let (lo, hi) = x.rank_bounds();
                assert!(lo <= rank && rank <= hi);
            }
        }
    }
}

fn ranks<M: VerifiedSingularValues>(matrix: &impl Fn(usize, usize, Vec<I>) -> M) {
    for (m, n) in [(0, 0), (0, 16), (16, 0), (2, 5), (5, 2), (16, 16)] {
        for diagonal in [0, 8] {
            let mut v = vec![point(0); m * n];
            for i in 0..m.min(n) {
                v[i * n + i] = point(diagonal);
            }
            let r = matrix(m, n, v)
                .verified_singular_values(&D::ZERO, &D::ZERO, 0, 24)
                .unwrap();
            let rank = if diagonal == 0 { 0 } else { m.min(n) };
            assert_eq!(r.rank_bounds(), (rank, rank));
            assert_eq!(r.values, vec![point(diagonal); m.min(n)]);
            verify_radii(&r, m, n);
        }
    }
    // The midpoint has rank one. The interval family also admits rank two.
    let uncertain = matrix(2, 2, vec![point(4), point(0), point(0), span(-1, 1)]);
    let x = uncertain
        .verified_singular_values(&D::ZERO, &D::ZERO, 0, 24)
        .unwrap();
    assert_eq!(x.rank_bounds(), (1, 2));
    assert_eq!(x.values, [span(3, 5), span(0, 1)]);

    // Discarded 4 still contributes to the residual. Both positions
    // must be enclosed, even if the compact approximation is empty.
    let exact = matrix(2, 2, vec![point(9), point(0), point(0), point(4)]);
    for (cutoff, retained) in [(0, 2), (4, 1), (9, 0)] {
        let x = exact
            .verified_singular_values(&D::ZERO, &D::from(cutoff), 0, 4)
            .unwrap();
        assert_eq!(x.approximation.singular_values.len(), retained);
        assert!(x.values[0].contains(D::from(9)));
        assert!(x.values[1].contains(D::from(4)));
        verify_radii(&x, 2, 2);
    }
    // A loose tolerance leaves nearly parallel columns. The lower
    // Gram bound vanishes while a finite upper bound still holds.
    let aligned = matrix(2, 2, vec![point(3), point(4), point(0), point(1)]);
    let x = aligned
        .verified_singular_values(&D::new(99, 2), &D::ZERO, 0, 3)
        .unwrap();
    assert_eq!(x.factor_bounds.as_bounds().0, &D::ZERO);
    assert_eq!(x.rank_bounds(), (0, 2));
    gram(&x.values, 9, 12, 17);
    verify_radii(&x, 2, 2);
}

fn limits<M: VerifiedSingularValues>(matrix: &impl Fn(usize, usize, Vec<I>) -> M) {
    let a = matrix(2, 2, vec![point(1), point(1), point(1), point(2)]);
    assert!(matches!(
        a.verified_singular_values(&D::ZERO, &D::ZERO, 0, 16),
        Err(SvdError::NoConvergence { sweeps: 0, .. })
    ));
    assert!(matches!(
        a.verified_singular_values(&D::ONE, &D::ZERO, 1, 16),
        Err(SvdError::InvalidTolerance)
    ));
    assert!(matches!(
        a.verified_singular_values(&D::ZERO, &-D::ONE, 1, 16),
        Err(SvdError::InvalidCutoff)
    ));
    assert!(matches!(
        a.verified_singular_values(&D::ZERO, &D::ZERO, 1, 0),
        Err(SvdError::Limit)
    ));
    assert!(
        matrix(1, 1, vec![point(2)])
            .verified_singular_values(&D::ZERO, &D::ZERO, 1, 513)
            .is_ok()
    );
    assert!(matches!(
        a.verified_singular_values(&D::ZERO, &D::ZERO, 65, 12),
        Err(SvdError::NoConvergence { sweeps: 65, .. })
    ));
    let single = |s: &str| I::singleton(s.parse().unwrap()).unwrap();
    for a in [
        matrix(1, 17, vec![point(0); 17]),
        matrix(17, 1, vec![point(0); 17]),
        matrix(1, 1, vec![single("1e-513")]),
        matrix(1, 1, vec![single("1e513")]),
    ] {
        assert!(a.verified_singular_values(&D::ZERO, &D::ZERO, 1, 4).is_ok());
    }
    let scales = matrix(
        2,
        2,
        vec![single("1e-512"), point(0), point(0), single("1e512")],
    );
    let r = scales
        .verified_singular_values(&D::ZERO, &D::ZERO, 0, 512)
        .unwrap();
    assert_eq!(r.values, [single("1e512"), single("1e-512")]);
    assert_eq!(r.rank_bounds(), (2, 2));
}

fn exercise<M: VerifiedSingularValues>(matrix: impl Fn(usize, usize, Vec<I>) -> M) {
    corners(&matrix);
    ranks(&matrix);
    limits(&matrix);
}

#[cfg(feature = "ndarray")]
#[test]
fn ndarray_and_reversed_view() {
    use ndarray::{Array2, s};
    exercise(|m, n, v| Array2::from_shape_vec((m, n), v).unwrap());
    let a = Array2::from_shape_vec((1, 2), vec![point(3), point(4)]).unwrap();
    let view = a.slice(s![..,..;-1]);
    let r = view
        .verified_singular_values(&D::ZERO, &D::ZERO, 0, 4)
        .unwrap();
    assert_eq!(r.values, [point(5)]);
}

#[cfg(feature = "nalgebra")]
#[test]
fn nalgebra_and_static_view() {
    use nalgebra::{DMatrix, Vector2};
    exercise(|m, n, v| DMatrix::from_row_slice(m, n, &v));
    let a = Vector2::new(point(3), point(4));
    let view = a.fixed_view::<2, 1>(0, 0);
    let r = view
        .verified_singular_values(&D::ZERO, &D::ZERO, 0, 4)
        .unwrap();
    assert_eq!(r.values, [point(5)]);
}

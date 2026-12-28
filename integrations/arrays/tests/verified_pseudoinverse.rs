//! Exact rectangular and degenerate cases for interval pseudoinverses.
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::{Decimal as D, Interval, Rational as Q};
use numkit_arrays::{Verification, VerificationError, VerifiedPseudoinverse};

type Entry = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn point(x: i128) -> Entry {
    Entry::singleton(D::from(x)).unwrap()
}

fn flatten<T: Clone, M: core::ops::Index<(usize, usize), Output = T>>(
    report: Verification<M>,
    (m, n): (usize, usize),
    shape: impl FnOnce(&M) -> (usize, usize),
) -> Verification<Vec<T>> {
    match report {
        Verification::Certified {
            bounds,
            defect,
            radius,
        } => {
            assert_eq!(shape(&bounds), (m, n));
            let mut entries = Vec::new();
            for i in 0..m {
                for j in 0..n {
                    entries.push(bounds[(i, j)].clone());
                }
            }
            Verification::Certified {
                bounds: entries,
                defect,
                radius,
            }
        }
        Verification::SingularMidpoint { column } => Verification::SingularMidpoint { column },
        Verification::Unresolved { defect } => Verification::Unresolved { defect },
    }
}

// Run the same shape and cross-adapter checks for real and complex input.
macro_rules! adapters {
    ($item:ty, $method:ident) => {
        fn run(
            m: usize,
            n: usize,
            data: &[$item],
            p: usize,
        ) -> Result<Verification<Vec<$item>>, VerificationError> {
            #[cfg(feature = "ndarray")]
            let nd = ndarray::ArrayView2::from_shape((m, n), data)
                .unwrap()
                .$method(p)
                .map(|result| flatten(result, (n, m), |b| b.dim()));
            #[cfg(feature = "nalgebra")]
            let na = nalgebra::DMatrix::from_row_slice(m, n, data)
                .$method(p)
                .map(|result| flatten(result, (n, m), |b| b.shape()));
            #[cfg(all(feature = "ndarray", feature = "nalgebra"))]
            assert_eq!(nd, na);
            #[cfg(feature = "ndarray")]
            return nd;
            #[cfg(not(feature = "ndarray"))]
            na
        }
    };
}
adapters!(Entry, verified_pseudoinverse);

#[path = "verified_pseudoinverse/complex.rs"]
mod complex;

fn endpoints(x: &Entry) -> (Q, Q) {
    let (lo, hi) = x.as_bounds();
    (lo.to_rational().unwrap(), hi.to_rational().unwrap())
}

fn certified<T: core::fmt::Debug>(report: Verification<Vec<T>>) -> (Vec<T>, Q, Q) {
    let Verification::Certified {
        bounds,
        defect,
        radius,
    } = report
    else {
        panic!("{report:?}")
    };
    (bounds, defect, radius)
}

// Direct two-column formula via 2×2 minors. Input units are 1/20.
fn inverse(a: [i128; 6]) -> [Q; 6] {
    let [a, b, c, d, e, f] = a;
    let (x, y, z) = (
        a * a + c * c + e * e,
        a * b + c * d + e * f,
        b * b + d * d + f * f,
    );
    let det = (a * d - b * c).pow(2) + (a * f - b * e).pow(2) + (c * f - d * e).pow(2);
    assert!(det > 0);
    [
        z * a - y * b,
        z * c - y * d,
        z * e - y * f,
        x * b - y * a,
        x * d - y * c,
        x * f - y * e,
    ]
    .map(|v| Q::new(20 * v, det as u128).unwrap())
}

#[test]
fn every_corner_for_tall_and_wide_inputs() -> Test {
    let midpoint = [40, 20, 20, 40, 0, 20];
    let p = inverse(midpoint);
    let a = midpoint.map(|v| Entry::new(D::new(5 * (v - 1), 2), D::new(5 * (v + 1), 2)).unwrap());
    let at = [0, 2, 4, 1, 3, 5].map(|i| a[i].clone());
    let (bounds, q, r) = certified(run(3, 2, &a, 12)?);
    let (t, qt, rt) = certified(run(2, 3, &at, 12)?);
    assert_eq!(q, Q::new(101, 280)?);
    assert_eq!(r, Q::new(639, 5012)?);
    assert_eq!(qt, q);
    assert_eq!(rt, r);
    for (k, x) in bounds.iter().enumerate() {
        assert_eq!(x, &t[2 * (k % 3) + k / 3]);
    }
    for mask in 0..64 {
        let corner =
            core::array::from_fn(|i| midpoint[i] + if mask & (1 << i) != 0 { 1 } else { -1 });
        for (i, v) in inverse(corner).into_iter().enumerate() {
            let (lo, hi) = endpoints(&bounds[i]);
            assert!(lo <= v && v <= hi);
            assert!(&p[i] - &r <= v && v <= &p[i] + &r);
        }
    }
    Ok(())
}

#[test]
fn both_projection_residual_and_quadratic_terms_matter() -> Test {
    // [1, t]ᵀ with |t| ≤ 1/2 has inverse [1, t] / (1+t²).
    // Dropping the quadratic term predicts a constant first entry.
    // Dropping the projection residual predicts a zero second entry.
    let a = [point(1), Entry::new(D::new(-5, 1), D::new(5, 1))?];
    let (b, q, r) = certified(run(2, 1, &a, 3)?);
    assert_eq!(q, Q::new(1, 4)?);
    assert_eq!(r, Q::new(2, 3)?);
    assert_eq!(endpoints(&b[0]), (Q::new(666, 1000)?, Q::new(134, 100)?));
    assert_eq!(endpoints(&b[1]), (Q::new(-667, 1000)?, Q::new(667, 1000)?));
    Ok(())
}

#[test]
fn strict_contraction_and_deficient_midpoint() -> Test {
    let unit = 10_i128.pow(24);
    for bound in [unit - 1, unit, unit + 1] {
        // Every member has rank one, even when the bound fails.
        let a = [point(1), Entry::new(D::new(-bound, 24), D::new(bound, 24))?];
        let e = Q::new(bound, unit as u128)?;
        let q = &e * &e;
        let result = run(1, 2, &a, 1)?;
        if bound < unit {
            assert_eq!(certified(result).1, q);
        } else {
            assert_eq!(result, Verification::Unresolved { defect: q });
        }
    }
    let a = [1, 1, 2, 2, 3, 3].map(point);
    assert_eq!(
        run(3, 2, &a, 20)?,
        Verification::SingularMidpoint { column: 1 }
    );
    assert_eq!(
        run(2, 3, &[1, 2, 3, 1, 2, 3].map(point), 20)?,
        Verification::SingularMidpoint { column: 1 }
    );
    Ok(())
}

#[test]
fn exact_and_rounded_point_inputs() -> Test {
    let (b, q, r) = certified(run(2, 1, &[point(2), point(3)], 2)?);
    assert_eq!((q, r), (Q::ZERO, Q::ZERO));
    assert_eq!(endpoints(&b[0]), (Q::new(15, 100)?, Q::new(16, 100)?));
    assert_eq!(endpoints(&b[1]), (Q::new(23, 100)?, Q::new(24, 100)?));
    let (b, _, _) = certified(run(2, 2, &[0, 1, 2, 0].map(point), 1)?);
    assert_eq!(
        b,
        [
            point(0),
            Entry::singleton(D::new(5, 1))?,
            point(1),
            point(0)
        ]
    );
    Ok(())
}

#[test]
fn largest_shape_and_exact_subspace() -> Test {
    let mut tall = vec![point(0); 32 * 16];
    let mut wide = tall.clone();
    for i in 0..16 {
        tall[(31 - i) * 16 + i] = point(1);
        wide[i * 32 + 31 - i] = point(1);
    }
    let (b, q, r) = certified(run(32, 16, &tall, 1)?);
    assert_eq!(b, wide);
    assert_eq!((q, r), (Q::ZERO, Q::ZERO));
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn reversed_view_transposes_the_answer() -> Test {
    use ndarray::{arr2, s};
    let a = arr2(&[[2, 1], [1, 2], [0, 1]]).mapv(point);
    let view = a.slice(s![..;-1,..]).reversed_axes();
    let Verification::Certified { bounds, .. } = a.verified_pseudoinverse(6)? else {
        panic!()
    };
    let Verification::Certified { bounds: t, .. } = view.verified_pseudoinverse(6)? else {
        panic!()
    };
    assert_eq!(t, bounds.slice(s![..,..;-1]).reversed_axes());
    Ok(())
}

#[test]
fn zero_axes_and_limits() -> Test {
    for (m, n) in [(0, 0), (0, 32), (32, 0)] {
        assert_eq!(
            certified(run(m, n, &[], 4096)?),
            (Vec::new(), Q::ZERO, Q::ZERO)
        );
    }
    for (m, n, p) in [(33, 0, 1), (0, 33, 1), (17, 17, 1), (0, 0, 0), (0, 0, 4097)] {
        assert_eq!(
            run(m, n, &vec![point(0); m * n], p),
            Err(VerificationError::Limit)
        );
    }
    for x in [D::new(1, -1024), D::new(1, 1025)] {
        // Validate every endpoint even if the midpoint would be deficient.
        let bad = [point(0), point(0), point(0), Entry::singleton(x)?];
        assert_eq!(run(2, 2, &bad, 5), Err(VerificationError::Limit));
    }
    let zero = Entry::singleton(D::new(0, 1025))?;
    assert_eq!(
        run(1, 1, &[zero], 1)?,
        Verification::SingularMidpoint { column: 0 }
    );
    Ok(())
}

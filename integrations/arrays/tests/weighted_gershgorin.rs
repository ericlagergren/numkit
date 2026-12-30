//! Exact checks for positive diagonal similarities on both matrix adapters.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::{Complex, Decimal as D, Interval, Rational as Q};
use numkit_arrays::{
    SolveError, VerificationError, VerifiedWeightedGershgorin, WeightedGershgorinError as Error,
};

type Test = Result<(), Box<dyn std::error::Error>>;
type Axis = Interval<D>;

fn point(n: i128) -> Axis {
    Axis::singleton(D::from(n)).unwrap()
}

fn family(i: usize, j: usize) -> Axis {
    match (i, j) {
        (0, 0) => point(1),
        (1, 1) => point(3),
        (0, 1) => Axis::new(D::from(-100), D::from(100)).unwrap(),
        (1, 0) => Axis::new(D::new(-1, 3), D::new(1, 3)).unwrap(),
        _ => unreachable!(),
    }
}

fn separation(a: &impl VerifiedWeightedGershgorin) -> Test {
    let original = a.verified_gershgorin(1)?;
    assert!(!original.excludes_zero());
    assert_eq!(original.components(), &[vec![0, 1]]);
    assert_eq!(
        a.verified_weighted_gershgorin(&[D::ONE, D::ONE], 1)?,
        original
    );

    let cover = a.verified_weighted_gershgorin(&[D::from(300), D::ONE], 1)?;
    assert!(cover.excludes_zero());
    assert_eq!(cover.components(), &[vec![0], vec![1]]);
    assert_eq!(cover.regions()[0].radius(), &Q::new(1, 3)?);
    assert_eq!(cover.regions()[1].radius(), &Q::new(3, 10)?);
    // The second radius grows from 0.001. The first shrinks from 100.
    for (p, scale) in [(1, -1021), (5, 1024), (4096, 3)] {
        let w = [D::new(300, scale), D::new(1, scale)];
        assert_eq!(a.verified_weighted_gershgorin(&w, p)?, cover);
    }

    // For off-diagonals 100 and c the eigenvalues are 2 ± √(1+100c).
    // All c = ((k/100)^2-1)/100 below lie inside [-0.001,0.001].
    for k in 95..=104 {
        for (region, n) in cover.regions().iter().zip([200 - k, 200 + k]) {
            let lambda = Complex::new(Q::new(n, 100)?, Q::ZERO);
            assert!(region.contains(&lambda));
        }
    }

    // These two admissible weights have a ratio outside either
    // weight's individual scale limits. Keep it as a rational.
    let extreme = [D::new(1, -1023), D::new(1, 1024)];
    let wide = a.verified_weighted_gershgorin(&extreme, 1)?;
    assert_eq!(wide.regions()[0].radius(), &D::new(1, 2045).to_rational()?);
    assert_eq!(wide.regions()[1].radius(), &D::new(1, -2044).to_rational()?);
    assert!(!wide.excludes_zero());
    Ok(())
}

fn complex(i: usize, j: usize) -> Complex<Axis> {
    if i == j && i != 0 {
        Complex::new(point(3), point(4))
    } else if j == i + 1 {
        Complex::new(
            Axis::new(D::from(-3), D::ONE).unwrap(),
            Axis::new(D::from(-4), D::ONE).unwrap(),
        )
    } else {
        Complex::new(point(0), point(0))
    }
}

fn contact(a: &impl VerifiedWeightedGershgorin) -> Test {
    // Every member is triangular, so 3+4i occurs twice and 0 once.
    // With the middle choice, radii 2 and 3 touch exactly at (6/5,8/5).
    let eps = D::new(1, 60);
    for (last, separated) in [
        (D::from(6) - &eps, true),
        (D::from(6), false),
        (D::from(6) + &eps, false),
    ] {
        let w = [D::from(25), D::from(10), last];
        let r = a.verified_weighted_gershgorin(&w, 1)?;
        let t = Complex::new(Q::new(6, 5)?, Q::new(8, 5)?);
        assert!(r.regions()[0].contains(&t));
        assert_eq!(r.regions()[1].contains(&t), !separated);
        assert_eq!(r.regions()[2].radius(), &Q::ZERO);
        assert!(!r.excludes_zero());
        if separated {
            assert_eq!(r.components(), &[vec![0], vec![1, 2]]);
        } else {
            assert_eq!(r.components(), &[vec![0, 1, 2]]);
        }
    }
    Ok(())
}

fn dense(a: &impl VerifiedWeightedGershgorin) -> Test {
    // Each off-diagonal entry is 1+i. Bound √2 once per entry
    // before exact weighting, even when the ratio is nonterminating.
    for (p, bound) in [(1, Q::from_integer(2)), (5, Q::new(14143, 10000)?)] {
        let weights = [D::from(3), D::ONE, D::from(2)];
        let r = a.verified_weighted_gershgorin(&weights, p)?;
        assert_eq!(r.components(), &[vec![0, 1, 2]]);
        for (region, factor) in r.regions().iter().zip([1, 5, 2]) {
            assert_eq!(region.radius(), &(&bound * Q::from_integer(factor)));
        }
        // Rank one, with eigenvalues 0, 0 and 3+3i.
        for n in [0, 3] {
            let x = Complex::new(Q::from_integer(n), Q::from_integer(n));
            assert!(r.regions().iter().any(|z| z.contains(&x)));
        }
    }
    Ok(())
}

// Sixteen independent blocks with diagonal c+7i (or c in the real
// case) and off-diagonals in [-1,0] and [0,4]. The first two blocks
// share a center. All others are five units apart.
fn center(i: usize) -> i128 {
    3 + 5 * (i / 2).saturating_sub(1) as i128
}

fn block(i: usize, j: usize) -> Axis {
    if i == j {
        point(center(i))
    } else if i / 2 != j / 2 {
        point(0)
    } else if i < j {
        Axis::new(-D::ONE, D::ZERO).unwrap()
    } else {
        Axis::new(D::ZERO, D::from(4)).unwrap()
    }
}

fn shifted(i: usize, j: usize) -> Complex<Axis> {
    Complex::new(block(i, j), point(if i == j { 7 } else { 0 }))
}

fn full_order(a: &impl VerifiedWeightedGershgorin, shift: i128) -> Test {
    assert_eq!(a.verified_gershgorin(2)?.components().len(), 1);
    let w = core::array::from_fn::<_, 32, _>(|i| D::from(1 + (i % 2) as i128));
    let r = a.verified_weighted_gershgorin(&w, 2)?;
    assert!(r.excludes_zero());
    assert_eq!(r.components().len(), 15);
    assert_eq!(r.components()[0], [0, 1, 2, 3]);
    for (k, group) in r.components().iter().enumerate().skip(1) {
        assert_eq!(group, &[2 * k + 2, 2 * k + 3]);
    }
    // At off-diagonals −1 and 4 the eigenvalues attain both
    // boundaries of each disk. The first pair occurs twice.
    for (i, region) in r.regions().iter().enumerate() {
        assert_eq!(region.radius(), &Q::from_integer(2));
        for offset in [-2, 2] {
            let lambda = Complex::new(Q::from_integer(center(i)), Q::from_integer(shift + offset));
            assert!(region.contains(&lambda));
        }
    }
    Ok(())
}

fn invalid(a: &impl VerifiedWeightedGershgorin) -> Test {
    for actual in [0, 1, 3] {
        assert_eq!(
            a.verified_weighted_gershgorin(&vec![D::ONE; actual], 5),
            Err(Error::Length {
                expected: 2,
                actual
            })
        );
    }
    for x in [
        D::ZERO,
        -D::ZERO,
        D::new(0, i32::MAX),
        -D::ONE,
        D::NAN,
        D::INFINITY,
        D::NEG_INFINITY,
    ] {
        assert_eq!(
            a.verified_weighted_gershgorin(&[D::ONE, x], 5),
            Err(Error::InvalidWeight(1))
        );
    }
    let oversized = format!("{}e-512", "1".repeat(1025)).parse::<D>()?;
    for x in [D::new(1, 1025), D::new(1, -1024), oversized] {
        assert!(a.verified_weighted_gershgorin(&[x, D::ONE], 5).is_ok());
    }
    Ok(())
}

fn shape<M: VerifiedWeightedGershgorin>(make: impl Fn(usize, usize) -> M) -> Test {
    assert!(
        make(0, 0)
            .verified_weighted_gershgorin(&[], 1)?
            .regions()
            .is_empty()
    );
    assert_eq!(
        make(1, 1).verified_weighted_gershgorin(&[D::ONE], 0),
        Err(Error::Verification(VerificationError::Limit))
    );
    for (n, p) in [(1, 4097), (33, 1)] {
        assert!(
            make(n, n)
                .verified_weighted_gershgorin(&vec![D::ONE; n], p)
                .is_ok()
        );
    }
    let err = SolveError::NonSquare {
        rows: 2,
        columns: 1,
    };
    assert_eq!(
        make(2, 1).verified_weighted_gershgorin(&[D::ONE, D::ONE], 1),
        Err(Error::Verification(VerificationError::System(err)))
    );
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn ndarray_order_32() -> Test {
    use ndarray::Array2;
    full_order(&Array2::from_shape_fn((32, 32), |(i, j)| block(i, j)), 0)?;
    full_order(&Array2::from_shape_fn((32, 32), |(i, j)| shifted(i, j)), 7)
}

#[cfg(feature = "nalgebra")]
#[test]
fn nalgebra_order_32() -> Test {
    use nalgebra::DMatrix;
    full_order(&DMatrix::from_fn(32, 32, block), 0)?;
    full_order(&DMatrix::from_fn(32, 32, shifted), 7)
}

#[cfg(feature = "ndarray")]
#[test]
fn ndarray_strided() -> Test {
    use ndarray::{Array2, s};
    let data = Array2::from_shape_fn((2, 2), |(i, j)| family(1 - j, i));
    let view = data.slice(s![..,..;-1]).reversed_axes();
    separation(&view)?;
    invalid(&view)?;
    contact(&Array2::from_shape_fn((3, 3), |(i, j)| complex(i, j)))?;
    dense(&Array2::from_elem((3, 3), Complex::new(point(1), point(1))))?;
    shape(|n, m| Array2::from_elem((n, m), point(0)))
}

#[cfg(feature = "nalgebra")]
#[test]
fn nalgebra_strided() -> Test {
    use nalgebra::{DMatrix, Matrix3};
    let data = DMatrix::from_fn(3, 3, |i, j| {
        if i % 2 == 0 && j % 2 == 0 {
            family(i / 2, j / 2)
        } else {
            point(999)
        }
    });
    let view = data.view_with_steps((0, 0), (2, 2), (1, 1));
    separation(&view)?;
    invalid(&view)?;
    contact(&Matrix3::from_fn(complex))?;
    dense(&Matrix3::from_element(Complex::new(point(1), point(1))))?;
    shape(|n, m| DMatrix::from_element(n, m, point(0)))
}

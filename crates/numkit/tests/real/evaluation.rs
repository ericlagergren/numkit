//! Real arithmetic, adaptive precision and domain handling.

use numkit::{
    Context, Decimal, QuadraticSurd, Rational,
    real::{ComputableReal, DecimalReal as Real, RealError},
};

use super::Probe;

type Result = core::result::Result<(), Box<dyn std::error::Error>>;

#[test]
fn roots_and_exact_inputs() -> Result {
    let x = Real::from(2).sqrt();
    let source: &dyn ComputableReal = &x;
    assert_eq!(source.enclose(5)?.to_string(), "[1.41421, 1.41422]");
    let fine = x.enclose(100)?;
    let mut cx = Context::new(210)?;
    assert!(fine.width_with(&mut cx)? <= Decimal::new(1, 100));
    assert!(fine.square_with(&mut cx)?.contains(Decimal::from(2)));
    let surd = QuadraticSurd::sqrt(Rational::from_integer(2))?;
    assert_eq!(Real::from(surd).enclose(100)?, fine);
    let third = Real::from(Rational::new(1, 3)?);
    assert_eq!(third.enclose(3)?.to_string(), "[0.333, 0.334]");
    assert!((third * Real::from(3)).enclose(4)?.contains(Decimal::ONE));
    assert!(Real::try_from(Decimal::NAN).is_err());
    let binary = Real::try_from(numkit::binary::Float::from(2.25))?;
    assert!(binary.sqrt().enclose(40)?.contains(Decimal::new(15, 1)));
    assert!(Real::try_from(numkit::binary::Float::INFINITY).is_err());
    Ok(())
}

#[test]
fn adaptive_cancellation() -> Result {
    let huge = Real::try_from(Decimal::new(1, -50))?;
    let gap = (huge.clone() + Real::from(1)) - huge;
    let x = -Real::from(2) / gap;
    assert_eq!(x.at_width(3, 25), Err(RealError::Unresolved));
    assert!(x.enclose(3)?.contains(Decimal::from(-2)));
    Ok(())
}

#[test]
fn widths_meet_the_requested_tolerance() -> Result {
    let root = Real::from(2).sqrt();
    let huge = Real::try_from(Decimal::new(1, -40))?;
    // The first two straddle a grid point, so rounding them to the grid
    // would double the width. The last needs more than the initial precision.
    for (x, digits) in [
        ((Real::pi() * (Real::from(1) + Real::from(1))).sin(), 3),
        (Real::from(1).exp() * Real::from(-1).exp(), 20),
        (huge * root, 5),
    ] {
        let y = x.enclose(digits)?;
        assert!(!y.is_singleton());
        let (lo, hi) = y.as_bounds();
        assert!(hi - lo <= Decimal::new(1, i32::try_from(digits)?), "{y}");
    }
    Ok(())
}

#[test]
fn limits_and_domains() -> Result {
    assert_eq!(Real::from(-1).sqrt().enclose(4), Err(RealError::Domain));
    assert_eq!(
        (Real::from(1) / Real::from(0)).enclose(3),
        Err(RealError::Domain)
    );
    assert_eq!(Real::from(2).enclose(usize::MAX), Err(RealError::Limit));
    assert!(
        Real::from(1)
            .at_width(1, numkit::MAX_PRECISION + 1)?
            .is_singleton()
    );
    let mut x = Real::from(1);
    for _ in 0..256 {
        x = x.clone() * x;
    }
    assert!(x.enclose(0)?.contains(Decimal::ONE));
    assert!(x.sqrt().enclose(1)?.is_singleton());
    let mut deep = Real::from(1);
    for _ in 0..50_000 {
        deep = -deep;
    }
    drop(deep);
    Ok(())
}

/// Borrowed operands, assignments and iterators build the same expressions.
#[test]
fn operators() -> Result {
    let (a, b) = (Real::from(7), Real::from(2).sqrt());
    macro_rules! same {
        ($op:tt $assign:tt) => {
            let want = (a.clone() $op b.clone()).enclose(20)?;
            let mut x = a.clone();
            x $assign &b;
            let mut y = a.clone();
            y $assign b.clone();
            for z in [&a $op &b, a.clone() $op &b, &a $op b.clone(), x, y] {
                assert_eq!(z.enclose(20)?, want);
            }
        };
    }
    same!(+ +=);
    same!(- -=);
    same!(* *=);
    same!(/ /=);
    assert_eq!((-&a).enclose(3)?.to_string(), "[-7, -7]");
    let empty: [Real; 0] = [];
    assert_eq!(
        empty.iter().sum::<Real>().enclose(3)?,
        Real::from(0).enclose(3)?
    );
    assert_eq!(
        empty.iter().product::<Real>().enclose(3)?,
        Real::from(1).enclose(3)?
    );
    let product: Real = (1..=5).map(Real::from).product();
    assert!(product.enclose(3)?.contains(Decimal::from(120)));
    // The operands form a balanced tree.
    let sum: Real = (1..=1000).map(Real::from).sum();
    assert!(sum.enclose(3)?.contains(Decimal::from(500_500)));
    // Subtraction order is irrelevant here, but term order must not change.
    let mixed: Real = [a.clone(), -a, b.clone()].iter().sum();
    assert_eq!(mixed.enclose(9)?, b.enclose(9)?);
    Ok(())
}

#[test]
fn rational_root_enclosures() -> Result {
    // Exact integer comparisons on both sides. An interval of zero width
    // around a rounded approximation would fail one of the inequalities.
    for (a, b) in [(1, 7), (2, 3), (17, 5), (81, 4), (10_001, 10_000)] {
        let x = Real::from(Rational::new(a, b)?).sqrt();
        for digits in [0, 1, 7, 25, 64] {
            let interval = x.enclose(digits)?;
            let (lo, hi) = interval.as_bounds();
            let mut exact = Context::UNLIMITED;
            let lower = exact.mul(lo, lo);
            let upper = exact.mul(hi, hi);
            assert!(lo >= &Decimal::ZERO);
            assert!(exact.mul(&lower, &Decimal::from(b)) <= Decimal::from(a));
            assert!(exact.mul(&upper, &Decimal::from(b)) >= Decimal::from(a));
            assert!(exact.sub(hi, lo) <= Decimal::new(1, digits as i32));
            assert!(exact.status().is_empty());
        }
    }
    Ok(())
}

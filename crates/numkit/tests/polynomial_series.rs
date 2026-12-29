//! Exact composition and formal inverses about zero.
#![cfg(feature = "alloc")]

use numkit::{ConversionError, Rational as R, RationalPolynomial as P};

type Test = Result<(), ConversionError>;

fn integers<const N: usize>(c: [i128; N]) -> P {
    P::new(c.map(R::from_integer))
}

fn low(p: &P, order: usize) -> P {
    let c = p.coefficients();
    P::new(&c[c.len().saturating_sub(order)..])
}

#[test]
fn constants_cancellation_and_large_orders() {
    let p = integers([1, 0, -1]);
    for order in [0, 1, 2, 3, usize::MAX] {
        assert_eq!(P::ZERO.compose_truncated(&p, order), P::ZERO);
        assert_eq!(
            p.compose_truncated(&P::ZERO, order),
            low(&integers([-1]), order)
        );
        assert_eq!(p.compose_truncated(&integers([-1]), order), P::ZERO);
        assert_eq!(
            integers([7]).compose_truncated(&p, order),
            low(&integers([7]), order)
        );
        assert_eq!(
            p.compose_truncated(&integers([1, 0]), order),
            low(&p, order)
        );
    }
    assert_eq!(p.compose(&integers([1, 1])), integers([1, 2, 0]));
}

#[test]
fn high_outer_powers_survive_a_shift() {
    let mut c = vec![R::ZERO; 1001];
    c[0] = R::ONE;
    let p = P::new(c);
    assert_eq!(
        p.compose_truncated(&integers([1, 1]), 3),
        integers([499500, 1000, 1])
    );
    assert_eq!(p.compose_truncated(&p, 3), P::ZERO);
    assert_eq!(integers([1, 2, 3]).compose_truncated(&p, 3), integers([3]));
}

#[test]
fn compare_with_explicit_powers_and_nested_evaluation() -> Test {
    let inputs = [
        P::ZERO,
        integers([-3]),
        integers([1, 0]),
        integers([1, -2]),
        integers([2, 0, -1, 0]),
        P::new([R::new(-2, 3)?, R::new(5, 2)?, R::ZERO, R::new(7, 4)?]),
    ];
    for f in &inputs {
        for g in &inputs {
            // Build the sum of individual monomials from the constant up.
            let mut power = integers([1]);
            let mut sum = P::ZERO;
            for c in f.coefficients().iter().rev() {
                sum += &power * P::new([c.clone()]);
                power *= g;
            }
            assert_eq!(f.compose(g), sum);
            for order in 0..=11 {
                assert_eq!(f.compose_truncated(g, order), low(&sum, order));
            }
            for x in [R::ZERO, R::ONE, R::new(-4, 7)?] {
                assert_eq!(sum.evaluate(&x), f.evaluate(&g.evaluate(&x)));
            }
        }
    }
    Ok(())
}

#[test]
fn known_reversions() -> Test {
    // (sqrt(1 + 4x) - 1)/2 has alternating Catalan coefficients.
    let f = integers([1, 1, 0]);
    assert_eq!(
        f.revert_series(10)?,
        integers([1430, -429, 132, -42, 14, -5, 2, -1, 1, 0])
    );
    // Solve [x^k] (f(g)-x) = 0 for each new coefficient in SymPy.
    let f = P::new([R::new(3, 2)?, R::new(-2, 3)?, R::new(1, 4)?, R::ZERO]);
    assert_eq!(
        f.revert_series(9)?,
        P::new([
            R::new(-2346683727872, 729)?,
            R::new(-36508794880, 243)?,
            R::new(-400031744, 81)?,
            R::new(-6639616, 81)?,
            R::new(102400, 27)?,
            R::new(4736, 9)?,
            R::new(128, 3)?,
            R::from_integer(4),
            R::ZERO,
        ])
    );
    Ok(())
}

#[test]
fn both_compositions_are_the_identity_modulo_each_order() -> Test {
    let x = integers([1, 0]);
    for f in [
        x.clone(),
        integers([-7, 0]),
        integers([1, 0, 1, 0]),
        integers([2, 0, 0, 0, -1, 0]),
        P::new([R::new(-5, 7)?, R::new(1, 3)?, R::new(-7, 2)?, R::ZERO]),
    ] {
        for order in 0..=12 {
            let g = f.revert_series(order)?;
            assert!(g.coefficients().len() <= order);
            assert_eq!(g.compose_truncated(&f, order), low(&x, order));
            assert_eq!(f.compose_truncated(&g, order), low(&x, order));
            if order >= 2 {
                assert_eq!(g.revert_series(order)?, low(&f, order));
            }
        }
    }
    Ok(())
}

#[test]
fn inverse_domain_and_storage() -> Test {
    for f in [
        P::ZERO,
        integers([1]),
        integers([1, 0, 0]),
        integers([1, 1]),
    ] {
        for order in [0, 1, 4, usize::MAX] {
            assert_eq!(f.revert_series(order), Err(ConversionError::Invalid));
        }
    }
    let f = integers([-2, 0]);
    assert_eq!(
        f.revert_series(usize::MAX)?,
        P::new([R::new(-1, 2)?, R::ZERO])
    );
    let nonlinear = integers([1, -2, 0]);
    // Neither capacity can fit in a Vec<Rational>.
    for order in [isize::MAX as usize, usize::MAX] {
        assert_eq!(nonlinear.revert_series(order), Err(ConversionError::Range));
    }
    Ok(())
}

#[test]
fn catalan_inverse_beyond_order_256() -> Test {
    // The inverse of x−x² is (1−√(1−4x))/2. Its coefficient of x^n
    // is C_(n−1). Generate Catalan numbers by their successive ratios.
    let order = 257;
    let f = integers([-1, 1, 0]);
    let g = f.revert_series(order)?;
    let mut coefficients = vec![R::ZERO, R::ONE];
    let mut catalan = R::ONE;
    for k in 1..order - 1 {
        catalan *= R::new((4 * k - 2) as i128, (k + 1) as u128)?;
        coefficients.push(catalan.clone());
    }
    coefficients.reverse();
    assert_eq!(g, P::new(coefficients));
    let x = integers([1, 0]);
    assert_eq!(f.compose_truncated(&g, order), x);
    assert_eq!(g.compose_truncated(&f, order), x);
    Ok(())
}

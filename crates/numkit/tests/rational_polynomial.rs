//! Exact polynomial arithmetic, coefficient order and conversion to borrowed views.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal, DecimalClassify, Polynomial, Rational as R,
    RationalPolynomial as P, Rounding, Status, d64,
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn integers<const N: usize>(coefficients: [i128; N]) -> P {
    P::new(coefficients.map(R::from_integer))
}

#[test]
fn views_and_normalization() -> Test {
    // DecimalClassify remains sufficient in downstream generic code.
    fn degree<T: DecimalClassify>(c: &[T]) -> Option<usize> {
        Polynomial::degree(&Polynomial::new(c))
    }
    assert_eq!(degree(&[d64::ZERO, d64::ONE]), Some(0));
    let c = [R::ZERO, R::new(2, 3)?, R::ZERO, -R::ONE];
    let view = Polynomial::new(&c);
    assert_eq!(view.coefficients(), c);
    assert_eq!(view.degree(), Some(2));
    let x = R::new(3, 2)?;
    let expected = (R::new(1, 2)?, R::from_integer(2));
    for mode in [Rounding::Floor, Rounding::Ceiling] {
        assert_eq!(view.evaluate_round(&x, mode)?, expected.0);
        assert_eq!(view.evaluate_with_derivative_round(&x, mode)?, expected);
    }
    let owned = P::from(view);
    assert_eq!(owned.evaluate_with_derivative(&x), expected);
    assert_eq!(owned.coefficients(), &c[1..]);
    assert_eq!(owned.degree(), Some(2));
    let borrowed = owned.as_polynomial();
    assert!(core::ptr::eq(borrowed.coefficients(), owned.coefficients()));
    assert_eq!(borrowed.evaluate(&x)?, expected.0);
    assert_eq!(borrowed.evaluate_with_derivative(&x)?, expected);
    assert_eq!(owned.into_coefficients(), &c[1..]);
    Ok(())
}

#[test]
fn decimal_inputs_preserve_exact_values() -> Test {
    let c = [-Decimal::ZERO, Decimal::new(125, 2), Decimal::new(-25, 2)];
    let p = P::try_from(Polynomial::new(&c))?;
    assert_eq!(p.coefficients(), &[R::new(5, 4)?, R::new(-1, 4)?]);
    assert_eq!(p.evaluate(&R::new(1, 5)?), R::ZERO);
    assert_eq!(P::try_from(Polynomial::new(&[d64::ONE]))?, integers([1]));
    assert_eq!(
        P::try_from(Polynomial::new(&[d64::ONE, d64::INFINITY])),
        Err(ConversionError::NonFinite)
    );
    assert_eq!(
        P::try_from(Polynomial::new(&[Decimal::new(1, -100_000_000)])),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn zero_and_constants() {
    let c = integers([0, 7]);
    for zero in [P::ZERO, P::default(), integers([]), integers([0, 0])] {
        assert_eq!(zero.degree(), None);
        assert!(zero.is_zero());
        assert!(zero.coefficients().is_empty());
        assert_eq!(zero.as_polynomial().degree(), None);
        assert_eq!(zero.evaluate_with_derivative(&R::ONE), (R::ZERO, R::ZERO));
        assert_eq!(&zero + &c, c);
        assert_eq!(&zero - &c, -&c);
        assert_eq!(&c * &zero, zero);
        assert_eq!(zero.derivative(), zero);
        assert_eq!(zero.integral(R::ZERO), zero);
        assert_eq!(zero.integral(R::from_integer(7)), c);
        assert_eq!(zero.gcd(&zero), zero);
        assert_eq!(zero.gcd(&c), integers([1]));
        assert_eq!(zero.checked_div_rem(&c), Ok((P::ZERO, P::ZERO)));
        assert_eq!(
            c.checked_div_rem(&zero),
            Err(ConversionError::DivisionByZero)
        );
        assert_eq!(
            zero.checked_div_rem(&zero),
            Err(ConversionError::DivisionByZero)
        );
    }
    assert_eq!(c.derivative(), P::ZERO);
    assert_eq!(
        c.evaluate_with_derivative(&R::ONE),
        (R::from_integer(7), R::ZERO)
    );
}

#[test]
fn formal_calculus_and_coefficient_alignment() -> Test {
    let cubic = P::new([R::new(1, 2)?, R::ZERO, R::new(-2, 3)?, R::from_integer(3)]);
    let linear = P::new([R::new(2, 3)?, R::new(1, 4)?]);
    let sum = &cubic + &linear;
    assert_eq!(
        sum,
        P::new([R::new(1, 2)?, R::ZERO, R::ZERO, R::new(13, 4)?])
    );
    assert_eq!(&sum - &cubic, linear);
    assert_eq!(&linear - &sum, -&cubic);
    assert_eq!(&sum - &sum, P::ZERO);
    let d = P::new([R::new(3, 2)?, R::ZERO, R::new(-2, 3)?]);
    assert_eq!(cubic.derivative(), d);
    assert_eq!(d.integral(R::from_integer(3)), cubic);
    let primitive = cubic.integral(R::new(-1, 7)?);
    assert_eq!(
        primitive,
        P::new([
            R::new(1, 8)?,
            R::ZERO,
            R::new(-1, 3)?,
            R::from_integer(3),
            R::new(-1, 7)?
        ])
    );
    assert_eq!(primitive.derivative(), cubic);
    let product = &cubic * &linear;
    assert_eq!(
        product.derivative(),
        &d * &linear + &cubic * linear.derivative()
    );
    for x in [R::ZERO, R::ONE, R::new(-3, 5)?] {
        assert_eq!(
            product.evaluate(&x),
            cubic.evaluate(&x) * linear.evaluate(&x)
        );
        assert_eq!(cubic.evaluate_with_derivative(&x).1, d.evaluate(&x));
    }
    Ok(())
}

#[test]
fn quotient_remainder_and_monic_gcd() -> Test {
    let common = integers([1, -2]);
    let b = &common * integers([2, 1]);
    let q = P::new([R::new(1, 3)?, R::ZERO, R::new(-1, 7)?]);
    let a = &b * &q + &common;
    assert_eq!(&a / &b, q);
    assert_eq!(&a % &b, common);
    assert_eq!(a.gcd(&b), common);
    assert_eq!(b.gcd(&a), common);
    assert_eq!(a.gcd(&P::ZERO).coefficients().first(), Some(&R::ONE));
    let repeated = integers([-3, 6]) * &common * &common;
    assert_eq!(repeated.gcd(&repeated.derivative()), integers([1, -4, 4]));
    assert_eq!(common.gcd(&integers([1, 2])), integers([1]));
    Ok(())
}

#[test]
fn division_identity_on_small_signed_polynomials() -> Test {
    let mut cases = Vec::new();
    for a in -1..=1 {
        for b in -1..=1 {
            for c in -1..=1 {
                cases.push(P::new([R::new(a, 2)?, R::new(b, 3)?, R::new(c, 5)?]));
            }
        }
    }
    for a in &cases {
        for b in cases.iter().filter(|b| !b.is_zero()) {
            let (q, r) = a.checked_div_rem(b)?;
            assert!(r.degree() < b.degree());
            assert_eq!(&(b * q + r), a);
        }
    }
    Ok(())
}

#[test]
fn large_components_cancel_before_decimal_conversion() -> Test {
    let big = R::from_integer(2).checked_powi(400)?;
    let x = R::new(1, 3)?;
    let a = P::new([big.clone(), -(&big * &x), x.clone()]);
    let b = P::new([R::ONE, -&x]);
    let (q, r) = a.checked_div_rem(&b)?;
    assert_eq!(q, P::new([big, R::ZERO]));
    assert_eq!(r, P::new([x.clone()]));
    let mut cx = Context::new(3)?;
    let value = a.evaluate(&x);
    assert_eq!(value, x);
    assert_eq!(cx.status(), Status::EMPTY);
    assert_eq!(value.to_decimal(&mut cx), Decimal::new(333, 3));
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

//! Factorial conventions and truncation for univariate Taylor jets.

use numkit::{Bid32, Bid64, ConversionError, Dpd128, Dual, Jet, dec};

#[test]
fn dual_seed_and_truncation() {
    type J = Jet<Bid64, 5>;
    let x = J::variable(Bid64::try_from(2).unwrap());
    let f = x * x * x - x;
    assert_eq!(
        f.into_coefficients(),
        [6, 11, 6, 1, 0].map(|n| Bid64::try_from(n).unwrap())
    );
    for (k, v) in [6, 11, 12, 6, 0].into_iter().enumerate() {
        assert_eq!(f.derivative(k), Some(Bid64::try_from(v).unwrap()));
    }
    assert_eq!(f.derivative(5), None);
    let h = J::variable(Bid64::ZERO);
    assert_eq!(h * h * h * h * h, J::constant(Bid64::ZERO));
    assert_eq!(x + (-x), J::constant(Bid64::ZERO));
    let a = Dual::new(dec!(1.234567 as Bid32), dec!(-2.468135 as Bid32));
    let b = Dual::new(dec!(3.703701 as Bid32), dec!(7.407402 as Bid32));
    let lhs = Jet::from_coefficients([a.value, a.derivative]);
    let rhs = Jet::from_coefficients([b.value, b.derivative]);
    let dual = a * b;
    assert_eq!(
        (lhs * rhs).into_coefficients(),
        [dual.value, dual.derivative]
    );
}

#[test]
fn compose_and_divide() -> Result<(), ConversionError> {
    type J = Jet<Bid64, 6>;
    let h = J::variable(Bid64::ZERO);
    let one = J::constant(Bid64::ONE);
    let f = one + h + h * h;
    let g = h - h * h;
    assert_eq!(f.try_compose(&g)?, one + g + g * g);
    assert_eq!(f.try_compose(&one), Err(ConversionError::Invalid));
    let series = one.try_div(&(one - h))?;
    assert_eq!(series.into_coefficients(), [Bid64::ONE; 6]);
    assert_eq!(series * (one - h), one);
    assert_eq!(one.try_div(&h), Err(ConversionError::DivisionByZero));
    Ok(())
}

#[test]
fn empty_and_order_zero() -> Result<(), ConversionError> {
    let empty = Jet::<Bid32, 0>::variable(Bid32::ONE);
    assert_eq!(empty.derivative(0), None);
    assert_eq!(empty.try_exp()?, empty);
    assert_eq!(empty.try_sin_cos()?, (empty, empty));
    assert_eq!(empty.try_compose(&empty)?, empty);
    assert_eq!(empty * empty, empty);
    assert_eq!(empty.try_div(&empty), Err(ConversionError::Invalid));
    let one = Jet::<Bid32, 1>::variable(Bid32::ONE);
    assert_eq!((one * one).into_coefficients(), [Bid32::ONE]);
    assert_eq!(one.derivative(1), None);
    Ok(())
}

#[test]
fn elementary_chain_rules() -> Result<(), ConversionError> {
    type J = Jet<Dpd128, 7>;
    let x = J::variable(Dpd128::ZERO);
    let (s, c) = x.try_sin_cos()?;
    for (k, value) in [0, 1, 0, -1, 0, 1, 0].into_iter().enumerate() {
        assert_eq!(s.derivative(k), Some(Dpd128::try_from(value).unwrap()));
    }
    for (k, value) in [1, 0, -1, 0, 1, 0, -1].into_iter().enumerate() {
        assert_eq!(c.derivative(k), Some(Dpd128::try_from(value).unwrap()));
    }
    let exp_square = (x * x).try_exp()?;
    for (k, value) in [1, 0, 2, 0, 12, 0, 120].into_iter().enumerate() {
        assert_eq!(
            exp_square.derivative(k),
            Some(Dpd128::try_from(value).unwrap())
        );
    }
    let a = dec!(0.25 as Dpd128);
    let d = Dual::variable(a);
    let x = J::variable(a);
    let (s, c) = x.try_sin_cos()?;
    for (jet, dual) in [
        (s, d.try_sin()?),
        (c, d.try_cos()?),
        (x.try_exp()?, d.try_exp()?),
    ] {
        assert_eq!(jet.derivative(0), Some(dual.value));
        assert_eq!(jet.derivative(1), Some(dual.derivative));
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn exact_polynomial_derivatives() -> Result<(), ConversionError> {
    use numkit::Rational;
    type J = Jet<Rational, 9>;
    // Independently differentiate monomials and evaluate at each point.
    for a in -4i128..=4 {
        let x = J::variable(Rational::from_integer(a));
        let mut power = J::constant(Rational::ONE);
        for degree in 0u32..=14 {
            for k in 0u32..=8 {
                let expected = if k > degree {
                    0
                } else {
                    let factor: i128 = (0..k).map(|j| i128::from(degree - j)).product();
                    factor * a.pow(degree - k)
                };
                assert_eq!(
                    power.derivative(k as usize),
                    Some(Rational::from_integer(expected))
                );
            }
            power = &power * &x;
        }
    }
    let h = J::variable(Rational::ZERO);
    let one = J::constant(Rational::ONE);
    let q = one.try_div(&(J::constant(Rational::from_integer(2)) - h))?;
    for (k, c) in q.coefficients().iter().enumerate() {
        assert_eq!(*c, Rational::new(1, 2 << k)?);
    }
    Ok(())
}

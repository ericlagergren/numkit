//! Mixed partials, diagonal seeds and the Hessian contract.
use numkit::{ConversionError, Dpd64, DualN, HyperDual as H, Jet, d64, dec};

type Test = Result<(), ConversionError>;

#[test]
fn polynomial_hessian() -> Test {
    let values = [dec!(2 as d64), dec!(3 as d64), -d64::ONE];
    // f = x²y + yz² + xyz, with two distinct cross terms involving y.
    let mut calls = 0;
    let h = H::hessian(&values, |[x, y, z]| {
        calls += 1;
        Ok(x * x * y + y * z * z + x * y * z)
    })?;
    assert_eq!(calls, 6);
    assert_eq!(
        h,
        [
            [dec!(6 as d64), dec!(3 as d64), dec!(3 as d64)],
            [dec!(3 as d64), d64::ZERO, d64::ZERO],
            [dec!(3 as d64), d64::ZERO, dec!(6 as d64)],
        ]
    );
    let [a, b, c] = DualN::variables(values);
    let g = a * a * b + b * c * c + a * b * c;
    for i in 0..3 {
        for j in 0..3 {
            let [x, y, z] = H::variables(values, i, j)?;
            let f = x * x * y + y * z * z + x * y * z;
            assert_eq!(f.value, g.value);
            assert_eq!(f.first, g.gradient[i]);
            assert_eq!(f.second, g.gradient[j]);
            assert_eq!(f.mixed, h[i][j]);
        }
    }
    Ok(())
}

#[test]
fn second_derivative_and_incoming_mixed_term() -> Test {
    let a = Dpd64::ONE + Dpd64::ONE;
    let x = H::variable(a);
    let z = x * x * x;
    let t = Jet::<_, 3>::variable(a);
    assert_eq!(Some(z.mixed), (t * t * t).derivative(2));
    let y = H::new(a, a, -a, Dpd64::ONE);
    // Mixed term in y³ is 3y² y₁₂ + 6y y₁ y₂.
    let slope = a * a + a * a + a * a;
    let curvature = slope;
    assert_eq!(y * y * y, y.chain(z.value, slope, curvature));
    assert_eq!((y * y * y).mixed, Dpd64::try_from(-36)?);
    let mut result = y;
    result += x;
    result -= x;
    result *= x;
    result /= x;
    assert_eq!(result, y);
    assert_eq!([x, y].iter().sum::<H<_>>(), x + y);
    assert_eq!([x, y].iter().product::<H<_>>(), x * y);
    assert_eq!(-(-y), y);
    Ok(())
}

#[test]
fn elementary_chain_rules() -> Test {
    let zero = H::new(d64::ZERO, dec!(2 as d64), dec!(-3 as d64), dec!(5 as d64));
    assert_eq!(zero.try_sin()?, zero);
    assert_eq!(
        zero.try_cos()?,
        H::new(d64::ONE, d64::ZERO, d64::ZERO, dec!(6 as d64))
    );
    let exp = zero.try_exp()?;
    assert_eq!(exp.mixed, -d64::ONE);
    assert_eq!(exp.try_ln()?, zero);
    let four = H::variable(dec!(4 as d64));
    assert_eq!(four.try_sqrt()?.mixed, dec!(-0.03125 as d64));
    assert_eq!(four.try_ln()?.mixed, dec!(-0.0625 as d64));
    assert!(four.is_finite());
    assert!(!H::variable(d64::ZERO).try_sqrt()?.is_finite());
    assert!(!H::new(d64::ONE, d64::ONE, d64::ONE, d64::NAN).is_finite());
    Ok(())
}

#[test]
fn missing_seeds_and_callback_failures() {
    let empty = H::<d64>::hessian(&[], |_| Err(ConversionError::Invalid));
    assert_eq!(empty, Ok([]));
    assert_eq!(
        H::variables([d64::ONE], 0, usize::MAX),
        Err(ConversionError::Range)
    );
    assert_eq!(H::variables([d64::ONE], 1, 0), Err(ConversionError::Range));
    let mut count = 0;
    let result = H::hessian(&[d64::ONE; 3], |[x, _, _]| {
        count += 1;
        if count == 3 {
            Err(ConversionError::DivisionByZero)
        } else {
            Ok(x)
        }
    });
    assert_eq!(count, 3);
    assert_eq!(result, Err(ConversionError::DivisionByZero));
}

#[cfg(feature = "alloc")]
#[test]
fn exact_rational_quotient() -> Test {
    use numkit::Rational as Q;
    // f=x²/y. Its Hessian is (2/y, -2x/y², 2x²/y³).
    for a in -8..=8 {
        for b in (-8..=8i128).filter(|i| *i != 0) {
            let values = [Q::from_integer(a), Q::from_integer(b)];
            let h = H::hessian(&values, |[x, y]| (&x * &x).checked_div(&y))?;
            let [x, y] = values;
            let two = Q::from_integer(2);
            let off = -(&two * &x) / (&y * &y);
            assert_eq!(
                h,
                [
                    [&two / &y, off.clone()],
                    [off, &two * &x * &x / (&y * &y * &y)]
                ]
            );
        }
    }
    let p = H::new(Q::new(5, 9)?, Q::ONE, -Q::ONE, Q::new(7, 3)?);
    let q = H::new(Q::new(-7, 8)?, Q::new(1, 4)?, Q::new(-3, 5)?, Q::new(9, 2)?);
    assert_eq!(p.checked_div(&q)? * &q, p);
    assert_eq!(
        p.checked_div(&H::variable(Q::ZERO)),
        Err(ConversionError::DivisionByZero)
    );
    Ok(())
}

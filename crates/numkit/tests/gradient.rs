//! Forward derivatives with independent coordinates and mixed seed directions.

use numkit::{ConversionError, Dpd64, Dpd128, Dual, DualN, d32, d64, dec};

type Result = core::result::Result<(), ConversionError>;

#[test]
fn gradients_and_jacobian_rows() -> Result {
    let two = dec!(2 as d64);
    let three = dec!(3 as d64);
    let [x, y] = DualN::variables([two, three]);
    assert_eq!(x, DualN::variable(two, 0)?);
    assert_eq!(y, DualN::variable(three, 1)?);
    assert_eq!(
        DualN::<d64, 2>::variable(two, 2),
        Err(ConversionError::Range)
    );
    assert_eq!(
        DualN::<d64, 2>::variable(two, usize::MAX),
        Err(ConversionError::Range)
    );
    let sum = x.checked_add(&y)?;
    let product = x.checked_mul(&y)?;
    let f = product * sum;
    let g = x.checked_div(&sum)?;
    assert_eq!(f.value, dec!(30 as d64));
    assert_eq!(g.value, dec!(0.4 as d64));
    assert_eq!(
        [f.gradient, g.gradient],
        [
            [dec!(21 as d64), dec!(16 as d64)],
            [dec!(0.12 as d64), dec!(-0.08 as d64)],
        ]
    );
    assert_eq!(x.checked_sub(&y)?, x - y);
    assert_eq!([x, y].iter().sum::<DualN<_, 2>>(), sum);
    assert_eq!([x, y].into_iter().product::<DualN<_, 2>>(), product);
    let mut result = -f;
    result += f;
    assert_eq!(result, DualN::constant(d64::ZERO));
    Ok(())
}

#[test]
fn mixed_seeds_apply_the_jacobian() {
    // J times the two input seed rows, with three output directions.
    let x = DualN::new(dec!(2 as d64), [dec!(2 as d64), d64::ONE, d64::ZERO]);
    let y = DualN::new(dec!(3 as d64), [dec!(-3 as d64), dec!(2 as d64), d64::ONE]);
    let f = x * y * (x + y);
    let g = x / (x + y);
    assert_eq!(
        f.gradient,
        [dec!(-6 as d64), dec!(53 as d64), dec!(16 as d64)]
    );
    assert_eq!(
        g.gradient,
        [dec!(0.48 as d64), dec!(-0.04 as d64), dec!(-0.08 as d64)]
    );
}

#[test]
fn empty_and_single_direction() -> Result {
    type Empty = DualN<Dpd64, 0>;
    let x = Empty::constant(Dpd64::ONE);
    assert_eq!(Empty::variables([]), []);
    assert_eq!(Empty::variable(Dpd64::ONE, 0), Err(ConversionError::Range));
    assert_eq!((x + x) / x, Empty::new(Dpd64::ONE + Dpd64::ONE, []));
    assert_eq!(x.try_asin()?, Empty::new(Dpd64::ONE.try_asin()?, []));
    assert_eq!(core::iter::empty::<Empty>().product::<Empty>(), x);
    assert_eq!(
        core::iter::empty::<Empty>().sum::<Empty>(),
        Empty::constant(Dpd64::ZERO)
    );

    let u = Dual::new(Dpd64::ONE, -Dpd64::ONE);
    let v = DualN::from(u);
    assert_eq!(Dual::from(v), u);
    assert_eq!(Dual::from(v.try_sin()? * v), u.try_sin()? * u);
    Ok(())
}

#[test]
fn composite_function_matches_separate_dual_passes() -> Result {
    let one = Dpd128::ONE;
    let zero = Dpd128::ZERO;
    let x = DualN::new(one / (one + one), [one, zero, -one]);
    let y = DualN::new(one + one, [zero, one, one + one]);
    let z = ((x * y).try_sin()? + x.try_exp()?) / (y.try_ln()? + y.try_sqrt()?);
    for ((dx, dy), d) in x.gradient.into_iter().zip(y.gradient).zip(z.gradient) {
        let u = Dual::new(x.value, dx);
        let v = Dual::new(y.value, dy);
        let scalar = ((u * v).try_sin()? + u.try_exp()?) / (v.try_ln()? + v.try_sqrt()?);
        assert_eq!(z.value, scalar.value);
        assert_eq!(d, scalar.derivative);
    }
    Ok(())
}

#[test]
fn elementary_directions_match_dual() -> Result {
    let x = DualN::new(dec!(0.35 as d64), [d64::ONE, -d64::ZERO, dec!(-3 as d64)]);
    macro_rules! compare {
        ($($name:ident),+) => {$({
            let z = x.$name()?;
            for (seed, d) in x.gradient.into_iter().zip(z.gradient) {
                let u = Dual::new(x.value, seed).$name()?;
                assert_eq!(z.value, u.value);
                assert_eq!(d, u.derivative);
                assert_eq!(d.is_sign_negative(), u.derivative.is_sign_negative());
            }
        })+};
    }
    compare!(
        try_sin, try_cos, try_tan, try_asin, try_acos, try_atan, try_exp, try_ln, try_sqrt
    );
    Ok(())
}

#[test]
fn singular_directions_and_invalid_domains() -> Result {
    for (x, invert) in [
        (
            DualN::new(d32::ZERO, [d32::ONE, -d32::ONE, d32::ZERO]).try_sqrt()?,
            false,
        ),
        (
            DualN::new(d32::ZERO, [d32::ONE, -d32::ONE, d32::ZERO]).try_ln()?,
            false,
        ),
        (
            DualN::new(d32::ONE, [d32::ONE, -d32::ONE, d32::ZERO]).try_asin()?,
            false,
        ),
        (
            DualN::new(-d32::ONE, [d32::ONE, -d32::ONE, d32::ZERO]).try_acos()?,
            true,
        ),
    ] {
        let [p, n, zero] = x.gradient;
        assert!(p.is_infinite() && p.is_sign_negative() == invert);
        assert_eq!(n, -p);
        assert!(zero.is_nan());
        assert!(!x.is_finite());
    }
    let z = DualN::new(d32::ONE.next_up(), [d32::ZERO, d32::ONE]);
    for x in [z.try_asin()?, z.try_acos()?, (-z).try_sqrt()?] {
        assert!(x.value.is_nan());
        assert!(x.gradient.iter().all(|d| d.is_nan()));
    }
    Ok(())
}

#[test]
fn checked_arithmetic_includes_every_direction() {
    let x = DualN::new(d32::ONE, [d32::ZERO, d32::MAX]);
    let two = DualN::constant(dec!(2 as d32));
    let half = DualN::constant(dec!(0.5 as d32));
    let zero = DualN::constant(-d32::ZERO);
    assert_eq!(x.checked_add(&x), Err(ConversionError::Range));
    assert_eq!(x.checked_sub(&-x), Err(ConversionError::Range));
    assert_eq!(x.checked_mul(&two), Err(ConversionError::Range));
    assert_eq!(x.checked_div(&half), Err(ConversionError::Range));
    assert_eq!(x.checked_div(&zero), Err(ConversionError::DivisionByZero));
    let overflow = x * two;
    assert!(overflow.value.is_finite());
    assert_eq!(x.checked_mul(&overflow), Err(ConversionError::NonFinite));
    assert_eq!(
        zero.checked_add(&DualN::constant(d32::NAN)),
        Err(ConversionError::NonFinite)
    );
}

#[test]
fn fusion_and_scaling_are_per_direction() -> Result {
    let x = DualN::new(d32::MAX, [d32::MAX, d32::ZERO]);
    let two = dec!(2 as d32);
    let y = DualN::new(two, [-two, d32::ZERO]);
    assert!((x * y).value.is_infinite());
    assert_eq!((x * y).gradient, [d32::ZERO; 2]);

    let x = DualN::new(dec!(1e-100 as d32), [d32::ZERO, d32::ONE]);
    let y = DualN::new(dec!(1e10 as d32), [dec!(1e96 as d32), d32::ZERO]);
    assert_eq!((x / y).gradient, [dec!(-1e-24 as d32), dec!(1e-10 as d32)]);
    let x = DualN::new(dec!(1e96 as d32), [dec!(1e91 as d32), dec!(1e96 as d32)]);
    assert_eq!(
        x.try_atan()?.gradient,
        [d32::MIN_POSITIVE_SUBNORMAL, dec!(1e-96 as d32)]
    );
    Ok(())
}

#[test]
fn sine_beyond_the_reduction_table() -> Result {
    use numkit::Bid256;
    let x = DualN::new(Bid256::parse_exact("1e32841")?, [Bid256::ONE, Bid256::ZERO]);
    #[cfg(not(feature = "apd"))]
    assert_eq!(x.try_sin(), Err(ConversionError::Range));
    #[cfg(feature = "apd")]
    {
        let (sin, cos) = x.value.try_sin_cos()?;
        assert_eq!(x.try_sin()?, DualN::new(sin, [cos, Bid256::ZERO]));
    }
    Ok(())
}

#[cfg(feature = "apr")]
#[test]
fn exact_rational_polynomial_and_quotient() -> Result {
    use numkit::Rational as R;
    let [x, y] = DualN::variables([R::new(1, 3)?, R::new(2, 5)?]);
    let sum = &x + &y;
    // f = x²y + xy², gradient = (2xy+y², x²+2xy).
    let f = &x * &y * &sum;
    assert_eq!(
        f,
        DualN::new(R::new(22, 225)?, [R::new(32, 75)?, R::new(17, 45)?])
    );
    let q = f.checked_div(&sum)?;
    assert_eq!(
        q,
        DualN::new(R::new(2, 15)?, [R::new(2, 5)?, R::new(1, 3)?])
    );
    assert_eq!(&f / &sum, q);
    assert_eq!(
        f.checked_div(&DualN::constant(R::ZERO)),
        Err(ConversionError::DivisionByZero)
    );
    Ok(())
}

#[cfg(feature = "apd")]
#[test]
fn decimal_exponent_gaps() -> core::result::Result<(), Box<dyn std::error::Error>> {
    use numkit::Decimal as D;
    let tiny = "1e-1000000000000".parse::<D>()?;
    let large = "1e1000000000000".parse::<D>()?;
    let x = DualN::new(large.clone(), [large, D::ZERO]);
    assert_eq!(x.try_atan()?.gradient, [tiny.clone(), D::ZERO]);
    let y = DualN::new(tiny, [D::ONE, -D::ONE]);
    assert_eq!(y.try_asin()?.gradient, y.gradient);
    Ok(())
}

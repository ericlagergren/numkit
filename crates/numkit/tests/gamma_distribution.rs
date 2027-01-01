//! Gamma and chi-square density, both probability tails and their inverses.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn reference_values() -> Test {
    let two = Decimal::from(2);
    for row in include_str!("gamma_distribution.txt").lines() {
        let mut fields = row.split_whitespace();
        let [shape, scale, x, density, p, q] =
            [(); 6].map(|_| fields.next().unwrap().parse::<Decimal>().unwrap());
        let mut cx = Context::new(28)?;
        let mut reference = cx;
        assert_eq!(
            cx.gamma_pdf(&x, &shape, &scale),
            reference.round(&density),
            "{row}"
        );
        assert_eq!(
            cx.gamma_cdf(&x, &shape, &scale),
            reference.round(&p),
            "{row}"
        );
        assert_eq!(
            cx.gamma_sf(&x, &shape, &scale),
            reference.round(&q),
            "{row}"
        );
        // Invert supplied high-precision probabilities, not rounded CDF results.
        let expected = reference.round(&x);
        if p < Decimal::ONE {
            assert_eq!(cx.gamma_inv(&p, &shape, &scale), expected, "{row}");
        }
        if q < Decimal::ONE {
            assert_eq!(cx.gamma_isf(&q, &shape, &scale), expected, "{row}");
        }
        if scale == two {
            let df = &shape * &two;
            assert_eq!(cx.chi_square_pdf(&x, &df), reference.round(&density));
            assert_eq!(cx.chi_square_cdf(&x, &df), reference.round(&p));
            assert_eq!(cx.chi_square_sf(&x, &df), reference.round(&q));
            if p < Decimal::ONE {
                assert_eq!(cx.chi_square_inv(&p, &df), expected);
            }
            if q < Decimal::ONE {
                assert_eq!(cx.chi_square_isf(&q, &df), expected);
            }
        }
    }
    Ok(())
}

#[test]
fn support_and_inverse_endpoints() -> Test {
    let mut cx = Context::new(12)?;
    let (z, o, t) = (Decimal::ZERO, Decimal::ONE, Decimal::from(2));
    for x in [-&o, Decimal::NEG_INFINITY] {
        assert_eq!(cx.gamma_pdf(&x, &o, &o), z);
        assert_eq!(cx.gamma_cdf(&x, &o, &o), z);
        assert_eq!(cx.gamma_sf(&x, &o, &o), o);
    }
    assert_eq!(cx.chi_square_pdf(&z, &o), Decimal::INFINITY);
    assert!(cx.clear_status().contains(Status::DIVISION_BY_ZERO));
    assert_eq!(cx.chi_square_pdf(&z, &t), Decimal::new(5, 1));
    assert_eq!(cx.gamma_pdf(&z, &t, &o), z);
    assert_eq!(cx.chi_square_cdf(&Decimal::INFINITY, &t), o);
    assert_eq!(cx.chi_square_sf(&Decimal::INFINITY, &t), z);
    assert_eq!(cx.gamma_inv(&z, &o, &o), z);
    assert_eq!(cx.gamma_isf(&o, &o, &o), z);
    assert_eq!(cx.chi_square_inv(&o, &t), Decimal::INFINITY);
    assert_eq!(cx.chi_square_isf(&z, &t), Decimal::INFINITY);
    assert!(cx.status().contains(Status::DIVISION_BY_ZERO));
    Ok(())
}

#[test]
fn clamped_gamma_and_chi_square_inverse_endpoints() -> Test {
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    let (zero, one, shape, scale, df) = (
        -Decimal::ZERO,
        Decimal::ONE,
        Decimal::new(25, 1),
        Decimal::from(3),
        Decimal::from(5),
    );
    let mut check = |at_zero: &Decimal,
                     at_infinity: &Decimal,
                     inverse: &dyn Fn(&mut Context, &Decimal) -> Decimal| {
        let value = inverse(&mut cx, at_zero);
        assert_eq!(value, Decimal::ZERO);
        assert!(!value.is_sign_negative());
        assert_eq!(value.exponent(), -2);
        assert_eq!(cx.clear_status(), Status::CLAMPED);
        assert_eq!(inverse(&mut cx, at_infinity), Decimal::INFINITY);
        assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    };
    check(&zero, &one, &|cx, p| cx.gamma_p_inv(&shape, p));
    check(&one, &zero, &|cx, q| cx.gamma_q_inv(&shape, q));
    check(&zero, &one, &|cx, p| cx.gamma_inv(p, &shape, &scale));
    check(&one, &zero, &|cx, q| cx.gamma_isf(q, &shape, &scale));
    check(&zero, &one, &|cx, p| cx.chi_square_inv(p, &df));
    check(&one, &zero, &|cx, q| cx.chi_square_isf(q, &df));

    cx.raise(Status::CLAMPED);
    assert_eq!(cx.chi_square_isf(&zero, &df), Decimal::INFINITY);
    assert_eq!(cx.status(), Status::CLAMPED | Status::DIVISION_BY_ZERO);
    Ok(())
}

#[test]
fn limits_and_invalid_parameters() -> Test {
    let mut cx = Context::new(16)?;
    let (z, o, t) = (Decimal::ZERO, Decimal::ONE, Decimal::from(2));
    for bad in [-&o, z, Decimal::INFINITY] {
        assert!(cx.gamma_pdf(&o, &o, &bad).is_nan());
        assert!(cx.clear_status().contains(Status::INVALID_OPERATION));
        assert!(cx.gamma_sf(&o, &bad, &t).is_nan());
        assert!(cx.chi_square_cdf(&o, &bad).is_nan());
    }
    assert!(cx.gamma_inv(&t, &o, &o).is_nan());
    assert!(cx.chi_square_isf(&-&o, &o).is_nan());
    assert!(cx.clear_status().contains(Status::INVALID_OPERATION));
    let mut large = Context::new(465)?;
    assert_eq!(large.gamma_pdf(&o, &t, &o), large.exp(&-&o));
    assert_eq!(large.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(large.chi_square_inv(&Decimal::ZERO, &t), Decimal::ZERO);
    let mut exact = Context::UNLIMITED;
    assert!(exact.chi_square_sf(&o, &t).is_nan());
    assert!(exact.status().contains(Status::INSUFFICIENT_STORAGE));
    Ok(())
}

#[test]
fn rounded_one_and_tiny_survival() -> Test {
    let x = Decimal::from(4000);
    let df = Decimal::from(2);
    let mut cx = Context::new(12)?.with_rounding(Rounding::Floor);
    assert_eq!(
        cx.chi_square_cdf(&x, &df),
        Decimal::new(999_999_999_999, 12)
    );
    let q = cx.chi_square_sf(&x, &df);
    assert!(q > Decimal::ZERO && q.adjusted() < -800);
    assert!(cx.status().contains(Status::INEXACT));
    assert_eq!(cx.rounding, Rounding::Floor);
    Ok(())
}

#[test]
fn tiny_exponential_tail_direction_survives_scaling() -> Test {
    let p = Decimal::new(1, 200);
    let (one, two) = (Decimal::ONE, Decimal::from(2));
    let mut cx = Context::new(8)?.with_rounding(Rounding::Floor);
    let twice = Decimal::new(2, 200);
    // 1 - exp(-p) is just below p. Its inverse is just above p.
    assert_eq!(cx.gamma_cdf(&p, &one, &one), cx.next_minus(&p));
    assert_eq!(cx.chi_square_cdf(&twice, &two), cx.next_minus(&p));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    cx.rounding = Rounding::Ceiling;
    assert_eq!(cx.gamma_inv(&p, &one, &one), cx.next_plus(&p));
    assert_eq!(cx.chi_square_inv(&p, &two), cx.next_plus(&twice));
    let q: Decimal = format!("0.{}", "9".repeat(200)).parse()?;
    assert_eq!(cx.chi_square_isf(&q, &two), cx.next_plus(&twice));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn tiny_scaled_quantiles_resolve_open_rounding_cells() -> Test {
    let p: Decimal = "1e-10000000000000000".parse()?;
    let scaled_p: Decimal = "2e-10000000000000000".parse()?;
    let squared_lead: Decimal = format!("{}e-20000000000000", 1u128 << 119).parse()?;
    let cancelling_scale = Decimal::from(numkit::BigUint::from(5u8).pow(60));
    let scaled_lead: Decimal = "1e-9999999999940".parse()?;
    let one = Decimal::ONE;
    let two = Decimal::from(2);
    for mode in [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::HalfFloor,
        Rounding::HalfCeiling,
        Rounding::Down,
        Rounding::Up,
        Rounding::Floor,
        Rounding::Ceiling,
        Rounding::ZeroFiveUp,
    ] {
        let mut cx = Context::new(8)?.with_rounding(mode);
        for (p, shape, scale, lead) in [
            (&p, &one, &two, &scaled_p),
            (&squared_lead, &two, &cancelling_scale, &scaled_lead),
        ] {
            let expected = if matches!(
                mode,
                Rounding::Ceiling | Rounding::Up | Rounding::ZeroFiveUp
            ) {
                cx.next_plus(lead)
            } else {
                lead.clone()
            };
            cx.raise(Status::DIVISION_BY_ZERO);
            let result = cx.gamma_inv(p, shape, scale);
            assert_eq!(result, expected, "{mode:?} for shape {shape}");
            assert_eq!(result.exponent(), lead.exponent() - 7);
            assert_eq!(
                cx.clear_status(),
                Status::DIVISION_BY_ZERO | Status::INEXACT | Status::ROUNDED
            );
        }
    }
    Ok(())
}

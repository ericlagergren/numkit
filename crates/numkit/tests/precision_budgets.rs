//! Requested precision, exponent expansion and math work are independent.
#![cfg(feature = "alloc")]

use numkit::{
    Ball, Complex, Context, ConversionError::Range, Decimal, Interval, MAX_PRECISION, Rational,
    Round, Rounding, Status, Term,
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn coefficient_and_series_above_default_width() -> Test {
    let mut wide = Context::new(MAX_PRECISION + 1)?;
    let tail = "1e-10000000".parse::<Decimal>()?;
    let expected = wide.add(&Decimal::ONE, &tail);
    assert_eq!(expected.precision(), MAX_PRECISION + 1);
    assert_eq!(&expected + Decimal::ZERO, expected);
    assert_eq!(expected.checked_div_exact(&Decimal::ONE)?, expected);
    let got = wide.wallis([
        Term {
            a: Decimal::ZERO,
            b: Decimal::ONE,
        },
        Term {
            a: tail,
            b: Decimal::ONE,
        },
    ]);
    assert_eq!(got.as_ref(), Some(&expected));
    assert_eq!(wide.status(), Status::EMPTY);
    let padded = Decimal::ONE.try_quantize(10_000_000, Rounding::HalfEven)?;
    assert_eq!(padded.precision(), MAX_PRECISION + 1);
    assert_eq!(padded, Decimal::ONE);
    Ok(())
}

#[test]
fn subnormal_round_trip() -> Test {
    for precision in [MAX_PRECISION + 2, Context::MAX_PRECISION] {
        let mut cx = Context::new(precision)?;
        let x = cx.parse(&format!("1e{}", cx.etiny()));
        assert_eq!(cx.status(), Status::SUBNORMAL);
        assert_eq!(x.exponent(), cx.etiny());
        assert_eq!(x.to_string().parse::<Decimal>()?, x);
        assert_eq!(
            Decimal::from_parts(false, x.coefficient(), x.exponent())?,
            x
        );
        #[cfg(feature = "serde")]
        assert_eq!(
            postcard::from_bytes::<Decimal>(&postcard::to_allocvec(&x)?)?,
            x
        );
    }
    Ok(())
}

#[test]
fn exact_and_sparse_work() -> Test {
    let mut cx = Context::UNLIMITED.with_work_limit(3);
    let high = "1e4".parse::<Decimal>()?;
    assert!(cx.add(&high, &Decimal::ONE).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(cx.mean(&[high.clone(), Decimal::from(2)]), Err(Range));
    assert_eq!(
        cx.mean(&[high.clone(), -&high, Decimal::from(3)])?,
        Decimal::ONE
    );
    assert!(cx.powi(&Decimal::from(3), 8).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(
        cx.with_work_limit(4).powi(&Decimal::from(3), 8),
        Decimal::from(6561)
    );
    assert!(cx.powi(&"1.0".parse::<Decimal>()?, 4).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut cx = cx.with_work_limit(5);
    assert_eq!(cx.add(&high, &Decimal::ONE), Decimal::from(10001));
    assert_eq!(cx.mean(&[high, Decimal::from(2)])?, Decimal::from(5001));
    let x = "1e10000001".parse::<Decimal>()?;
    assert_eq!(&x % Decimal::from(3), Decimal::ONE);
    let mut finite = Context::DEFAULT;
    assert!(finite.rem(&x, &Decimal::from(3)).is_nan());
    assert!(finite.status().contains(Status::DIVISION_IMPOSSIBLE));
    Ok(())
}

#[test]
fn allocation_budgets() -> Test {
    let x = "1e4".parse::<Decimal>()?;
    let y = "1e-4".parse::<Decimal>()?;
    assert_eq!(x.to_bigint_with_limit(3), Err(Range));
    assert_eq!(x.to_bigint_with_limit(4)?, 10000.into());
    assert_eq!(y.to_ratio_with_limit(3), Err(Range));
    assert_eq!(y.to_ratio_with_limit(4)?, (1.into(), 10000u32.into()));
    assert_eq!(y.to_rational_with_limit(3), Err(Range));
    assert_eq!(y.to_rational_with_limit(4)?, Rational::new(1, 10000)?);
    assert_eq!(
        Rational::ONE.to_decimal_scale_with_limit(4, Rounding::Up, 4),
        Err(Range)
    );
    assert_eq!(
        Rational::ONE
            .to_decimal_scale_with_limit(4, Rounding::Up, 5)?
            .0
            .scale(),
        4
    );
    assert_eq!(
        Rational::ZERO
            .to_decimal_scale(10_000_001, Rounding::Up)?
            .0
            .scale(),
        10_000_001
    );
    assert_eq!(
        Rational::from_integer(2).checked_powi_with_limit(10, 1),
        Err(Range)
    );
    assert_eq!(
        Rational::from_integer(2).checked_powi_with_limit(10, 10)?,
        Rational::from_integer(1024)
    );
    assert_eq!(
        Rational::new(1, 3)?.to_repeating_decimal(usize::MAX)?,
        "0.(3)"
    );
    let mut buf = [b'x'; 5];
    let v = "-9.99".parse::<Decimal>()?;
    assert_eq!(
        v.write_fixed(1, Rounding::HalfEven, &mut buf[..4]),
        Err(Range)
    );
    assert_eq!(buf, [b'x'; 5]);
    assert_eq!(v.write_fixed(1, Rounding::HalfEven, &mut buf)?, "-10.0");
    Ok(())
}

#[test]
fn root_and_half_turn_shortcuts() -> Test {
    let mut cx = Context::new(MAX_PRECISION + 1)?;
    assert_eq!(cx.cbrt(&Decimal::from(8)), Decimal::from(2));
    assert_eq!(
        cx.hypot3(&Decimal::from(12), &Decimal::from(4), &Decimal::from(3)),
        Decimal::from(13)
    );
    assert_eq!(cx.status(), Status::EMPTY);
    let mut cx = Context::DEFAULT;
    for (s, want) in [("0.5", 1), ("1.5", -1), ("-1.5", 1)] {
        let half = format!("{s}{}", "0".repeat(99_900)).parse::<Decimal>()?;
        assert_eq!(cx.sin_pi(&half), Decimal::from(want));
        assert!(cx.cos_pi(&half).is_zero());
    }
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn math_guards_count_towards_the_budget() -> Test {
    let mut cx = Context::new(80)?.with_work_limit(111);
    assert!(cx.pi().is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut cx = cx.with_work_limit(112);
    assert_eq!(cx.pi().precision(), 80);
    assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    let mut root = Context::new(8)?.with_work_limit(9);
    assert!(root.nth_root(&Decimal::from(2), 4).is_nan());
    assert_eq!(root.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(
        root.with_work_limit(40)
            .nth_root(&Decimal::from(2), 4)
            .precision(),
        8
    );
    assert_eq!(
        root.with_work_limit(1025).nth_root(&Decimal::ONE, 1025),
        Decimal::ONE
    );
    let mut cx = Context::new(4097)?.with_work_limit(4200);
    let gamma = cx.gamma(&Decimal::new(5, 1));
    assert_eq!(gamma.precision(), 4097);
    assert!(gamma.to_string().starts_with("1.772453850905516"));
    let mut cx = Context::DEFAULT;
    let padded = format!("1.{}e1024", "0".repeat(101_026)).parse::<Decimal>()?;
    assert_eq!(cx.sin(&padded), cx.sin(&"1e1024".parse::<Decimal>()?));
    Ok(())
}

#[test]
fn complex_functions_keep_the_callers_budget() -> Test {
    let z = Complex::new(Decimal::from(2), Decimal::ONE);
    let want = z.ln_with(&mut Context::new(60)?)?;
    let mut cx = Context::new(60)?.with_work_limit(100);
    assert_eq!(z.ln_with(&mut cx), Err(Range));
    assert!(cx.clear_status().contains(Status::INSUFFICIENT_STORAGE));
    let mut cx = cx.with_work_limit(400);
    assert_eq!(z.ln_with(&mut cx)?, want);
    let far = Complex::<Decimal>::new("1e50".parse()?, "1e-50".parse()?);
    let mut cx = Context::new(16)?.with_work_limit(199);
    assert_eq!(far.abs_with(&mut cx), Err(Range));
    let mut cx = Context::new(16)?.with_work_limit(200);
    assert_eq!(far.abs_with(&mut cx)?, "1e50".parse()?);
    Ok(())
}

#[test]
fn fused_destination_keeps_the_callers_budget() -> Test {
    let x = "123456789012345678901234567890123456789e100".parse::<Decimal>()?;
    let z = Decimal::from(-7);
    let mut out = Decimal::ZERO;
    let mut cx = Context::UNLIMITED.with_work_limit(50);
    assert!(cx.fma_into(&mut out, &x, &x, &z).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(cx.fma(&x, &x, &z).is_nan());
    let mut cx = Context::UNLIMITED;
    let want = cx.fma(&x, &x, &z);
    let mut cx = cx.with_work_limit(400);
    assert_eq!(cx.fma_into(&mut out, &x, &x, &z), &want);
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn interval_powers_of_ten_keep_the_callers_budget() -> Test {
    let half = Interval::new(Decimal::new(5, 1), Decimal::new(5, 1))?;
    let want = half.exp10_with(&mut Context::new(60)?)?;
    let mut cx = Context::new(60)?.with_work_limit(70);
    assert_eq!(half.exp10_with(&mut cx), Err(Range));
    assert!(cx.clear_status().contains(Status::INSUFFICIENT_STORAGE));
    let mut cx = cx.with_work_limit(400);
    assert_eq!(half.exp10_with(&mut cx)?, want);
    Ok(())
}

#[test]
#[ignore = "multi-million-digit arithmetic, run in release mode"]
fn wide_complex_powers_and_balls_keep_every_digit() -> Test {
    let mut cx = Context::new(MAX_PRECISION + 100)?;
    let third = Complex::new(Decimal::from(3), Decimal::ZERO).powi_with(-3, &mut cx)?;
    assert_eq!(third.re, cx.div(&Decimal::ONE, &Decimal::from(27)));
    let seven = Ball::new(Decimal::from(7), Decimal::ZERO)?;
    let x = Ball::new(Decimal::ONE, Decimal::ZERO)?.div_direct(&seven, &mut cx)?;
    assert!(x.radius().adjusted() < -(MAX_PRECISION as i64) - 99);
    let mut cx = Context::new(100_010)?.with_work_limit(110_000);
    let z = Complex::new(Decimal::from(2), Decimal::ONE);
    assert_eq!(z.ln_with(&mut cx)?.re.precision(), 100_010);
    Ok(())
}

#[test]
#[ignore = "multi-million-digit arithmetic, run in release mode"]
fn large_workspaces() -> Test {
    let mut cx = Context::DEFAULT.with_work_limit(1_572_865);
    assert!(cx.sin(&"1e1572865".parse::<Decimal>()?).is_finite());
    let mut cx = Context::UNLIMITED;
    assert_eq!(
        cx.powi(&Decimal::from(2), 10_000_001).precision(),
        3_010_301
    );
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn single_place_constants_report_insufficient_storage() -> Test {
    let mut cx = Context::new(1)?.with_work_limit(1);
    assert!(cx.euler_gamma().is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(cx.apery().is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn unit_exponents_respect_the_power_estimate() -> Test {
    for x in [Rational::from_integer(1024), Rational::new(1, 1024)?] {
        for k in [1, -1] {
            assert_eq!(x.checked_powi_with_limit(k, 1), Err(Range));
            assert_eq!(x.checked_powi_with_limit(k, 4)?, x.checked_powi(k)?);
        }
    }
    Ok(())
}

#[test]
fn near_one_power_needs_the_full_logarithm_guard() -> Test {
    let x: Decimal = format!("1.{}1", "0".repeat(99)).parse()?;
    let mut cx = Context::new(16)?.with_work_limit(48);
    let y = Decimal::new(1, -100);
    assert!(cx.pow(&x, &y).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(
        cx.with_work_limit(256).pow(&x, &y).to_string(),
        "2.718281828459045"
    );
    Ok(())
}

#[test]
fn padded_square_does_not_claim_inexactness() -> Test {
    let x: Decimal = format!("2.{}", "0".repeat(100)).parse()?;
    let mut cx = Context::new(16)?.with_work_limit(48);
    let square = cx.powi(&x, 2);
    assert!(!cx.status().contains(Status::INEXACT));
    if square.is_nan() {
        assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    } else {
        assert_eq!(square, Decimal::from(4));
        assert_eq!(cx.status(), Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn pi_budget_trap_is_distinct_from_invalid_input() -> Test {
    let mut cx = Context::new(99_969)?.with_traps(Status::INSUFFICIENT_STORAGE);
    cx.raise(Status::INEXACT);
    for _ in 0..2 {
        assert_eq!(cx.checked(|c| c.pi()), Err(Status::INSUFFICIENT_STORAGE));
        assert_eq!(cx.status(), Status::INEXACT | Status::INSUFFICIENT_STORAGE);
    }
    #[cfg(target_pointer_width = "64")]
    {
        let mut huge = Context::new(1_000_000_000_000)?;
        assert!(huge.pi().is_nan());
        assert_eq!(huge.status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn decimal_contract_grid() -> Test {
    for digits in [1, 2, 16, 34, 38, 39, 70, 71, 128, 256] {
        for sign in ["", "-"] {
            for exp in [-384, -1, 0, 384] {
                let s = format!("{sign}{}e{exp}", "9".repeat(digits));
                let x = Decimal::parse_with_limits(&s, s.len(), digits, 384)?;
                assert_eq!(
                    Decimal::parse_with_limits(&s, s.len() - 1, digits, 384),
                    Err(Range)
                );
                assert_eq!(
                    Decimal::parse_with_limits(&s, s.len(), digits - 1, 384),
                    Err(Range)
                );
                if exp != 0 {
                    assert_eq!(
                        Decimal::parse_with_limits(&s, s.len(), digits, 0),
                        Err(Range)
                    );
                }
                let y: Decimal = x.to_string().parse()?;
                assert!(x.total_cmp(&y).is_eq());
                let mut exact = Context::UNLIMITED;
                assert!(exact.sub(&x, &x).is_zero());
                assert_eq!(exact.mul(&x, &Decimal::ONE), x);
                assert_eq!(exact.status(), Status::EMPTY);
            }
        }
    }
    for mode in [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::HalfCeiling,
        Rounding::HalfFloor,
        Rounding::Down,
        Rounding::Up,
        Rounding::Floor,
        Rounding::Ceiling,
        Rounding::ZeroFiveUp,
    ] {
        let mut cx = Context::new(2)?.with_rounding(mode);
        let mut last = cx.round(&Decimal::new(-1101, 3));
        for n in -1100..=1100 {
            let x = Decimal::new(n, 3);
            let next = cx.round(&x);
            assert!(last <= next, "{mode:?} at {x}");
            last = next;
        }
    }
    Ok(())
}

#[test]
fn real_root_bounds_contain_exact_input_after_squaring() -> Test {
    use numkit::real::DecimalReal;
    for n in 1..=64 {
        let root = DecimalReal::from(n).sqrt();
        let x = Decimal::from(n);
        for places in [1, 4, 16] {
            let bounds = root.enclose(places)?;
            let (lo, hi) = bounds.as_bounds();
            assert!(*lo >= Decimal::ZERO && lo * lo <= x && x <= hi * hi);
            assert!(hi - lo <= Decimal::new(1, places as i32));
        }
    }
    Ok(())
}

#[test]
fn short_decimal_syntax() {
    // Every valid UTF-8 string through two bytes. No such literal can
    // exceed two digits or the exponent bound below.
    for word in 0..=u16::MAX {
        let bytes = word.to_be_bytes();
        let shortest = if word == 0 {
            0
        } else if word <= 255 {
            1
        } else {
            2
        };
        for n in shortest..=2 {
            let Ok(s) = core::str::from_utf8(&bytes[2 - n..]) else {
                continue;
            };
            let limited = Decimal::parse_with_limits(s, n, 2, 100);
            match s.parse::<Decimal>() {
                Ok(x) => assert!(limited.is_ok_and(|v| v.total_cmp(&x).is_eq()), "{s:?}"),
                Err(_) => assert_eq!(limited, Err(numkit::ConversionError::Invalid), "{s:?}"),
            }
            if n > 0 {
                assert_eq!(Decimal::parse_with_limits(s, n - 1, 2, 100), Err(Range));
            }
        }
    }
}

#[test]
#[ignore = "requires PI_VECTOR from tools/pi_budget.py"]
fn pi_above_default_budget() -> Test {
    let reference = std::fs::read_to_string(std::env::var("PI_VECTOR")?)?;
    let mut cx = Context::new(99_969)?.with_work_limit(100_001);
    let pi = cx.pi();
    assert_eq!(pi.precision(), 99_969);
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    let actual = pi.to_string();
    assert_eq!(actual.len(), reference.trim_end().len());
    assert_eq!(
        actual
            .bytes()
            .zip(reference.bytes())
            .position(|(a, b)| a != b),
        None,
        "first differing byte"
    );
    Ok(())
}

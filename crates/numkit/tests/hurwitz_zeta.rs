//! Real Hurwitz zeta with independent Arb enclosures.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, MAX_EXPONENT, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Up,
    Rounding::Down,
    Rounding::Ceiling,
    Rounding::Floor,
    Rounding::ZeroFiveUp,
];

#[test]
fn independent_arb_bounds() -> Test {
    let mut count = 0;
    for line in include_str!("hurwitz_zeta.txt").lines() {
        let [s, a, lo, hi]: [Decimal; 4] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "invalid fixture")?;
        let modes = if s.is_integer() {
            &MODES[..]
        } else {
            &[Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling]
        };
        for &mode in modes {
            let p = if s == Decimal::new(15, 1) || s == Decimal::from(64) {
                96
            } else {
                34
            };
            let mut c = Context::new(p)?.with_rounding(mode);
            let mut oracle = c;
            let expected = oracle.round(&lo);
            assert!(expected.total_cmp(&oracle.round(&hi)).is_eq());
            let got = c.hurwitz_zeta(&s, &a);
            assert!(
                got.total_cmp(&expected).is_eq(),
                "ζ({s},{a}) {mode:?} got {got} expected {expected} {:?}",
                c.status()
            );
            assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
            count += 1;
        }
    }
    assert_eq!(count, 106);
    Ok(())
}

#[test]
fn special_values_and_limits() -> Test {
    let one = Decimal::ONE;
    let mut c = Context::UNLIMITED;
    let half = Decimal::new(5, 1);
    for zero in [Decimal::ZERO, -Decimal::ZERO] {
        assert_eq!(c.hurwitz_zeta(&zero, &half), Decimal::ZERO);
        assert_eq!(c.hurwitz_zeta(&zero, &one), -&half);
    }
    assert_eq!(
        c.hurwitz_zeta(&one, &"-NaN3".parse::<Decimal>()?)
            .to_string(),
        "-NaN3"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(c.hurwitz_zeta(&one, &half), Decimal::INFINITY);
    assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
    for (s, a) in [
        (-&one, one.clone()),
        (one.clone(), Decimal::ZERO),
        (half.clone(), -&half),
        (half.clone(), Decimal::INFINITY),
        (Decimal::INFINITY, one.clone()),
        ("sNaN3".parse()?, one.clone()),
    ] {
        assert!(c.hurwitz_zeta(&s, &a).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    for mut c in [Context::UNLIMITED, Context::new(97)?] {
        let y = c.hurwitz_zeta(&half, &one);
        if numkit::FloatContext::is_unlimited(&c) {
            assert!(y.is_nan());
            assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        } else {
            assert!(y.is_finite() && y.precision() == 97);
            assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    let mut c = Context::new(20)?;
    // Rounded from independent 50-place Arb enclosures, except for
    // the two limiting values, which follow from strict tail bounds.
    for (s, a, expected) in [
        ("64.01", "1", "1.0000000000000000001"),
        ("150", "2", "7.0064923216240853546e-46"),
        ("1e-1001", "1", "-0.5"),
        ("1e1001", "1", "1"),
        ("0.5", "1e1001", "-6.3245553203367586640e500"),
        ("0.5", "1e-1001", "3.1622776601683793320e500"),
    ] {
        assert_eq!(
            c.hurwitz_zeta(&s.parse::<Decimal>()?, &a.parse::<Decimal>()?),
            expected.parse::<Decimal>()?,
            "{s}, {a}"
        );
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    c.rounding = Rounding::Ceiling;
    assert_eq!(
        c.hurwitz_zeta(&"1e1001".parse::<Decimal>()?, &one),
        c.next_plus(&one)
    );
    Ok(())
}

#[test]
fn extreme_shifts_and_rounding() -> Test {
    let mut c = Context::new(21)?;
    let s = Decimal::from(2);
    for (shift, leading) in [
        ("1e-1000", "1e2000"),
        ("1e1000", "1e-1000"),
        ("1e-1001", "1e2002"),
        ("1e1001", "1e-1001"),
    ] {
        let a: Decimal = shift.parse()?;
        let y: Decimal = leading.parse()?;
        c.rounding = Rounding::Floor;
        assert_eq!(c.hurwitz_zeta(&s, &a), y);
        c.rounding = Rounding::Ceiling;
        assert_eq!(c.hurwitz_zeta(&s, &a), c.next_plus(&y));
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    let mut narrow = c.with_exponents(-4, 4)?.with_traps(Status::INEXACT);
    narrow.raise(Status::DIVISION_BY_ZERO);
    assert_eq!(
        narrow.hurwitz_zeta(&s, &"1e-1000".parse::<Decimal>()?),
        Decimal::INFINITY
    );
    assert_eq!(narrow.check(), Err(Status::INEXACT));
    assert!(
        narrow
            .clear_status()
            .contains(Status::DIVISION_BY_ZERO | Status::OVERFLOW)
    );
    assert_eq!(
        narrow.hurwitz_zeta(&s, &"1e1000".parse::<Decimal>()?),
        narrow.next_plus(&Decimal::ZERO)
    );
    assert!(
        narrow
            .status()
            .contains(Status::SUBNORMAL | Status::UNDERFLOW)
    );
    Ok(())
}

#[test]
fn extreme_integrals_and_positive_underflow() -> Test {
    let large_shift: Decimal = format!("1e{MAX_EXPONENT}").parse()?;
    // At a = 10^MAX_EXPONENT, 1/a < ζ(2,a) < 1/a + 1/a².
    // The proxy is also above 1/a and below the first rounding midpoint.
    let near_integral: Decimal = format!("1.000000000000000000000001e-{MAX_EXPONENT}").parse()?;
    // For s = 3/2, the integral is 2√10 × 10^(-(MAX_EXPONENT+1)/2).
    // Squaring bounds 2√10, and a^(-3/2) bounds the sum's excess.
    let exponent = (MAX_EXPONENT + 1) / 2;
    let half_lo: Decimal = format!("6.32455532033675866399778708886e-{exponent}").parse()?;
    let half_hi: Decimal = format!("6.32455532033675866399778708887e-{exponent}").parse()?;
    let a = Decimal::new(1, -17);
    for mode in MODES {
        let mut c = Context::new(21)?.with_rounding(mode);
        let mut oracle = c;
        let expected = oracle.round(&half_lo);
        assert!(expected.total_cmp(&oracle.round(&half_hi)).is_eq());
        let actual = c.hurwitz_zeta(&Decimal::new(15, 1), &large_shift);
        assert!(
            actual.total_cmp(&expected).is_eq(),
            "ζ(1.5,{large_shift}) {mode:?}: got {actual}, expected {expected}"
        );
        assert_eq!(c.clear_status(), oracle.status());
        let tiny: Decimal = format!("1e{}", c.etiny() - 2).parse()?;
        let subnormal: Decimal = format!("2.22e{}", c.etiny()).parse()?;
        // ζ(3,a) < 1/a². For s = 10²⁰, ζ(s,2) < 2^(1−s), and
        // 2^4 > 10. At s = 6e16 and a = 1e17 the integral comparison
        // gives ζ(s,a) < 3 × 10^(-1020000000000000000).
        // At s = 58823529411764707 and a = 1e17, a^(-s) is one unit
        // at Etiny. The integral and half the first power give a lower
        // bound of over 2.19 units. The B2 remainder adds less than
        // s/(12a) units, keeping the upper bound below 2.25 units.
        for (order, shift, proxy) in [
            (Decimal::from(2), &large_shift, &near_integral),
            (Decimal::from(3), &large_shift, &tiny),
            (Decimal::new(1, -20), &Decimal::from(2), &tiny),
            (Decimal::new(6, -16), &a, &tiny),
            (Decimal::from(58_823_529_411_764_707u64), &a, &subnormal),
        ] {
            let mut oracle = c;
            let expected = oracle.round(proxy);
            let actual = c.hurwitz_zeta(&order, shift);
            assert!(
                actual.total_cmp(&expected).is_eq(),
                "ζ({order},{shift}) {mode:?}: got {actual}, expected {expected}"
            );
            assert_eq!(c.clear_status(), oracle.status());
        }
    }
    Ok(())
}

#[test]
fn extreme_orders_near_zero_at_half_shift() -> Test {
    let half = Decimal::new(5, 1);
    for (exponent, p) in [
        (1_000_000_000, 21),
        (MAX_EXPONENT, 21),
        (MAX_EXPONENT, 1),
        (MAX_EXPONENT + 100_000_001, 21),
    ] {
        let order: Decimal = format!("1e-{exponent}").parse()?;
        // ζ(s,1/2) = (2^s−1) ζ(s,1), with −1/2−2s < ζ(s,1) < −1/2.
        // Set x = s ln 2 and use x < exp(x)−1 < x/(1−x) to put
        // ζ(s,1/2)/s within 4s of −ln 2/2. Bound ln 2/2 by the
        // first 40 terms of Σ 3^(-2k−1)/(2k+1) and its geometric tail.
        let lo: Decimal = format!("-0.346573590279972654708616060730e-{exponent}").parse()?;
        let hi: Decimal = format!("-0.346573590279972654708616060728e-{exponent}").parse()?;
        for mode in MODES {
            let mut c = Context::new(p)?.with_rounding(mode);
            let mut oracle = c;
            let expected = oracle.round(&lo);
            assert!(expected.total_cmp(&oracle.round(&hi)).is_eq());
            let actual = c.hurwitz_zeta(&order, &half);
            assert!(
                actual.total_cmp(&expected).is_eq(),
                "ζ({order},1/2) {mode:?}: got {actual}, expected {expected}"
            );
            assert_eq!(c.status(), oracle.status());
        }
    }
    Ok(())
}

#[test]
fn extreme_orders_and_shifts_at_rounding_boundaries() -> Test {
    for mode in MODES {
        let mut c = Context::new(21)?.with_rounding(mode);
        // The first three inputs have exact first powers. The rest of
        // the sum is below 2·10^-250 times the first power by integral
        // comparison at a+1, (1+1/a)^a >= 2 and s/a >= 1000.
        for (order, shift, proxy) in [
            ("1e12", "10", "1.000000000000000000000001e-1000000000000"),
            ("1e12", "1e9", "1.000000000000000000000001e-9000000000000"),
            (
                "1000000000.5",
                "100",
                "1.000000000000000000000001e-2000000001",
            ),
            // At a = 10^1000000000 the integral for s = 3/2 is exact.
            // The excess is positive and less than a^(-3/2).
            (
                "1.5",
                "1e1000000000",
                "2.000000000000000000000001e-500000000",
            ),
            // ζ(1/2,a)−a^(-1/2) = ζ(1/2,1+a) is negative and has
            // magnitude below 3 by Euler–Maclaurin with its B2 remainder.
            (
                "0.5",
                "1e-1000000000",
                "0.999999999999999999999999e500000000",
            ),
            // At a = 1e9+1/2, the value at s=0 is -1e9. The change in
            // the Euler–Maclaurin integral is between 9as and 60as
            // (use 18 < ln(a) < 30 and x-x²/2 < 1-exp(-x) < x).
            // The endpoint change lies between -15s and 0 and the
            // positive remainder is below s/(12a).
            (
                "1e-1000000000",
                "1000000000.5",
                "-999999999.999999999999999",
            ),
            // For a = s here, ζ(s,1+a) lies between -1/2−4s and -1/2.
            // Use the near-zero bound at a=1 and |∂ζ/∂a| < 1+s on
            // [1,1+a]. The first power exceeds 1 by between
            // s ln(1/a) and 2s ln(1/a), so the sum is just above 1/2.
            (
                "1e-1000000000",
                "1e-1000000000",
                "0.500000000000000000000001",
            ),
            // At a = 10^Emax, a^(-s) < 1−s since s ln a > −ln(1−s).
            // This gives ζ(s,a) > −a. The same Euler–Maclaurin bounds
            // with ln a < 3e18 give ζ(s,a) < −a + 6e18 as + 1.
            (
                "1e-1000000000",
                "1e999999999999999999",
                "-0.999999999999999999999999e999999999999999999",
            ),
        ] {
            let mut oracle = c;
            let expected = oracle.round(&proxy.parse::<Decimal>()?);
            let actual = c.hurwitz_zeta(&order.parse::<Decimal>()?, &shift.parse::<Decimal>()?);
            assert!(
                actual.total_cmp(&expected).is_eq(),
                "ζ({order},{shift}) {mode:?}: got {actual}, expected {expected}"
            );
            assert_eq!(c.clear_status(), oracle.status());
        }
    }
    Ok(())
}

#[test]
#[cfg(target_pointer_width = "64")]
fn limiting_values_check_work_before_rounding() -> Test {
    let mut c = Context::new(Context::MAX_PRECISION)?;
    for order in ["1e20", "1e-999999999999999999"] {
        assert!(
            c.hurwitz_zeta(&order.parse::<Decimal>()?, &Decimal::ONE)
                .is_nan()
        );
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn pi_identity_and_shift_recurrence() -> Test {
    let half = Decimal::new(5, 1);
    let mut c = Context::new(96)?;
    let mut work = Context::new(180)?;
    let pi = work.frac_pi_2();
    let square = work.mul(&pi, &pi);
    assert_eq!(
        c.hurwitz_zeta(&Decimal::from(2), &half),
        c.mul(&square, &Decimal::from(2))
    );
    // ζ(1/2,1/4) − ζ(1/2,5/4) = 2.
    let s = half;
    let mut work = Context::new(52)?;
    let a = work.hurwitz_zeta(&s, &Decimal::new(25, 2));
    let b = work.hurwitz_zeta(&s, &Decimal::new(125, 2));
    assert_eq!(Context::new(45)?.sub(&a, &b), Decimal::from(2));
    Ok(())
}

#[test]
fn refines_past_256_places_for_a_near_power_of_ten() -> Test {
    // The first summand is just below 10^800. Its tiny displacement
    // cannot be resolved at 256 places, even though nearest is clear.
    let shift: Decimal = format!("1.{}1e-400", "0".repeat(299)).parse()?;
    for mode in [Rounding::HalfEven, Rounding::Floor] {
        let mut c = Context::new(34)?.with_rounding(mode);
        let top = Decimal::new(1, -800);
        let want = if mode == Rounding::Floor {
            c.next_minus(&top)
        } else {
            top
        };
        assert_eq!(c.hurwitz_zeta(&Decimal::from(2), &shift), want);
        assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn directed_rounding_with_exact_fractional_leading_terms() -> Test {
    // The leading power is exact in each row. For s > 1 the tail
    // is strictly positive and less than 2 by comparison with the
    // sum at unit shift. For s = 1/4 the tail at shift 1+a is
    // between -3 and -1/2 by the B2 Euler–Maclaurin bound.
    for (order, shift, proxy) in [
        ("3.5", "1e-400", "1.000000000000000000000001e1400"),
        ("2.2", "1e-400", "1.000000000000000000000001e880"),
        ("0.25", "1e-400", "0.999999999999999999999999e100"),
    ] {
        let s: Decimal = order.parse()?;
        let a: Decimal = shift.parse()?;
        let proxy: Decimal = proxy.parse()?;
        for mode in [Rounding::Floor, Rounding::Ceiling, Rounding::HalfEven] {
            let mut c = Context::new(21)?.with_rounding(mode);
            let mut oracle = c;
            let expected = oracle.round(&proxy);
            let actual = c.hurwitz_zeta(&s, &a);
            assert!(
                actual.total_cmp(&expected).is_eq(),
                "ζ({s},{a}) {mode:?}: got {actual}, expected {expected}"
            );
            assert_eq!(c.status(), oracle.status());
        }
    }
    Ok(())
}

#[test]
fn positive_tail_moves_exact_leading_midpoint_up() -> Test {
    // At a = 16·10^-400 and s = 3/2 the leading term is exactly
    // (1/64)·10^600. It is a midpoint at four digits, and the
    // strictly positive tail is smaller than 3.
    let s = Decimal::new(15, 1);
    let a: Decimal = "16e-400".parse()?;
    let expected: Decimal = "1.563e598".parse()?;
    for mode in [Rounding::HalfEven, Rounding::HalfDown, Rounding::HalfFloor] {
        let mut c = Context::new(4)?.with_rounding(mode);
        assert!(c.hurwitz_zeta(&s, &a).total_cmp(&expected).is_eq());
        assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn working_exponent_overflow_signals_storage_limit() -> Test {
    let tiny: Decimal = format!("1e-{MAX_EXPONENT}").parse()?;
    let subnormal: Decimal = format!("1e-{}", MAX_EXPONENT + 1).parse()?;
    let remote: Decimal = format!("1e-{}", MAX_EXPONENT + 1001).parse()?;
    let huge: Decimal = format!("9.{}e{MAX_EXPONENT}", "9".repeat(70)).parse()?;
    // The leading power exceeds the working exponent range in the
    // first cases, through both the series and extreme-shift paths.
    // At the subnormal shift even the reciprocal overflows. The
    // near-pole order overflows when its first power is isolated.
    // In the last two cases an upward input bound overflows.
    for (s, shift) in [
        (Decimal::from(3), &tiny),
        (Decimal::new(25, 1), &tiny),
        (Decimal::new(15, 1), &tiny),
        (Decimal::from(3), &subnormal),
        ("0.999999999999999999".parse()?, &remote),
        (Decimal::new(5, 1), &huge),
        (huge.clone(), &Decimal::from(2)),
    ] {
        let mut c = Context::new(21)?.with_traps(Status::INSUFFICIENT_STORAGE);
        c.raise(Status::DIVISION_BY_ZERO);
        assert!(c.hurwitz_zeta(&s, shift).is_nan(), "ζ({s},{shift})");
        assert_eq!(c.check(), Err(Status::INSUFFICIENT_STORAGE));
        assert_eq!(
            c.status(),
            Status::INSUFFICIENT_STORAGE | Status::DIVISION_BY_ZERO
        );
    }
    Ok(())
}

#[test]
fn large_shift_rounding_keeps_the_offset_from_a_decimal_grid_point() -> Test {
    let s = Decimal::new(1, 1000);
    // At these shifts ζ(s,a) is above −a by less than 1 + 6e18·a·s.
    // That correction is smaller than the 80-digit shift's offset
    // from 10^MAX_EXPONENT, even though the working projection loses
    // the offset at its initial precision.
    for (shift, proxy) in [
        (
            format!("1.{}1", "0".repeat(79)),
            "-1.000000000000000000000001",
        ),
        (
            format!("0.{}", "9".repeat(80)),
            "-0.999999999999999999999999",
        ),
    ] {
        let a: Decimal = format!("{shift}e{MAX_EXPONENT}").parse()?;
        let proxy: Decimal = format!("{proxy}e{MAX_EXPONENT}").parse()?;
        for mode in [Rounding::Floor, Rounding::Ceiling] {
            let mut c = Context::new(21)?.with_rounding(mode);
            let mut oracle = c;
            let expected = oracle.round(&proxy);
            assert!(c.hurwitz_zeta(&s, &a).total_cmp(&expected).is_eq());
            assert_eq!(c.status(), oracle.status());
        }
    }
    Ok(())
}

#[test]
fn tiny_shift_keeps_a_finite_half_power() -> Test {
    let scale = (MAX_EXPONENT + 1001) / 2;
    let shift: Decimal = format!("1e-{}", 2 * scale).parse()?;
    let s = Decimal::new(5, 1);
    // ζ(1/2,a) = a^(-1/2) + ζ(1/2,1+a). The first term is
    // exactly 10^scale, and Euler–Maclaurin bounds the second
    // between -3 and -1/2. The sum lies just below 10^scale.
    let proxy: Decimal = format!("0.999999999999999999999999e{scale}").parse()?;
    for mode in [Rounding::Floor, Rounding::Ceiling, Rounding::HalfEven] {
        let mut c = Context::new(21)?.with_rounding(mode);
        let mut oracle = c;
        let expected = oracle.round(&proxy);
        let got = c.hurwitz_zeta(&s, &shift);
        assert!(
            got.total_cmp(&expected).is_eq(),
            "{mode:?}: {got} != {expected}"
        );
        assert_eq!(c.status(), oracle.status());
    }
    Ok(())
}

#[test]
fn tiny_shift_keeps_a_finite_slope_at_zero() -> Test {
    let s = Decimal::new(1, 1000);
    let shift: Decimal = format!("1e-{}", MAX_EXPONENT + 1001).parse()?;
    // a^(-s) exceeds one by between s ln(1/a) and 2s ln(1/a).
    // The tail ζ(s,1+a) differs from -1/2 by less than 4s, so the
    // total is just above 1/2.
    let proxy: Decimal = "0.500000000000000000000001".parse()?;
    for mode in [Rounding::Floor, Rounding::Ceiling] {
        let mut c = Context::new(21)?.with_rounding(mode);
        let mut oracle = c;
        let expected = oracle.round(&proxy);
        let got = c.hurwitz_zeta(&s, &shift);
        assert!(
            got.total_cmp(&expected).is_eq(),
            "{mode:?}: {got} != {expected}"
        );
        assert_eq!(c.status(), oracle.status());
    }
    Ok(())
}

#[test]
fn analytic_continuation_resolves_both_sides_of_a_zero() -> Test {
    let s = Decimal::new(5, 1);
    // These adjacent 53-place shifts straddle the zero of ζ(1/2,a).
    // Arb bounds the signed results on each side.
    for (shift, lower, upper) in [
        (
            "0.30272182859836637473946142122360373761044974847816130",
            "3.64374808588283922795524222685112307906e-53",
            "3.64374808588283922795524222685112307907e-53",
        ),
        (
            "0.30272182859836637473946142122360373761044974847816131",
            "-4.32590673521462015466054692605467953491e-54",
            "-4.32590673521462015466054692605467953490e-54",
        ),
    ] {
        let a: Decimal = shift.parse()?;
        let lower: Decimal = lower.parse()?;
        let upper: Decimal = upper.parse()?;
        for base in [
            Context::new(21)?,
            Context::new(21)?.with_exponents(-31, 31)?,
        ] {
            for mode in [Rounding::Floor, Rounding::Ceiling, Rounding::HalfEven] {
                let mut c = base.with_rounding(mode);
                let mut oracle = c;
                let expected = oracle.round(&lower);
                assert!(expected.total_cmp(&oracle.round(&upper)).is_eq());
                let got = c.hurwitz_zeta(&s, &a);
                assert!(
                    got.total_cmp(&expected).is_eq(),
                    "ζ({s},{a}) {mode:?}: {got} != {expected}"
                );
                assert_eq!(c.status(), oracle.status());
            }
        }
    }
    Ok(())
}

#[test]
fn large_shift_below_half_order_retains_the_tighter_series_bound() -> Test {
    // In both cases the Euler–Maclaurin lower bound is much tighter
    // than -a. Verify that the analytic continuation rounds using it.
    for (order, shift, lower, upper) in [
        (
            "0.25",
            "10",
            "-7.21554267621869143422742585879772244058",
            "-7.21554267621869143422742585879772244057",
        ),
        (
            "0.49",
            "100",
            "-20.47953312983631255328374475311247770586",
            "-20.47953312983631255328374475311247770585",
        ),
    ] {
        let s: Decimal = order.parse()?;
        let a: Decimal = shift.parse()?;
        let lower: Decimal = lower.parse()?;
        let upper: Decimal = upper.parse()?;
        for mode in [Rounding::Floor, Rounding::Ceiling] {
            let mut c = Context::new(31)?.with_rounding(mode);
            let mut oracle = c;
            let expected = oracle.round(&lower);
            assert!(expected.total_cmp(&oracle.round(&upper)).is_eq());
            assert!(c.hurwitz_zeta(&s, &a).total_cmp(&expected).is_eq());
            assert_eq!(c.status(), oracle.status());
        }
    }
    Ok(())
}

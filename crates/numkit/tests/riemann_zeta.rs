//! Real Riemann zeta, including both sides of the pole.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn independent_mpmath_values() -> Test {
    let mut count = 0;
    for line in include_str!("riemann_zeta.txt").lines() {
        let (input, reference) = line.split_once(' ').unwrap();
        let s: Decimal = input.parse()?;
        let expected: Decimal = reference.parse()?;
        for r in [Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling] {
            let precision = if input == "-1025" { 256 } else { 40 };
            let mut cx = Context::new(precision)?.with_rounding(r);
            let mut exact = cx;
            assert_eq!(
                cx.zeta(&s),
                exact.round(&expected),
                "{s} {r:?} {:?}",
                cx.status()
            );
            assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
        }
        count += 1;
    }
    assert_eq!(count, 34);
    Ok(())
}

#[test]
fn near_pole_and_destination_range() -> Test {
    let mut c = Context::new(12)?;
    assert_eq!(c.zeta(&Decimal::ONE), Decimal::INFINITY);
    assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
    for (s, principal) in [
        (format!("0.{}", "9".repeat(5000)), "-1e5000"),
        (format!("1.{}1", "0".repeat(4999)), "1e5000"),
    ] {
        let s: Decimal = s.parse()?;
        let principal: Decimal = principal.parse()?;
        c.rounding = Rounding::Floor;
        assert_eq!(c.zeta(&s), principal);
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
        c.rounding = Rounding::Ceiling;
        assert_eq!(c.zeta(&s), c.next_plus(&principal));
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
        let mut narrow = Context::new(5)?.with_exponents(-2, 2)?;
        assert_eq!(narrow.zeta(&s), Decimal::INFINITY.copy_sign(&principal));
        assert_eq!(
            narrow.status(),
            Status::OVERFLOW | Status::ROUNDED | Status::INEXACT
        );
    }
    Ok(())
}

#[test]
fn large_and_small_positive_s() -> Test {
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    let huge: Decimal = "1e999999999999999999".parse()?;
    let mut c = Context::new(16)?.with_rounding(Rounding::Ceiling);
    let half = Decimal::new(-5, 1);
    assert_eq!(c.zeta(&huge), c.next_plus(&Decimal::ONE));
    assert_eq!(c.zeta(&tiny), half);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    c.rounding = Rounding::Floor;
    assert_eq!(c.zeta(&huge), Decimal::ONE);
    assert_eq!(c.zeta(&tiny), c.next_minus(&half));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn special_cases_and_limits() -> Test {
    let mut c = Context::UNLIMITED;
    for s in [Decimal::ZERO, -Decimal::ZERO] {
        assert_eq!(c.zeta(&s), Decimal::new(-5, 1));
    }
    for s in ["-2", "-4.00", "-1024", "-1e999999999999999999"] {
        assert_eq!(c.zeta(&s.parse::<Decimal>()?), Decimal::ZERO);
    }
    assert_eq!(c.zeta(&Decimal::INFINITY), Decimal::ONE);
    assert_eq!(c.zeta(&"-NaN7".parse::<Decimal>()?).to_string(), "-NaN7");
    assert_eq!(c.status(), Status::EMPTY);
    assert_eq!(c.zeta(&"sNaN5".parse::<Decimal>()?).to_string(), "NaN5");
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.zeta(&Decimal::NEG_INFINITY).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    for mut c in [Context::UNLIMITED, Context::new(129)?] {
        let y = c.zeta(&Decimal::from(3));
        if numkit::FloatContext::is_unlimited(&c) {
            assert!(y.is_nan());
            assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        } else {
            assert!(y.is_finite() && y.precision() == 129);
            assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    for mut c in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        assert!(c.zeta(&Decimal::new(-15, 1)).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    let mut c = Context::UNLIMITED;
    assert!(c.zeta(&Decimal::from(-1025)).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    Ok(())
}

#[test]
fn reflection_range_and_rounding() -> Test {
    let flags = Status::OVERFLOW | Status::INEXACT | Status::ROUNDED;
    let mut c = Context::new(12)?.with_exponents(-2, 2)?;
    let largest: Decimal = "999.999999999".parse()?;
    for (s, negative) in [
        ("-1025", true),
        ("-1027", false),
        ("-9223372036854775809", true),
        ("-9223372036854775811", false),
    ] {
        let s: Decimal = s.parse()?;
        c.rounding = Rounding::HalfEven;
        assert_eq!(c.zeta(&s), Decimal::INFINITY.with_sign(negative));
        assert_eq!(c.clear_status(), flags);
        c.rounding = Rounding::Down;
        assert_eq!(c.zeta(&s), largest.clone().with_sign(negative));
        assert_eq!(c.clear_status(), flags);
    }

    let tiny: Decimal = "-1e-999999999999999999".parse()?;
    let half = Decimal::new(-5, 1);
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.zeta(&tiny), c.next_plus(&half));
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    c.rounding = Rounding::Floor;
    assert_eq!(c.zeta(&tiny), half);
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    Ok(())
}

#[test]
fn negative_odd_beyond_historical_limit() -> Test {
    // Adjacent 50-digit bounds from FLINT's exact -B_1026 / 1026.
    for (mode, expected) in [
        (
            Rounding::Floor,
            "-12974490468739322867304423000893702133243984595432e1775",
        ),
        (
            Rounding::Ceiling,
            "-12974490468739322867304423000893702133243984595431e1775",
        ),
    ] {
        let mut c = Context::new(50)?.with_rounding(mode);
        assert_eq!(c.zeta(&Decimal::from(-1025)), expected.parse::<Decimal>()?);
        assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn reflection_near_a_rounding_midpoint() -> Test {
    // At 120 digits, mpmath places the preimage of −1/4 between
    // these inputs. The first two images differ from −1/4 by less
    // than 5e−44, on opposite sides of the one-digit rounding tie.
    let mut c = Context::new(1)?;
    for (input, expected) in [
        (
            "-0.3933994350022391901258261224682596937245001424201985679058700927041483536825744",
            Decimal::new(-3, 1),
        ),
        (
            "-0.3933994350022391901258261224682596937245003424201985679058700927041483536825744",
            Decimal::new(-2, 1),
        ),
    ] {
        assert_eq!(c.zeta(&input.parse::<Decimal>()?), expected);
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    let closer: Decimal =
        "-0.3933994350022391901258261224682596937245002424201985679058699927041483536825744"
            .parse()?;
    // If the work limit prevents resolving the closer case, signal it
    // explicitly. A finite result must round below the midpoint.
    let result = c.zeta(&closer);
    if result.is_nan() {
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    } else {
        assert_eq!(result, Decimal::new(-3, 1));
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn reflection_overflow_before_large_argument_shortcut() -> Test {
    // |ζ(−m)| = 2 Γ(m + 1) ζ(m + 1) / (2π)^(m+1) for odd m.
    // For these inputs Stirling's lower bound exceeds the default range.
    // The sign is positive for m ≡ 3 (mod 4) and negative for m ≡ 1.
    let mut c = Context::new(12)?;
    for (s, expected) in [
        (Decimal::from(-99_999_999_999_999_999i64), Decimal::INFINITY),
        (
            Decimal::from(-99_999_999_999_999_997i64),
            Decimal::NEG_INFINITY,
        ),
    ] {
        assert_eq!(c.zeta(&s), expected);
        assert_eq!(
            c.clear_status(),
            Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
        );
    }
    Ok(())
}

#[test]
fn reflected_trivial_zero_with_narrow_exponents() -> Test {
    // ζ′(−2) = −ζ(3)/(4π²). The two arguments give opposite signs
    // with magnitudes smaller than the least destination subnormal.
    let below: Decimal = "-2.00000000000000000000000000000001".parse()?;
    let above: Decimal = "-1.99999999999999999999999999999999".parse()?;
    let mut c = Context::new(4)?.with_exponents(-2, 2)?;
    let tiny = Decimal::new(1, 5);
    let zero = Decimal::new(0, 5);
    let flags = Status::INEXACT | Status::ROUNDED | Status::SUBNORMAL | Status::UNDERFLOW;
    for (s, rounding, expected) in [
        (&below, Rounding::Floor, zero.clone()),
        (&below, Rounding::Ceiling, tiny.clone()),
        (&above, Rounding::Floor, -tiny),
        (&above, Rounding::Ceiling, -zero),
    ] {
        c.rounding = rounding;
        assert!(c.zeta(s).total_cmp(&expected).is_eq());
        let expected_flags = if expected.is_zero() {
            flags | Status::CLAMPED
        } else {
            flags
        };
        assert_eq!(c.clear_status(), expected_flags);
    }
    Ok(())
}

#[test]
fn excessive_zeta_workspace_signals_storage() -> Test {
    let mut c = Context::new(Context::MAX_PRECISION - 64)?;
    assert!(c.zeta(&Decimal::from(2)).is_nan());
    assert_eq!(c.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn all_roundings_and_maximum_precision() -> Test {
    let expected: Decimal = include_str!("riemann_zeta.txt")
        .lines()
        .find_map(|line| line.strip_prefix("2 "))
        .unwrap()
        .parse()?;
    for r in [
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
    ] {
        let mut c = Context::new(128)?.with_rounding(r);
        let mut reference = c;
        assert_eq!(c.zeta(&Decimal::from(2)), reference.round(&expected));
        assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
        assert_eq!(c.rounding, r);
    }
    Ok(())
}

#[test]
fn reflected_values_against_arb() -> Test {
    let mut count = 0;
    for line in include_str!("zeta_reflection.txt").lines() {
        let mut fields = line.split_whitespace();
        let s: Decimal = fields.next().unwrap().parse()?;
        let p: usize = fields.next().unwrap().parse()?;
        let lo: Decimal = fields.next().unwrap().parse()?;
        let hi: Decimal = fields.next().unwrap().parse()?;
        assert!(fields.next().is_none());
        let modes: &[Rounding] = if p == 320 {
            &[Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling]
        } else {
            &[Rounding::HalfEven]
        };
        for &mode in modes {
            let mut c = Context::new(p)?.with_rounding(mode);
            let mut oracle = c;
            let expected = oracle.round(&lo);
            assert!(expected.total_cmp(&oracle.round(&hi)).is_eq());
            let got = c.zeta(&s);
            assert!(got.total_cmp(&expected).is_eq(), "{s} {p} {mode:?}: {got}");
            assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
        count += 1;
    }
    assert_eq!(count, 5);
    Ok(())
}

#[cfg(not(debug_assertions))]
#[test]
#[ignore = "run optimized on native hosts"]
fn native_benchmark() -> Test {
    use std::{hint::black_box, time::Instant};

    for (s, p) in [("-1.5", 34), ("-1.5", 257), ("-1025.5", 320)] {
        let s: Decimal = s.parse()?;
        let mut c = Context::new(p)?;
        let mut times = [0; 5];
        for elapsed in &mut times {
            let start = Instant::now();
            let z = black_box(c.zeta(black_box(&s)));
            *elapsed = start.elapsed().as_nanos();
            assert!(z.is_finite());
            assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
        times.sort_unstable();
        println!("{},{s},{p},{} ns", std::env::consts::ARCH, times[2]);
    }
    Ok(())
}

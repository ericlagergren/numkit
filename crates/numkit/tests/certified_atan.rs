//! Independent MPFR bounds, resource exhaustion and exceptional conditions.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

#[path = "certified_atan/arcs.rs"]
mod arcs;
#[path = "certified_atan/polar.rs"]
mod polar;

const MODES: [Rounding; 10] = [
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
];

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn directed_mpfr() -> Test {
    let mut counts = [0; 4];
    for line in include_str!("certified_atan.txt")
        .lines()
        .chain(include_str!("certified_atan2.txt").lines())
        .chain(include_str!("certified_arcs.txt").lines())
    {
        let mut fields = line.split_whitespace();
        let emin = fields.next().unwrap().parse()?;
        let emax = fields.next().unwrap().parse()?;
        let p = fields.next().unwrap().parse()?;
        let op = fields.next().unwrap();
        let x = op
            .strip_prefix("atan2/")
            .map(str::parse)
            .transpose()?
            .unwrap_or(Decimal::ONE);
        let y: Decimal = fields.next().unwrap().parse()?;
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(true);
        for mode in MODES {
            cx.rounding = mode;
            let (number, bits) = fields.next().unwrap().split_once(':').unwrap();
            let mask = bits.parse::<u16>()?;
            let mut expected = Status::EMPTY;
            for (bit, flag) in [
                (0, Status::CLAMPED),
                (5, Status::INEXACT),
                (7, Status::OVERFLOW),
                (8, Status::ROUNDED),
                (9, Status::SUBNORMAL),
                (10, Status::UNDERFLOW),
            ] {
                if mask & (1 << bit) != 0 {
                    expected |= flag;
                }
            }
            if matches!(op, "asin" | "acos") {
                let got = if op == "asin" {
                    counts[2] += 1;
                    cx.asin_certified(&y)
                } else {
                    counts[3] += 1;
                    cx.acos_certified(&y)
                };
                assert_eq!(got.to_string(), number, "{op}({y}) {mode:?}");
                assert_eq!(cx.clear_status(), expected, "{op}({y}) {mode:?}");
                continue;
            }
            if op == "atan" {
                let got = cx.atan_certified(&y);
                assert_eq!(got.to_string(), number, "atan({y}) {mode:?}");
                assert_eq!(cx.clear_status(), expected, "atan({y}) {mode:?}");
                counts[0] += 1;
            }
            let got = cx.atan2_certified(&y, &x);
            assert_eq!(got.to_string(), number, "atan2({y},{x}) {mode:?}");
            assert_eq!(cx.clear_status(), expected, "atan2({y},{x}) {mode:?}");
            counts[1] += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(counts, [840, 1760, 680, 680]);
    Ok(())
}

#[test]
fn finite_and_infinite_limits() -> Test {
    let half_pi: Decimal =
        "1.570796326794896619231321691639751442098584699687552910487472296153908203143104499314"
            .parse()?;
    let huge: Decimal = "1e999999999999999999".parse()?;
    for p in [1, 3, 16, 34] {
        for mode in MODES {
            let mut cx = Context::new(p)?.with_rounding(mode);
            for (x, target) in [
                (Decimal::INFINITY, half_pi.clone()),
                (-Decimal::INFINITY, -&half_pi),
                (huge.clone(), half_pi.clone()),
                (-&huge, -&half_pi),
            ] {
                let want = cx.round(&target);
                let flags = cx.clear_status();
                let y = cx.atan_certified(&x);
                assert!(y.total_cmp(&want).is_eq(), "{p} {mode:?} {x}");
                assert_eq!(cx.clear_status(), flags);
            }
        }
    }
    Ok(())
}

#[test]
fn exact_zero_clamping_and_nans() -> Test {
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    for (x, exponent, flags) in [
        ("-0.000", -3, Status::EMPTY),
        ("-0e-1234", -4, Status::CLAMPED),
        ("0e1234", -2, Status::CLAMPED),
    ] {
        let x: Decimal = x.parse()?;
        let y = cx.atan_certified(&x);
        assert!(y.is_zero());
        assert_eq!(y.is_sign_negative(), x.is_sign_negative());
        assert_eq!(y.exponent(), exponent);
        assert_eq!(cx.clear_status(), flags);
    }
    assert_eq!(cx.atan_certified(&"-NaN7".parse()?).to_string(), "-NaN7");
    assert_eq!(cx.status(), Status::EMPTY);
    assert_eq!(cx.atan_certified(&"sNaN8".parse()?).to_string(), "NaN8");
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    Ok(())
}

#[test]
fn tiny_corridor_and_tininess_before_rounding() -> Test {
    // For u = 3 × 10^-n the first omitted term after the cubic
    // is smaller than 10^-3n. These exact decimal witnesses differ by
    // only that amount and both lie strictly below the input.
    for n in [32, 250] {
        let u = Decimal::new(3, n);
        let mut exact = Context::UNLIMITED;
        let left = exact.sub(&u, &Decimal::new(9, 3 * n));
        let right = exact.sub(&u, &Decimal::new(8, 3 * n));
        assert!(left < right && right < u);
        for mode in MODES {
            for p in [1, 3, 7, 19] {
                let mut cx = Context::new(p)?.with_rounding(mode);
                for (x, lo, hi) in [(&u, left.clone(), right.clone()), (&-&u, -&right, -&left)] {
                    let want = cx.round(&lo);
                    let flags = cx.clear_status();
                    assert!(want.total_cmp(&cx.round(&hi)).is_eq());
                    assert_eq!(cx.clear_status(), flags);
                    let got = cx.atan_certified(x);
                    assert!(got.total_cmp(&want).is_eq());
                    assert_eq!(cx.clear_status(), flags);
                }
            }
        }
    }

    // Just below the smallest normal, even if the result rounds back up.
    let x: Decimal = "1e-999999999999999999".parse()?;
    let mut cx = Context::DEFAULT;
    assert_eq!(cx.atan_certified(&x), x);
    let tiny = Status::INEXACT | Status::ROUNDED | Status::SUBNORMAL | Status::UNDERFLOW;
    assert_eq!(cx.clear_status(), tiny);
    cx.rounding = Rounding::Floor;
    let z = cx.atan_certified(&x);
    assert!(z < x && !z.is_zero());
    assert_eq!(cx.status(), tiny);
    Ok(())
}

#[test]
fn an_input_may_cross_an_output_boundary() -> Test {
    // The midpoint is 1.234565e-20 at p=6. A 10^-55 perturbation
    // survives the inward correction. A tail 10,000 places out does not.
    let mut cx = Context::new(6)?;
    let near = format!("1.234565{}1e-20", "0".repeat(10_000)).parse()?;
    let far: Decimal = "1.23456500000000000000000000000000001e-20".parse()?;
    for (x, expected) in [(&near, "1.23456e-20"), (&far, "1.23457e-20")] {
        let expected: Decimal = expected.parse()?;
        for (argument, want) in [(x.clone(), expected.clone()), (-x, -expected)] {
            assert_eq!(cx.atan_certified(&argument), want);
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    Ok(())
}

#[test]
fn long_reciprocal_inputs() -> Test {
    // Both arguments lie between 2 and 2 + 10^-80, even when an
    // omitted tail changes the rounded input prefix.
    let a = Decimal::from(2);
    let b: Decimal = format!("2.{}1", "0".repeat(79)).parse()?;
    let x: Decimal = format!("2.{}1", "0".repeat(10_000)).parse()?;
    for mode in MODES {
        let mut cx = Context::new(34)?.with_rounding(mode);
        let lower = cx.atan_certified(&a);
        let upper = cx.atan_certified(&b);
        assert!(lower.total_cmp(&upper).is_eq());
        cx.clear_status();
        let value = cx.atan_certified(&x);
        assert!(value.total_cmp(&lower).is_eq());
        assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn refinement_near_midpoints() -> Test {
    let x =
        "0.12514727383391626895463596884156227872650572034309177987149533689445143191999428880129"
            .parse()?;
    let mut cx = Context::new(3)?.with_traps(Status::INEXACT | Status::INSUFFICIENT_STORAGE);
    cx.raise(Status::OVERFLOW);
    assert_eq!(cx.atan_certified(&x), Decimal::new(124, 3));
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(
        cx.clear_status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    let mut exact = Context::UNLIMITED;
    assert!(exact.atan_certified(&x).is_nan());
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    // Bounds near a reduction threshold must not justify an early decision.
    for (arg, want) in [
        ("0.5", "0.5"),
        ("0.8", "0.7"),
        ("1", "0.8"),
        ("1.5", "1"),
        ("2", "1"),
        ("3", "1"),
        ("Infinity", "2"),
    ] {
        let mut cx = Context::new(1)?;
        assert_eq!(cx.atan_certified(&arg.parse()?), want.parse()?);
        assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn wide_reciprocal_angle_reductions() -> Test {
    // Independent rational oracle: the alternating sums with 1800 and
    // 1801 terms have the same floor after multiplication by 10^1300.
    // 3/10 subtracts a residual, 4/11 adds one, and 31/151 needs
    // several reductions even after the original ratio is projected.
    for (n, d, suffix) in [
        (3, 10, "04959394270978525362359213363067795"),
        (4, 11, "03378454380008910025157453794027819"),
        (31, 151, "07198971576879564795398283921538137"),
    ] {
        let mut cx = Context::new(1300)?.with_rounding(Rounding::Floor);
        let y = cx.atan2_certified(&Decimal::from(n), &Decimal::from(d));
        assert_eq!(y.precision(), 1300);
        assert!(y.to_string().ends_with(suffix));
        assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

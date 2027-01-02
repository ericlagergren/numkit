//! Scalar first- and second-kind Bessel functions beyond the old argument limit.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, Rounding, Status};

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

fn check_arb(data: &str, expected: usize) -> Test {
    let mut count = 0;
    for line in data.lines() {
        let [group, kind, order, arg, digits, lower, upper]: [&str; 7] = line
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "bad row")?;
        let n = order.parse()?;
        let x: Decimal = arg.parse()?;
        let p = digits.parse()?;
        let modes: &[Rounding] = match group {
            "all" | "tiny" => &MODES,
            "directed" => &[Rounding::Ceiling, Rounding::Floor],
            "nearest" => &[Rounding::HalfEven],
            _ => return Err("bad mode group".into()),
        };
        let lo: Decimal = lower.parse()?;
        let hi: Decimal = upper.parse()?;
        for &mode in modes {
            let mut c = Context::new(p)?.with_rounding(mode);
            if group == "tiny" {
                c = c.with_exponents(-267, 2)?.with_traps(Status::UNDERFLOW);
            }
            let mut reference = c;
            let want = reference.round(&lo);
            let status = reference.clear_status();
            assert!(want.total_cmp(&reference.round(&hi)).is_eq());
            assert_eq!(reference.status(), status);
            if group == "tiny" {
                assert!(status.contains(Status::INEXACT | Status::ROUNDED | Status::UNDERFLOW));
                c.raise(Status::DIVISION_BY_ZERO);
            } else {
                assert_eq!(status, Status::INEXACT | Status::ROUNDED);
            }
            let got = match kind {
                "j" => c.bessel_j(n, &x),
                "i" => c.bessel_i(n, &x),
                "y" => c.bessel_y(n, &x),
                "k" => c.bessel_k(n, &x),
                _ => return Err("bad function".into()),
            };
            assert!(
                got.total_cmp(&want).is_eq(),
                "{kind}({n}, {x}) {mode:?}: {got} != {want}"
            );
            if group == "tiny" {
                assert_eq!(c.status(), status | Status::DIVISION_BY_ZERO);
                assert_eq!(c.check(), Err(Status::UNDERFLOW));
            } else {
                assert_eq!(c.status(), status);
            }
            count += 1;
        }
    }
    assert_eq!(count, expected);
    Ok(())
}

#[test]
fn strict_arb_enclosures() -> Test {
    check_arb(include_str!("bessel_large.txt"), 108)
}

#[test]
fn large_orders_and_subnormal_midpoints() -> Test {
    check_arb(include_str!("bessel_orders.txt"), 47)
}

#[test]
fn first_kind_without_fixed_order_or_argument_limits() -> Test {
    check_arb(include_str!("bessel_first.txt"), 83)
}

#[test]
fn large_order_parity() -> Test {
    let mut c = Context::new(12)?;
    let x = Decimal::from(17);
    let positive = c.bessel_j(257, &x);
    assert_eq!(c.bessel_j(-257, &x), -&positive);
    assert_eq!(c.bessel_j(257, &-&x), -&positive);
    assert_eq!(c.bessel_j(-257, &-&x), positive);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    let tiny: Decimal = "-1e-999999999999999999".parse()?;
    let z = c.bessel_j(1_539_947, &tiny);
    assert!(z.is_zero() && z.is_sign_negative());
    assert!(c.status().contains(Status::INEXACT | Status::UNDERFLOW));
    Ok(())
}

#[test]
fn guard_budgets_and_sparse_input() -> Test {
    let mut c = Context::new(34)?;
    let huge: Decimal = "1e999999999999999999".parse()?;
    assert_eq!(c.bessel_i(0, &huge), Decimal::INFINITY);
    assert_eq!(
        c.clear_status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    assert!(c.bessel_j(0, &huge).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(c.bessel_y(0, &huge).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    let z = c.bessel_k(0, &huge);
    assert!(z.is_zero() && !z.is_sign_negative());
    assert!(
        c.clear_status()
            .contains(Status::UNDERFLOW | Status::INEXACT | Status::SUBNORMAL)
    );
    Ok(())
}

#[test]
fn exact_dyadic_phases() -> Test {
    let mut count = 0;
    for line in include_str!("bessel_phase.txt").lines() {
        let [k, e, op, lower, upper]: [&str; 5] = line
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "bad row")?;
        let x = Decimal::from(numkit::BigUint::from(k.parse::<u32>()?) << e.parse::<usize>()?);
        let lo: Decimal = lower.parse()?;
        let hi: Decimal = upper.parse()?;
        let mut c = Context::new(48)?;
        let mut reference = c;
        let want = reference.round(&lo);
        assert!(want.total_cmp(&reference.round(&hi)).is_eq());
        let got = match op {
            "j0" => c.bessel_j(0, &x),
            "j1" => c.bessel_j(1, &x),
            "y0" => c.bessel_y(0, &x),
            "y1" => c.bessel_y(1, &x),
            _ => return Err("bad function".into()),
        };
        assert!(
            got.total_cmp(&want).is_eq(),
            "{op}({k}·2^{e}) {got} != {want}"
        );
        assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
        count += 1;
    }
    assert_eq!(count, 8);
    Ok(())
}

#[test]
fn first_kind_directed_extremes() -> Test {
    let x: Decimal = "-1e999999999999999999".parse()?;
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    for mode in MODES {
        let mut c = Context::new(7)?
            .with_exponents(-96, 96)?
            .with_rounding(mode);
        let mut reference = c;
        let over: Decimal = "-1e1000".parse()?;
        let want = reference.round(&over);
        assert_eq!(c.bessel_i(i32::MAX, &x), want);
        assert_eq!(c.clear_status(), reference.clear_status());
        let under: Decimal = "-1e-1000".parse()?;
        let want = reference.round(&under);
        assert!(c.bessel_j(-i32::MAX, &tiny).total_cmp(&want).is_eq());
        assert_eq!(c.clear_status(), reference.status());

        let mut narrow_reference = c;
        let want = narrow_reference.round(&under);
        let order = 3000;
        assert!(
            c.bessel_j(-order - 1, &Decimal::from(1500))
                .total_cmp(&want)
                .is_eq()
        );
        assert_eq!(c.clear_status(), narrow_reference.status());
    }
    let x: Decimal = "1.17e19".parse()?;
    let mut wide = Context::wide_workspace(34, Rounding::Ceiling)?;
    assert_eq!(wide.bessel_i(0, &x), Decimal::INFINITY);
    assert_eq!(
        wide.status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    Ok(())
}

#[cfg(not(debug_assertions))]
#[test]
#[ignore = "native timing benchmark"]
fn native_benchmark() -> Test {
    use std::{hint::black_box, time::Instant};

    println!("arch,operation,order,argument,digits,nanoseconds");
    for (kind, n, arg, p) in [
        ("j", 257, "928.01", 34),
        ("j", 70000, "1e10", 48),
        ("j", i32::MIN, "1", 48),
        ("i", 0, "928.01", 34),
        ("i", 257, "-20000", 48),
        ("i", i32::MAX, "-17", 48),
    ] {
        let x: Decimal = arg.parse()?;
        let mut c = Context::new(p)?;
        let mut evaluate = || {
            if kind == "j" {
                c.bessel_j(n, black_box(&x))
            } else {
                c.bessel_i(n, black_box(&x))
            }
        };
        assert!(evaluate().is_finite());
        let mut samples = [0; 5];
        for sample in &mut samples {
            let start = Instant::now();
            let _ = black_box(evaluate());
            *sample = start.elapsed().as_nanos();
        }
        samples.sort_unstable();
        println!(
            "{},{kind},{n},{arg},{p},{}",
            std::env::consts::ARCH,
            samples[2]
        );
    }
    Ok(())
}

//! Integer-order second-kind Bessel functions and independent Arb bounds.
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

#[test]
fn arb_bounds_in_all_modes() -> Test {
    let mut count = 0;
    for line in include_str!("bessel_second.txt").lines() {
        let (order, rest) = line.split_once(' ').ok_or("missing order")?;
        let n: i32 = order.parse()?;
        let [x, yl, yh, kl, kh]: [Decimal; 5] = rest
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "invalid fixture")?;
        for (k, lo, hi) in [(false, yl, yh), (true, kl, kh)] {
            let check = |mut c: Context| {
                let mut oracle = c;
                let expected = oracle.round(&lo);
                let flags = oracle.clear_status();
                assert!(expected.total_cmp(&oracle.round(&hi)).is_eq());
                assert_eq!(flags, oracle.status());
                let got = if k {
                    c.bessel_k(n, &x)
                } else {
                    c.bessel_y(n, &x)
                };
                assert!(
                    got.total_cmp(&expected).is_eq(),
                    "modified={k} n={n} x={x} {c:?} got {got} expected {expected}"
                );
                assert_eq!(c.status(), flags);
            };
            for mode in MODES {
                check(Context::new(40)?.with_rounding(mode));
            }
            if x == Decimal::from(64) {
                check(Context::new(256)?);
            }
            if x == Decimal::from(337) || x == Decimal::new(16_384_125, 3) {
                for mode in [Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling] {
                    check(Context::new(390)?.with_rounding(mode));
                }
            }
        }
        count += 1;
    }
    assert_eq!(count, 27);
    Ok(())
}

#[test]
fn parity_and_recurrence() -> Test {
    let x = Decimal::new(375, 2);
    let mut c = Context::new(70)?;
    let mut target = Context::new(55)?;
    for n in [1, 2, 7, 21, 63] {
        let (a, b, d) = (
            c.bessel_y(n - 1, &x),
            c.bessel_y(n, &x),
            c.bessel_y(n + 1, &x),
        );
        let reflected = c.bessel_y(-n, &x);
        assert_eq!(reflected, if n % 2 == 0 { b.clone() } else { -&b });
        let sum = c.add(&a, &d);
        assert_eq!(target.mul(&x, &sum), target.mul(&Decimal::from(2 * n), &b));
        let (a, b, d) = (
            c.bessel_k(n - 1, &x),
            c.bessel_k(n, &x),
            c.bessel_k(n + 1, &x),
        );
        assert_eq!(c.bessel_k(-n, &x), b);
        let difference = c.sub(&d, &a);
        assert_eq!(
            target.mul(&x, &difference),
            target.mul(&Decimal::from(2 * n), &b)
        );
    }
    Ok(())
}

#[test]
fn signed_limits_and_domain() -> Test {
    let mut c = Context::DEFAULT;
    for n in [0, 1, -1, -2, 64, i32::MIN] {
        for x in [Decimal::ZERO, -Decimal::ZERO] {
            let sign = if n < 0 && n % 2 != 0 {
                Decimal::INFINITY
            } else {
                Decimal::NEG_INFINITY
            };
            assert_eq!(c.bessel_y(n, &x), sign);
            assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
            assert_eq!(c.bessel_k(n, &x), Decimal::INFINITY);
            assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
        }
        let zero = c.bessel_y(n, &Decimal::INFINITY);
        assert!(zero.is_zero());
        assert_eq!(zero.is_sign_negative(), n < 0 && n % 2 != 0);
        assert!(
            c.bessel_k(n, &Decimal::INFINITY)
                .total_cmp(&Decimal::ZERO)
                .is_eq()
        );
        assert_eq!(c.clear_status(), Status::EMPTY);
    }
    for x in [-Decimal::ONE, Decimal::NEG_INFINITY] {
        assert!(c.bessel_y(0, &x).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        assert!(c.bessel_k(0, &x).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    assert_eq!(
        c.bessel_y(1, &"-NaN8".parse::<Decimal>()?).to_string(),
        "-NaN8"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(
        c.bessel_k(1, &"sNaN4".parse::<Decimal>()?).to_string(),
        "NaN4"
    );
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    Ok(())
}

#[test]
fn tiny_correction_and_narrow_context() -> Test {
    let tiny: Decimal = "1e-1000".parse()?;
    let leading: Decimal = "1e1000".parse()?;
    let mut c = Context::new(30)?.with_rounding(Rounding::Floor);
    assert_eq!(c.bessel_k(1, &tiny), c.next_minus(&leading));
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.bessel_k(-1, &tiny), leading);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    let mut narrow = Context::new(8)?
        .with_rounding(Rounding::Ceiling)
        .with_exponents(-4, 4)?
        .with_traps(Status::INEXACT);
    narrow.raise(Status::DIVISION_BY_ZERO);
    assert_eq!(
        narrow.bessel_k(0, &Decimal::from(64)),
        narrow.next_plus(&Decimal::ZERO)
    );
    assert_eq!(narrow.check(), Err(Status::INEXACT));
    assert!(
        narrow
            .clear_status()
            .contains(Status::DIVISION_BY_ZERO | Status::UNDERFLOW | Status::SUBNORMAL)
    );
    assert_eq!(narrow.bessel_y(-1, &tiny), Decimal::INFINITY);
    assert_eq!(
        narrow.clear_status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    Ok(())
}

#[test]
fn exact_context_and_deep_refinement() -> Test {
    let mut c = Context::DEFAULT;
    let mut exact = Context::UNLIMITED;
    assert!(exact.bessel_k(0, &Decimal::ONE).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    // The perturbation resolves the side of 10^900 after the old work limit.
    let x: Decimal = format!("0.{}e-900", "9".repeat(800)).parse()?;
    c.rounding = Rounding::Floor;
    assert_eq!(c.bessel_k(1, &x), "1e900".parse()?);
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    let mut c = Context::DEFAULT.with_exponents(-10, 10)?;
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    assert_eq!(c.bessel_k(i32::MIN, &tiny), Decimal::INFINITY);
    assert_eq!(
        c.clear_status(),
        Status::ROUNDED | Status::INEXACT | Status::OVERFLOW
    );
    Ok(())
}

#[test]
fn sparse_work_exponents() -> Test {
    let mut c = Context::DEFAULT;
    let x: Decimal = "1e-1000000000000000000".parse()?;
    // Arb at 120 digits for 2(γ + ln(x/2))/π. The first omitted
    // correction is smaller than x²(1 + |ln(x)|), far below this grid.
    let reference: Decimal =
        "-1465871197758855481.8193791505871965783773300720750617106".parse()?;
    for mode in MODES {
        c.rounding = mode;
        assert_eq!(c.bessel_y(0, &x), c.round(&reference));
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    // exp(-x) cannot be reduced through a signed 64-bit integral
    // argument here. The integral bound proves directed underflow.
    for mode in MODES {
        let mut wide = Context::wide_workspace(34, mode)?;
        let mut oracle = wide;
        let x: Decimal = "1.17e19".parse()?;
        assert_eq!(wide.bessel_k(0, &x), oracle.signal_underflow(false));
        assert_eq!(wide.status(), oracle.status());
    }
    let x = Decimal::from(3_000_000_000_000_000_000u64);
    c.rounding = Rounding::HalfEven;
    assert!(c.bessel_k(0, &x).is_zero());
    assert!(
        c.clear_status()
            .contains(Status::UNDERFLOW | Status::SUBNORMAL | Status::INEXACT)
    );
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.bessel_k(0, &x), c.next_plus(&Decimal::ZERO));
    assert!(
        c.clear_status()
            .contains(Status::UNDERFLOW | Status::SUBNORMAL | Status::INEXACT)
    );
    Ok(())
}

#[cfg(not(debug_assertions))]
#[test]
#[ignore = "native timing benchmark"]
fn native_benchmark() -> Test {
    use std::{hint::black_box, time::Instant};

    println!("arch,operation,order,argument,digits,nanoseconds");
    for (order, argument, precision) in [(1, "64", 40), (0, "337", 390), (1, "16384.125", 390)] {
        let x: Decimal = argument.parse()?;
        let mut c = Context::new(precision)?;
        let operations = [
            (
                "y",
                Context::bessel_y as fn(&mut Context, i32, &Decimal) -> Decimal,
            ),
            ("k", Context::bessel_k),
        ];
        for (operation, evaluate) in operations {
            assert!(evaluate(&mut c, order, &x).is_finite());
            let mut samples = [0; 5];
            for sample in &mut samples {
                let start = Instant::now();
                let _ = black_box(evaluate(&mut c, order, black_box(&x)));
                *sample = start.elapsed().as_nanos();
            }
            samples.sort_unstable();
            println!(
                "{},{operation},{order},{argument},{precision},{}",
                std::env::consts::ARCH,
                samples[2]
            );
        }
    }
    Ok(())
}

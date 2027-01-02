//! Sine and cosine integrals against independent Arb bounds.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, Rounding, Status};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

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

fn cases() -> Test<Vec<[Decimal; 5]>> {
    include_str!("trig_integrals.txt")
        .lines()
        .map(|line| {
            line.split_whitespace()
                .map(str::parse::<Decimal>)
                .collect::<Result<Vec<_>, _>>()?
                .try_into()
                .map_err(|_| "expected five columns".into())
        })
        .collect()
}

fn compare(c: Context, [x, sl, sh, cl, ch]: &[Decimal; 5]) {
    for (x, cosine, a, b) in [
        (x, false, sl, sh),
        (&-x, false, &-sh, &-sl),
        (x, true, cl, ch),
    ] {
        let mut oracle = c;
        let expected = oracle.round(a);
        let flags = oracle.status();
        oracle = c;
        assert!(expected.total_cmp(&oracle.round(b)).is_eq());
        assert_eq!(flags, oracle.status());
        let mut context = c;
        let got = if cosine { context.ci(x) } else { context.si(x) };
        assert!(
            got.total_cmp(&expected).is_eq(),
            "cosine={cosine} x={x} {context:?} got {got} expected {expected}"
        );
        assert_eq!(context.status(), flags);
    }
}

#[test]
fn arb_intervals_in_every_rounding_mode() -> Test {
    let rows = cases()?;
    assert_eq!(rows.len(), 22);
    for row in rows {
        for mode in MODES {
            compare(Context::new(40)?.with_rounding(mode), &row);
        }
    }
    Ok(())
}

#[test]
fn precision_beyond_former_limit() -> Test {
    let rows = cases()?;
    for (argument, precision) in [("128", 512), ("128.001", 730), ("50000.0625", 730)] {
        let argument = argument.parse()?;
        let row = rows
            .iter()
            .find(|row| row[0] == argument)
            .ok_or("missing reference")?;
        for mode in [Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling] {
            compare(Context::new(precision)?.with_rounding(mode), row);
        }
    }
    Ok(())
}

#[test]
fn tiny_inputs_and_logarithmic_singularity() -> Test {
    let mut c = Context::new(30)?.with_rounding(Rounding::Floor);
    let x: Decimal = "1e-999999999999999999".parse()?;
    assert_eq!(c.si(&x), c.next_minus(&x));
    assert_eq!(c.si(&(-&x)), -&x);
    assert!(
        c.clear_status()
            .contains(Status::UNDERFLOW | Status::SUBNORMAL)
    );
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.si(&x), x);
    assert_eq!(c.si(&(-&x)), c.next_plus(&(-&x)));
    assert!(
        c.clear_status()
            .contains(Status::UNDERFLOW | Status::SUBNORMAL)
    );
    // Arb at 110 digits. The logarithm uses the original argument
    // even when x² is below the smallest decimal exponent.
    let reference: Decimal =
        "-2302585092994045681.13819069678878566297659794386200633739006707".parse()?;
    assert_eq!(c.ci(&x), c.round(&reference));
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    Ok(())
}

#[test]
fn exponent_limits_traps_and_sticky_flags() -> Test {
    let rows = cases()?;
    for mode in MODES {
        let mut c = Context::new(4)?
            .with_exponents(0, 0)?
            .with_rounding(mode)
            .with_traps(Status::INEXACT);
        c.raise(Status::DIVISION_BY_ZERO);
        // Overflow on Ci near zero, underflow near its first root.
        compare(c, &rows[0]);
        compare(c, &rows[3]);
        assert!(c.si(&Decimal::ONE).is_finite());
        assert_eq!(c.check(), Err(Status::INEXACT));
    }
    Ok(())
}

#[test]
fn zeros_infinities_and_nan() -> Test {
    let mut c = Context::DEFAULT;
    for zero in [Decimal::ZERO, -Decimal::ZERO] {
        assert!(c.si(&zero).total_cmp(&zero).is_eq());
        assert_eq!(c.ci(&zero), Decimal::NEG_INFINITY);
    }
    assert_eq!(c.ci(&Decimal::INFINITY), Decimal::ZERO);
    assert_eq!(c.ci(&"-NaN3".parse::<Decimal>()?).to_string(), "-NaN3");
    assert_eq!(c.clear_status(), Status::EMPTY);
    for x in [-Decimal::ONE, Decimal::NEG_INFINITY] {
        assert!(c.ci(&x).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    assert_eq!(c.si(&"sNaN4".parse::<Decimal>()?).to_string(), "NaN4");
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    let pi = Context::new(90)?.frac_pi_2();
    for mode in MODES {
        c.rounding = mode;
        assert_eq!(c.si(&Decimal::INFINITY), c.round(&pi));
        assert_eq!(c.si(&Decimal::NEG_INFINITY), c.round(&(-&pi)));
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    Ok(())
}

#[test]
fn exact_context_and_deep_refinement() -> Test {
    let mut exact = Context::UNLIMITED;
    assert_eq!(exact.si(&Decimal::ZERO), Decimal::ZERO);
    assert!(exact.ci(&Decimal::ONE).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut c = Context::DEFAULT;
    let hard: Decimal = format!("1.{}1e-1000", "0".repeat(1100)).parse()?;
    for mode in [Rounding::Floor, Rounding::HalfEven] {
        c.rounding = mode;
        assert_eq!(c.si(&hard), "1e-1000".parse()?);
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    Ok(())
}

#[test]
fn sparse_sine_integral_can_skip_radian_reduction() -> Test {
    let sparse: Decimal = "1e999999999999999999".parse()?;
    for mode in MODES {
        let mut c = Context::new(70)?.with_rounding(mode);
        assert_eq!(c.si(&sparse), c.frac_pi_2());
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    let mut c = Context::DEFAULT;
    assert!(c.ci(&sparse).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[cfg(not(debug_assertions))]
#[test]
#[ignore = "native timing benchmark"]
fn native_benchmark() -> Test {
    use std::{hint::black_box, time::Instant};

    let rows = cases()?;
    println!("arch,operation,argument,digits,nanoseconds");
    for (argument, precision) in [
        ("12.75", 40),
        ("128.001", 730),
        ("50000.0625", 730),
        ("1e90", 40),
    ] {
        let x: Decimal = argument.parse()?;
        let row = rows
            .iter()
            .find(|row| row[0] == x)
            .ok_or("missing reference")?;
        let mut c = Context::new(precision)?;
        compare(c, row);
        let operations = [
            ("si", Context::si as fn(&mut Context, &Decimal) -> Decimal),
            ("ci", Context::ci),
        ];
        for (operation, evaluate) in operations {
            let mut samples = [0; 5];
            for sample in &mut samples {
                let start = Instant::now();
                let _ = black_box(evaluate(&mut c, black_box(&x)));
                *sample = start.elapsed().as_nanos();
            }
            samples.sort_unstable();
            println!(
                "{},{operation},{argument},{precision},{}",
                std::env::consts::ARCH,
                samples[2]
            );
        }
    }
    Ok(())
}

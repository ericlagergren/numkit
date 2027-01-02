//! Normalized Fresnel integrals, checked against independent Arb intervals.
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

fn row(line: &str) -> Test<[Decimal; 5]> {
    let mut fields = line.split_whitespace();
    let mut value =
        || -> Test<Decimal> { Ok(fields.next().ok_or("missing Fresnel endpoint")?.parse()?) };
    let row = [value()?, value()?, value()?, value()?, value()?];
    assert!(fields.next().is_none());
    Ok(row)
}

fn fixture(argument: &str) -> Test<[Decimal; 5]> {
    let line = include_str!("fresnel.txt")
        .lines()
        .find(|line| line.split_whitespace().next() == Some(argument))
        .ok_or("missing Fresnel argument")?;
    row(line)
}

fn compare(mut cx: Context, [x, cl, ch, sl, sh]: &[Decimal; 5]) {
    let mut oracle = cx;
    let c = oracle.round(cl);
    let s = oracle.round(sl);
    assert_eq!(c, oracle.round(ch));
    assert_eq!(s, oracle.round(sh));
    assert!(
        cx.fresnel_c(x).total_cmp(&c).is_eq(),
        "C({x}) {:?} {:?}",
        cx.rounding,
        cx.status()
    );
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert!(
        cx.fresnel_s(x).total_cmp(&s).is_eq(),
        "S({x}) {:?} {:?}",
        cx.rounding,
        cx.status()
    );
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
}

#[test]
fn normalized_arb_intervals() -> Test {
    let mut count = 0;
    for line in include_str!("fresnel.txt").lines() {
        let row = row(line)?;
        for mode in MODES {
            compare(Context::new(40)?.with_rounding(mode), &row);
        }
        count += 1;
    }
    assert_eq!(count, 27);
    Ok(())
}

#[test]
fn precision_beyond_former_limit() -> Test {
    for (argument, precision) in [("16", 512), ("16.001", 730), ("500.0001", 730)] {
        let row = fixture(argument)?;
        for mode in [Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling] {
            compare(Context::new(precision)?.with_rounding(mode), &row);
        }
    }
    Ok(())
}

#[test]
fn tiny_corrections_and_cubed_exponent() -> Test {
    let mut c = Context::new(22)?.with_rounding(Rounding::Floor);
    let x: Decimal = "1e-5000".parse()?;
    assert_eq!(c.fresnel_c(&x), c.next_minus(&x));
    assert_eq!(c.fresnel_c(&(-&x)), -&x);
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.fresnel_c(&x), x);
    assert_eq!(c.fresnel_c(&(-&x)), c.next_plus(&(-&x)));
    let mut w = Context::new(72)?;
    let pi = w.pi();
    let cubed: Decimal = "1e-15000".parse()?;
    assert_eq!(c.fresnel_s(&x), c.mul_div(&pi, &cubed, &Decimal::from(6)));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    let extreme: Decimal = "1e-999999999999999999".parse()?;
    assert_eq!(c.fresnel_c(&extreme), extreme);
    assert!(
        c.clear_status()
            .contains(Status::UNDERFLOW | Status::SUBNORMAL)
    );
    assert_eq!(c.fresnel_s(&extreme), c.next_plus(&Decimal::ZERO));
    assert!(
        c.clear_status()
            .contains(Status::UNDERFLOW | Status::SUBNORMAL)
    );
    let z = c.fresnel_s(&(-extreme));
    assert!(z.is_zero() && z.is_sign_negative());
    Ok(())
}

#[test]
fn narrow_exponents_traps_and_sticky_flags() -> Test {
    let [x, cl, _, sl, _] = fixture("-1")?;
    for mode in MODES {
        let mut c = Context::new(3)?
            .with_exponents(0, 0)?
            .with_rounding(mode)
            .with_traps(Status::INEXACT);
        c.raise(Status::DIVISION_BY_ZERO);
        let mut oracle = c;
        assert!(c.fresnel_c(&x).total_cmp(&oracle.round(&cl)).is_eq());
        assert_eq!(c.status(), oracle.status());
        assert_eq!(c.check(), Err(Status::INEXACT));
        assert!(c.fresnel_s(&x).total_cmp(&oracle.round(&sl)).is_eq());
        assert_eq!(c.status(), oracle.status());
    }
    Ok(())
}

#[test]
fn nonfinite_operands_exact_context_and_deep_refinement() -> Test {
    let mut c = Context::DEFAULT;
    for z in [Decimal::ZERO, -Decimal::ZERO] {
        assert!(c.fresnel_c(&z).total_cmp(&z).is_eq());
        assert!(c.fresnel_s(&z).total_cmp(&z).is_eq());
    }
    for x in [Decimal::INFINITY, Decimal::NEG_INFINITY] {
        let half = Decimal::new(5, 1).copy_sign(&x);
        assert_eq!(c.fresnel_c(&x), half);
        assert_eq!(c.fresnel_s(&x), half);
    }
    assert_eq!(
        c.fresnel_c(&"-NaN7".parse::<Decimal>()?).to_string(),
        "-NaN7"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(
        c.fresnel_s(&"sNaN5".parse::<Decimal>()?).to_string(),
        "NaN5"
    );
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    let mut exact = Context::UNLIMITED;
    assert!(exact.fresnel_c(&Decimal::ONE).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    // The perturbation lies beyond the old working-precision limit.
    let hard: Decimal = format!("1.{}1e-400", "0".repeat(1099)).parse()?;
    for mode in [Rounding::Floor, Rounding::HalfEven] {
        c.rounding = mode;
        assert_eq!(c.fresnel_c(&hard), "1e-400".parse()?);
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    Ok(())
}

#[test]
fn sparse_phase_on_an_axis() -> Test {
    let x: Decimal = "1e999999999999999999".parse()?;
    let half = Decimal::new(5, 1);
    let mut c = Context::new(30)?.with_rounding(Rounding::Floor);
    assert_eq!(c.fresnel_c(&x), c.next_minus(&half));
    assert_eq!(c.fresnel_s(&x), c.next_minus(&half));
    assert_eq!(c.fresnel_c(&-&x), -&half);
    assert_eq!(c.fresnel_s(&-&x), -&half);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.fresnel_c(&x), half);
    assert_eq!(c.fresnel_s(&x), half);
    assert_eq!(c.fresnel_c(&-&x), c.next_plus(&-&half));
    assert_eq!(c.fresnel_s(&-&x), c.next_plus(&-&half));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[cfg(not(debug_assertions))]
#[test]
#[ignore = "native timing benchmark"]
fn native_benchmark() -> Test {
    use std::{hint::black_box, time::Instant};

    println!("arch,operation,argument,digits,nanoseconds");
    for (argument, precision) in [
        ("7.5", 40),
        ("16.001", 730),
        ("500.0001", 730),
        ("1e100", 40),
    ] {
        let row = fixture(argument)?;
        let mut c = Context::new(precision)?;
        compare(c, &row);
        let operations = [
            (
                "C",
                Context::fresnel_c as fn(&mut Context, &Decimal) -> Decimal,
            ),
            ("S", Context::fresnel_s),
        ];
        for (operation, evaluate) in operations {
            let mut samples = [0; 5];
            for sample in &mut samples {
                let start = Instant::now();
                let _ = black_box(evaluate(&mut c, black_box(&row[0])));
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

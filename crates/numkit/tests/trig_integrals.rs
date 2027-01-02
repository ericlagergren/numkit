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
    assert_eq!(rows.len(), 17);
    for row in rows {
        for mode in MODES {
            compare(Context::new(40)?.with_rounding(mode), &row);
        }
    }
    Ok(())
}

#[test]
fn maximum_precision_and_argument() -> Test {
    compare(
        Context::new(512)?,
        cases()?.last().ok_or("missing reference")?,
    );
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
fn work_limits_and_unresolved_bounds() -> Test {
    for mut c in [Context::new(513)?, Context::UNLIMITED] {
        assert_eq!(c.si(&Decimal::ZERO), Decimal::ZERO);
        assert!(c.ci(&Decimal::ONE).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    let mut c = Context::DEFAULT;
    assert!(c.ci(&Decimal::from(129)).is_nan());
    assert!(c.si(&Decimal::new(-12801, 2)).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    let hard: Decimal = format!("1.{}1e-1000", "0".repeat(1100)).parse()?;
    for mode in [Rounding::Floor, Rounding::HalfEven] {
        c.rounding = mode;
        assert!(c.si(&hard).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

//! Normalized Fresnel integrals, checked against independent Arb intervals.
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
fn normalized_arb_intervals() -> Test {
    let mut count = 0;
    for line in include_str!("fresnel.txt").lines() {
        let mut fields = line.split_whitespace();
        let [x, cl, ch, sl, sh] =
            [(); 5].map(|_| fields.next().unwrap().parse::<Decimal>().unwrap());
        for mode in MODES {
            let mut cx = Context::new(40)?.with_rounding(mode);
            let mut oracle = cx;
            let c = oracle.round(&cl);
            let s = oracle.round(&sl);
            assert_eq!(c, oracle.round(&ch));
            assert_eq!(s, oracle.round(&sh));
            assert_eq!(cx.fresnel_c(&x), c, "C({x}) {mode:?} {:?}", cx.status());
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
            assert_eq!(cx.fresnel_s(&x), s, "S({x}) {mode:?} {:?}", cx.status());
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
        count += 1;
    }
    assert_eq!(count, 20);
    Ok(())
}

#[test]
fn cancellation_at_maximum_precision() -> Test {
    let row = include_str!("fresnel.txt")
        .lines()
        .find(|line| line.starts_with("16 "))
        .unwrap();
    let mut fields = row.split_whitespace();
    let [x, cl, ch, sl, sh] = [(); 5].map(|_| fields.next().unwrap().parse::<Decimal>().unwrap());
    let mut c = Context::new(512)?;
    let cosine = c.fresnel_c(&x);
    let sine = c.fresnel_s(&x);
    for bound in [cl, ch] {
        assert_eq!(cosine, c.round(&bound));
    }
    for bound in [sl, sh] {
        assert_eq!(sine, c.round(&bound));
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
    let row = include_str!("fresnel.txt")
        .lines()
        .find(|line| line.starts_with("-1 "))
        .unwrap();
    let mut fields = row.split_whitespace();
    let [x, cl, _, sl, _] = [(); 5].map(|_| fields.next().unwrap().parse::<Decimal>().unwrap());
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
fn limits_nonfinite_operands_and_exhaustion() -> Test {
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
    for x in [Decimal::new(16001, 3), Decimal::from(-17)] {
        assert!(c.fresnel_s(&x).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for mut c in [Context::UNLIMITED, Context::new(513)?] {
        assert!(c.fresnel_c(&Decimal::ONE).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    // A perturbation past the work limit decides the rounding direction.
    let hard: Decimal = format!("1.{}1e-400", "0".repeat(1099)).parse()?;
    c.rounding = Rounding::Floor;
    assert!(c.fresnel_c(&hard).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    // The nearest value is clear, but exactness is unresolved.
    c.rounding = Rounding::HalfEven;
    assert!(c.fresnel_c(&hard).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

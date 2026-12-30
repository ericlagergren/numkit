//! Stable shifted functions and independent directed MPFR values.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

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

#[test]
fn directed_mpfr() -> Test {
    let mut count = 0;
    for row in include_str!("stable_logs.txt").lines() {
        let mut fields = row.split_whitespace();
        let p: usize = fields.next().unwrap().parse()?;
        let max = match p {
            3 => 3,
            16 => 384,
            _ => 6144,
        };
        let op = fields.next().unwrap();
        let x: Decimal = fields.next().unwrap().parse()?;
        let y: Decimal = if op == "logaddexp" {
            fields.next().unwrap().parse()?
        } else {
            Decimal::ZERO
        };
        for mode in MODES {
            let mut cx = Context::new(p)?
                .with_exponents(1 - max, max)?
                .with_clamp(true)
                .with_rounding(mode);
            let (number, mask) = fields.next().unwrap().split_once(':').unwrap();
            let mask: u16 = mask.parse()?;
            let mut flags = Status::EMPTY;
            for (bit, flag) in [
                (0, Status::CLAMPED),
                (5, Status::INEXACT),
                (7, Status::OVERFLOW),
                (8, Status::ROUNDED),
                (9, Status::SUBNORMAL),
                (10, Status::UNDERFLOW),
            ] {
                if mask & (1 << bit) != 0 {
                    flags |= flag;
                }
            }
            let got = match op {
                "log2p1" => cx.log2p1(&x),
                "log10p1" => cx.log10p1(&x),
                "exp2m1" => cx.exp2m1(&x),
                "exp10" => cx.exp10(&x),
                "exp10m1" => cx.exp10m1(&x),
                "logaddexp" => cx.logaddexp(&x, &y),
                _ => unreachable!(),
            };
            assert_eq!(got.to_string(), number, "{op}({x}, {y}) p={p}, {mode:?}");
            assert_eq!(cx.status(), flags, "{op}({x}, {y}) p={p}, {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 830);
    Ok(())
}

#[test]
fn exact_values_and_special_inputs() -> Test {
    let mut cx = Context::UNLIMITED;
    for (n, x) in [(12, "4095"), (-3, "-0.875"), (0, "0")] {
        let x: Decimal = x.parse()?;
        assert_eq!(cx.log2p1(&x), Decimal::from(n));
        assert_eq!(cx.exp2m1(&Decimal::from(n)), x);
    }
    for (n, x) in [(4, "9999"), (-2, "-0.99"), (0, "0")] {
        let x: Decimal = x.parse()?;
        assert_eq!(cx.log10p1(&x), Decimal::from(n));
        assert_eq!(cx.exp10m1(&Decimal::from(n)), x);
        assert_eq!(cx.exp10(&Decimal::from(n)), Decimal::new(1, -n));
    }
    assert_eq!(cx.clear_status(), Status::EMPTY);
    let z = -Decimal::ZERO;
    type Unary = fn(&mut Context, &Decimal) -> Decimal;
    let ops: [Unary; 4] = [
        Context::log2p1,
        Context::log10p1,
        Context::exp2m1,
        Context::exp10m1,
    ];
    for op in ops {
        assert!(op(&mut cx, &z).total_cmp(&z).is_eq());
        assert_eq!(op(&mut cx, &Decimal::INFINITY), Decimal::INFINITY);
        assert_eq!(op(&mut cx, &"-NaN42".parse()?).to_string(), "-NaN42");
    }
    assert_eq!(cx.exp10(&-Decimal::INFINITY), Decimal::ZERO);
    assert_eq!(cx.exp2m1(&-Decimal::INFINITY), -Decimal::ONE);
    assert_eq!(cx.exp10m1(&-Decimal::INFINITY), -Decimal::ONE);
    assert_eq!(cx.logaddexp(&-Decimal::INFINITY, &z), z);
    assert_eq!(
        cx.logaddexp(&Decimal::INFINITY, &-Decimal::INFINITY),
        Decimal::INFINITY
    );
    assert_eq!(cx.clear_status(), Status::EMPTY);
    cx.traps = Status::INVALID_OPERATION | Status::DIVISION_BY_ZERO;
    for op in ops.iter().take(2) {
        assert_eq!(op(&mut cx, &-Decimal::ONE), -Decimal::INFINITY);
        assert_eq!(cx.check(), Err(Status::DIVISION_BY_ZERO));
        cx.clear_status();
        assert!(op(&mut cx, &Decimal::from(-2)).is_nan());
        assert_eq!(cx.check(), Err(Status::INVALID_OPERATION));
        cx.clear_status();
    }
    let s: Decimal = "sNaN42".parse()?;
    assert_eq!(cx.logaddexp(&Decimal::INFINITY, &s).to_string(), "NaN42");
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    for y in [
        cx.log2p1(&Decimal::from(2)),
        cx.exp10(&Decimal::new(1, 1)),
        cx.logaddexp(&z, &z),
    ] {
        assert!(y.is_nan());
    }
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn remote_corrections_and_exponent_limits() -> Test {
    let mut cx = Context::new(5)?.with_rounding(Rounding::Ceiling);
    let huge: Decimal = "1e999999999999999999".parse()?;
    let tiny: Decimal = "1e-900000000000000000".parse()?;
    assert_eq!(
        cx.logaddexp(&Decimal::ONE, &-huge.clone()).to_string(),
        "1.0001"
    );
    assert_eq!(
        cx.logaddexp(&-huge.clone(), &-Decimal::ONE).to_string(),
        "-0.99999"
    );
    assert_eq!(
        cx.logaddexp(&Decimal::ONE, &Decimal::from(-100000))
            .to_string(),
        "1.0001"
    );
    assert_eq!(
        cx.log10p1(&"1e1000000".parse::<Decimal>()?).to_string(),
        "1.0001E+6"
    );
    assert_eq!(cx.exp2m1(&-huge.clone()).to_string(), "-0.99999");
    assert_eq!(cx.exp10m1(&Decimal::from(-1000000)).to_string(), "-0.99999");
    assert_eq!(cx.exp10(&tiny).to_string(), "1.0001");
    assert_eq!(cx.log2p1(&tiny).to_string(), "1.4427E-900000000000000000");
    assert_eq!(cx.log10p1(&tiny).to_string(), "4.3430E-900000000000000001");
    assert_eq!(cx.exp2m1(&tiny).to_string(), "6.9315E-900000000000000001");
    assert_eq!(cx.exp10m1(&tiny).to_string(), "2.3026E-900000000000000000");
    let rounded = Status::ROUNDED | Status::INEXACT;
    assert_eq!(cx.clear_status(), rounded);
    assert_eq!(cx.exp10(&huge), Decimal::INFINITY);
    assert_eq!(cx.clear_status(), rounded | Status::OVERFLOW);
    let y = cx.logaddexp(&Decimal::ZERO, &-huge);
    assert_eq!(y.exponent(), cx.etiny());
    assert!(!y.is_zero());
    assert_eq!(
        cx.clear_status(),
        rounded | Status::UNDERFLOW | Status::SUBNORMAL
    );
    Ok(())
}

#[test]
fn boundary_directions_and_exact_contexts() -> Test {
    let mut cx = Context::new(2)?.with_rounding(Rounding::Floor);
    let one = Decimal::ONE;
    let minus_one = -one.clone();
    assert_eq!(cx.exp10m1(&Decimal::from(-500)), minus_one);
    assert_eq!(cx.exp2m1(&Decimal::from(-500)), minus_one);
    assert_eq!(cx.exp10(&Decimal::new(-1, 500)).to_string(), "0.99");
    assert_eq!(cx.logaddexp(&one, &Decimal::from(-500)), one);
    assert_eq!(cx.logaddexp(&Decimal::from(-500), &one), one);
    assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    // An integer base-ten logarithm still uses the caller's rounding mode.
    let n = Decimal::new(1, -125);
    let x = { Context::UNLIMITED }.sub(&n, &one);
    cx.rounding = Rounding::Ceiling;
    assert_eq!(cx.log10p1(&x), Decimal::from(130));
    assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    // The softplus tail is positive, even beyond the work context's Etiny.
    let far = Decimal::new(-3, -18);
    let z = cx.logaddexp(&Decimal::ZERO, &far);
    assert_eq!(z.exponent(), cx.etiny());
    assert!(!z.is_zero());
    assert_eq!(
        cx.clear_status(),
        Status::ROUNDED | Status::INEXACT | Status::UNDERFLOW | Status::SUBNORMAL
    );

    let mut exact = Context::UNLIMITED.with_traps(Status::INSUFFICIENT_STORAGE);
    assert!(exact.exp2m1(&Decimal::new(1, 1)).is_nan());
    assert_eq!(exact.check(), Err(Status::INSUFFICIENT_STORAGE));
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(exact.logaddexp(&one, &one).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn tiny_shifts_across_the_normal_boundary() -> Test {
    // The linear term alone puts each result on the wrong side of 1E-40.
    let mut cx = Context::new(3)?
        .with_exponents(-40, 41)?
        .with_rounding(Rounding::Floor);
    let rounded = Status::ROUNDED | Status::INEXACT;
    let tiny = rounded | Status::SUBNORMAL | Status::UNDERFLOW;
    type Unary = fn(&mut Context, &Decimal) -> Decimal;
    let cases: [(Unary, &str, &str, Status); 4] = [
        (
            Context::log2p1,
            "6.93147180559945309417232121458176568075501E-41",
            "9.9E-41",
            tiny,
        ),
        (
            Context::log10p1,
            "2.302585092994045684017991454684364207601102E-40",
            "9.9E-41",
            tiny,
        ),
        (
            Context::exp2m1,
            "1.442695040888963407359924681001892137426645E-40",
            "1.00E-40",
            rounded,
        ),
        (
            Context::exp10m1,
            "4.34294481903251827651128918916605082294397E-41",
            "1.00E-40",
            rounded,
        ),
    ];
    for (op, x, expected, status) in cases {
        assert_eq!(op(&mut cx, &x.parse()?).to_string(), expected, "{x}");
        assert_eq!(cx.clear_status(), status, "{x}");
    }
    Ok(())
}

#[test]
fn quadratic_term_below_the_input_quantum() -> Test {
    // Each linear term lies beside a boundary, by less than one unit
    // in the last place of x. The quadratic term crosses it.
    let up = |p| Context::new(p).map(|cx| cx.with_rounding(Rounding::Up));
    let x: Decimal =
        "1.4426950410332329114488210217378846055268351678956505295507480E-63".parse()?;
    assert_eq!(up(16)?.exp2m1(&x).to_string(), "1.000000000100001E-63");
    let x: Decimal =
        "7.393177660260532797560466892919734486453924406938910268042579913983112E-71".parse()?;
    assert_eq!(up(20)?.exp10m1(&x).to_string(), "1.7023420670372500001E-70");
    // The logarithm's quadratic term has the opposite sign.
    let x: Decimal =
        "8.3036861419721341474342112756340790107821220198921814670647442E-63".parse()?;
    assert_eq!(up(16)?.log10p1(&x).to_string(), "3.606245070915000E-63");
    Ok(())
}

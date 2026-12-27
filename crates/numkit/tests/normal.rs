//! Standard normal and inverse Gaussian references from mpmath and libmpdec.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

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
fn reference_values() -> Test {
    let mut count = 0;
    for line in include_str!("normal.txt").lines() {
        let mut fields = line.split_whitespace();
        let p = fields.next().unwrap().parse()?;
        let emax = match p {
            5 => 2,
            16 => 384,
            _ => 6144,
        };
        let emin = 1 - emax;
        let op = fields.next().unwrap();
        let x: Decimal = fields.next().unwrap().parse()?;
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
            let got = match op {
                "normal_cdf" => cx.normal_cdf(&x),
                "normal_inv" => cx.normal_inv(&x),
                "erf_inv" => cx.erf_inv(&x),
                "erfc_inv" => cx.erfc_inv(&x),
                _ => unreachable!(),
            };
            let flags = cx.clear_status();
            assert_eq!(
                got.to_string(),
                number,
                "{op}({x}) p={p} {mode:?} {flags:?}"
            );
            assert_eq!(flags, expected, "{op}({x}) p={p} {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 660);
    Ok(())
}

#[test]
fn endpoints_domains_and_traps() -> Test {
    let mut cx =
        Context::UNLIMITED.with_traps(Status::DIVISION_BY_ZERO | Status::INVALID_OPERATION);
    let (zero, one, inf) = (Decimal::ZERO, Decimal::ONE, Decimal::INFINITY);
    let half = Decimal::new(5, 1);
    assert_eq!(cx.normal_cdf(&-inf.clone()), zero);
    assert_eq!(cx.normal_cdf(&inf), one);
    assert_eq!(cx.normal_cdf(&-zero.clone()), half);
    assert_eq!(cx.normal_inv(&half), zero);
    assert_eq!(cx.erfc_inv(&one), zero);
    assert!(cx.erf_inv(&-zero.clone()).is_sign_negative());
    assert_eq!(cx.clear_status(), Status::EMPTY);

    type Unary = fn(&mut Context, &Decimal) -> Decimal;
    let endpoints: [(Unary, Decimal, Decimal, bool); 3] = [
        (Context::normal_inv, -zero.clone(), one.clone(), false),
        (Context::erf_inv, -one.clone(), one, false),
        (Context::erfc_inv, zero, Decimal::from(2), true),
    ];
    for (op, lo, hi, decreasing) in endpoints {
        for (x, neg) in [(lo, !decreasing), (hi, decreasing)] {
            assert_eq!(op(&mut cx, &x), Decimal::INFINITY.with_sign(neg));
            assert_eq!(cx.check(), Err(Status::DIVISION_BY_ZERO));
            assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
        }
        for x in [
            Decimal::from(-2),
            Decimal::from(3),
            inf.clone(),
            -inf.clone(),
        ] {
            assert!(op(&mut cx, &x).is_nan());
            assert_eq!(cx.check(), Err(Status::INVALID_OPERATION));
            assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        }
        assert_eq!(op(&mut cx, &"-NaN42".parse()?).to_string(), "-NaN42");
        assert_eq!(cx.clear_status(), Status::EMPTY);
        assert_eq!(op(&mut cx, &"sNaN7".parse()?).to_string(), "NaN7");
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    Ok(())
}

#[test]
fn extreme_exponents_and_directed_limits() -> Test {
    let mut cx = Context::new(6)?.with_rounding(Rounding::Floor);
    let huge: Decimal = "1e999999999999999999".parse()?;
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    let rounded = Status::INEXACT | Status::ROUNDED;
    assert_eq!(cx.normal_cdf(&huge).to_string(), "0.999999");
    assert_eq!(cx.normal_cdf(&-tiny.clone()).to_string(), "0.499999");
    assert_eq!(cx.clear_status(), rounded);
    cx.rounding = Rounding::Ceiling;
    assert_eq!(cx.normal_cdf(&tiny).to_string(), "0.500001");
    assert_eq!(cx.clear_status(), rounded);
    for x in [-huge, Decimal::from(-9_999_999_999i64)] {
        let y = cx.normal_cdf(&x);
        assert_eq!(y.exponent(), cx.etiny());
        assert!(!y.is_zero() && !y.is_sign_negative());
        assert_eq!(
            cx.clear_status(),
            rounded | Status::SUBNORMAL | Status::UNDERFLOW
        );
    }
    let y = cx.erf_inv(&-tiny);
    assert_eq!(y.to_string(), "-8.8622E-1000000000000000000");
    assert_eq!(
        cx.clear_status(),
        rounded | Status::SUBNORMAL | Status::UNDERFLOW
    );
    Ok(())
}

#[test]
fn budget_and_round_trip() -> Test {
    let quarter = Decimal::new(25, 2);
    for mut cx in [Context::new(1025)?, Context::UNLIMITED] {
        cx.traps = Status::INSUFFICIENT_STORAGE;
        let ops: [fn(&mut Context, &Decimal) -> Decimal; 4] = [
            Context::normal_cdf,
            Context::normal_inv,
            Context::erf_inv,
            Context::erfc_inv,
        ];
        for op in ops {
            assert!(op(&mut cx, &quarter).is_nan());
            assert_eq!(cx.check(), Err(Status::INSUFFICIENT_STORAGE));
            assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
        assert_eq!(cx.normal_inv(&Decimal::new(5, 1)), Decimal::ZERO);
    }
    let mut wide = Context::new(120)?;
    let mut cx = Context::new(34)?;
    for p in ["1e-10000", "0.25", "0.4999999999999999999", "0.975"] {
        let p = p.parse::<Decimal>()?;
        let z = wide.normal_inv(&p);
        assert_eq!(cx.normal_cdf(&z), p);
    }
    Ok(())
}

#[test]
fn inverse_center_at_the_normal_boundary() -> Test {
    // The positive cubic correction lifts the linear approximation
    // above 1E-22 in all three cases.
    let mut cx = Context::new(3)?
        .with_exponents(-22, 23)?
        .with_rounding(Rounding::Floor);
    type Unary = fn(&mut Context, &Decimal) -> Decimal;
    let cases: [(Unary, &str); 3] = [
        (
            Context::erf_inv,
            "1.12837916709551257389615890312154517168810125865E-22",
        ),
        (
            Context::erfc_inv,
            "0.999999999999999999999887162083290448742610384109687845482831189874135",
        ),
        (
            Context::normal_inv,
            "0.500000000000000000000039894228040143267793994605993438186847585863116",
        ),
    ];
    for (op, x) in cases {
        assert_eq!(op(&mut cx, &x.parse()?).to_string(), "1.00E-22", "{x}");
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT, "{x}");
    }
    Ok(())
}

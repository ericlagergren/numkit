//! Standard normal and inverse Gaussian references from Arb, mpmath and libmpdec.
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

#[test]
fn arb_tail_bounds() -> Test {
    let mut count = 0;
    for line in include_str!("normal_tails.txt").lines() {
        let mut fields = line.split_whitespace();
        let op = fields.next().unwrap();
        let x = fields.next().unwrap().parse::<Decimal>()?;
        let lo = fields.next().unwrap().parse::<Decimal>()?;
        let hi = fields.next().unwrap().parse::<Decimal>()?;
        assert!(lo < hi && fields.next().is_none());
        for target in [
            Context::new(1)?.with_exponents(0, 0)?,
            Context::new(5)?.with_exponents(-1, 2)?.with_clamp(true),
            Context::new(16)?
                .with_exponents(-383, 384)?
                .with_clamp(true),
            Context::new(34)?,
            Context::new(100)?,
        ] {
            for mode in MODES {
                let mut cx = target.with_rounding(mode);
                let mut reference = cx;
                let expected = reference.round(&lo);
                let status = reference.clear_status();
                assert!(reference.round(&hi).total_cmp(&expected).is_eq());
                assert_eq!(reference.status(), status);
                assert!(expected < lo || expected > hi);
                let got = match op {
                    "sf" => cx.normal_sf(&x),
                    "pdf" => cx.normal_pdf(&x),
                    _ => unreachable!(),
                };
                let p = cx.precision();
                assert!(
                    got.total_cmp(&expected).is_eq(),
                    "{op}({x}) p={p} {mode:?}: {got} vs {expected}"
                );
                assert_eq!(cx.status(), status, "{op}({x}) p={p} {mode:?}");
                count += 1;
            }
        }
    }
    assert_eq!(count, 1900);
    Ok(())
}

#[test]
fn density_and_survival_special_values() -> Test {
    let inf = Decimal::INFINITY;
    let half = Decimal::new(5, 1);
    let zero: Decimal = "-0E+999999999999999999".parse()?;
    let mut cx = Context::UNLIMITED.with_traps(Status::INVALID_OPERATION);
    assert_eq!(cx.normal_sf(&-inf.clone()), Decimal::ONE);
    assert_eq!(cx.normal_sf(&inf), Decimal::ZERO);
    assert_eq!(cx.normal_sf(&zero), half);
    for x in [inf.clone(), -inf] {
        let d = cx.normal_pdf(&x);
        assert!(d.is_zero() && !d.is_sign_negative());
    }
    assert_eq!(cx.clear_status(), Status::EMPTY);
    let ops: [fn(&mut Context, &Decimal) -> Decimal; 2] = [Context::normal_sf, Context::normal_pdf];
    for op in ops {
        assert_eq!(op(&mut cx, &"-NaN17".parse()?).to_string(), "-NaN17");
        assert_eq!(cx.clear_status(), Status::EMPTY);
        assert_eq!(op(&mut cx, &"-sNaN41".parse()?).to_string(), "-NaN41");
        assert_eq!(cx.check(), Err(Status::INVALID_OPERATION));
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    for mut limited in [Context::UNLIMITED, Context::new(1025)?] {
        limited.traps = Status::INSUFFICIENT_STORAGE;
        for op in ops {
            assert!(op(&mut limited, &Decimal::ONE).is_nan());
            assert_eq!(limited.check(), Err(Status::INSUFFICIENT_STORAGE));
            assert_eq!(limited.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
        assert_eq!(limited.normal_sf(&zero), half);
        assert_eq!(limited.status(), Status::EMPTY);
        assert!(limited.normal_pdf(&zero).is_nan());
        assert_eq!(limited.status(), Status::INSUFFICIENT_STORAGE);
    }
    let mut finite = Context::new(8)?.with_traps(Status::INEXACT);
    finite.raise(Status::DIVISION_BY_ZERO);
    assert_eq!(finite.normal_pdf(&zero).to_string(), "0.39894228");
    assert_eq!(finite.check(), Err(Status::INEXACT));
    assert_eq!(
        finite.clear_status(),
        Status::DIVISION_BY_ZERO | Status::INEXACT | Status::ROUNDED
    );
    Ok(())
}

#[test]
fn extreme_tails_and_reflection() -> Test {
    let huge: Decimal = "1e999999999999999999".parse()?;
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    let rounded = Status::INEXACT | Status::ROUNDED;
    let mut cx = Context::new(6)?.with_rounding(Rounding::Floor);
    assert_eq!(cx.normal_sf(&-huge.clone()).to_string(), "0.999999");
    assert_eq!(cx.normal_sf(&tiny).to_string(), "0.499999");
    assert_eq!(cx.normal_pdf(&-tiny).to_string(), "0.398942");
    assert_eq!(cx.clear_status(), rounded);
    cx.rounding = Rounding::Ceiling;
    cx.traps = Status::UNDERFLOW;
    for x in [huge, Decimal::from(9_999_999_999i64)] {
        type Unary = fn(&mut Context, &Decimal) -> Decimal;
        let cases: [(Unary, &Decimal); 3] = [
            (Context::normal_sf, &x),
            (Context::normal_pdf, &x),
            (Context::normal_pdf, &-x.clone()),
        ];
        for (op, input) in cases {
            let value = op(&mut cx, input);
            assert_eq!(value.exponent(), cx.etiny());
            assert!(!value.is_zero() && !value.is_sign_negative());
            assert_eq!(cx.check(), Err(Status::UNDERFLOW));
            assert_eq!(
                cx.clear_status(),
                rounded | Status::SUBNORMAL | Status::UNDERFLOW
            );
        }
    }
    let x = numkit::dec!(20 as numkit::d64);
    let mut small = Context::new(16)?;
    assert_eq!(small.normal_cdf(&x), Decimal::ONE);
    assert_eq!(small.normal_sf(&x).to_string(), "2.753624118606234E-89");
    assert_eq!(small.normal_pdf(&x), small.normal_pdf(&-x));
    let mut wide = Context::new(1024)?;
    let a = Decimal::from(100);
    for result in [wide.normal_sf(&a), wide.normal_pdf(&a)] {
        assert_eq!(result.precision(), 1024);
        assert!(result > Decimal::ZERO);
    }
    assert_eq!(wide.status(), rounded);
    Ok(())
}

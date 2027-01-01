//! Independent real Ei and generalized exponential integral checks.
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
fn arb_bounds_and_cancellation() -> Test {
    let mut count = 0;
    for line in include_str!("exp_integrals.txt").lines() {
        let [name, text, a, b]: [&str; 4] = line
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "invalid fixture")?;
        let x: Decimal = text.parse()?;
        let lo: Decimal = a.parse()?;
        let hi: Decimal = b.parse()?;
        let compare = |mut c: Context| -> Test {
            let mut oracle = c;
            let expected = oracle.round(&lo);
            let flags = oracle.clear_status();
            assert!(expected.total_cmp(&oracle.round(&hi)).is_eq());
            assert_eq!(flags, oracle.status());
            let got = if name == "ei" {
                c.ei(&x)
            } else {
                c.expint(name.parse()?, &x)
            };
            assert!(
                got.total_cmp(&expected).is_eq(),
                "{name}({x}) {c:?} got {got} expected {expected}"
            );
            assert_eq!(c.status(), flags);
            Ok(())
        };
        for mode in MODES {
            compare(Context::new(40)?.with_rounding(mode))?;
        }
        if x.abs() >= Decimal::from(128) {
            compare(Context::new(256)?)?;
        }
        count += 1;
    }
    assert_eq!(count, 56);
    Ok(())
}

#[test]
fn positive_overflow_and_sticky_flags() -> Test {
    // The Arb generator checks consecutive integers on either side
    // of 10^(MAX_EXPONENT+1). Also exercise the sparse shortcut.
    for text in ["2302585092994045727", "1e999999999999999999"] {
        let x: Decimal = text.parse()?;
        for mode in MODES {
            let mut c = Context::new(40)?
                .with_rounding(mode)
                .with_traps(Status::OVERFLOW);
            let mut oracle = c;
            let expected = oracle.mul(
                &"1e999999999999999999".parse::<Decimal>()?,
                &Decimal::from(10),
            );
            c.raise(Status::DIVISION_BY_ZERO);
            assert!(c.ei(&x).total_cmp(&expected).is_eq(), "{text} {mode:?}");
            assert_eq!(c.check(), Err(Status::OVERFLOW));
            assert_eq!(
                c.status(),
                Status::OVERFLOW | Status::INEXACT | Status::ROUNDED | Status::DIVISION_BY_ZERO
            );
        }
    }
    // Ei(256) fits with emax = 108 even though exp(256) does not.
    let x = Decimal::from(256);
    let mut c = Context::new(40)?.with_exponents(-108, 108)?;
    assert!(c.ei(&x).total_cmp(&Context::new(40)?.ei(&x)).is_eq());
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    let mut narrow = c.with_exponents(-107, 107)?;
    assert_eq!(narrow.ei(&x), Decimal::INFINITY);
    assert_eq!(
        narrow.status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    Ok(())
}

#[test]
fn limiting_values_and_domain() -> Test {
    let mut c = Context::DEFAULT;
    for zero in [Decimal::ZERO, -Decimal::ZERO] {
        assert_eq!(c.ei(&zero), Decimal::NEG_INFINITY);
        assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
        for n in 0..=1 {
            assert_eq!(c.expint(n, &zero), Decimal::INFINITY);
            assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
        }
        assert_eq!(c.expint(2, &zero), Decimal::ONE);
        assert_eq!(c.expint(3, &zero), Decimal::new(5, 1));
        assert_eq!(c.clear_status(), Status::EMPTY);
        assert_eq!(c.expint(4, &zero), c.div(&Decimal::ONE, &Decimal::from(3)));
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    assert_eq!(c.ei(&Decimal::INFINITY), Decimal::INFINITY);
    assert!(
        c.ei(&Decimal::NEG_INFINITY)
            .total_cmp(&-Decimal::ZERO)
            .is_eq()
    );
    assert!(
        c.expint(64, &Decimal::INFINITY)
            .total_cmp(&Decimal::ZERO)
            .is_eq()
    );
    assert_eq!(
        c.expint(2, &"-NaN3".parse::<Decimal>()?).to_string(),
        "-NaN3"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(c.ei(&"sNaN4".parse::<Decimal>()?).to_string(), "NaN4");
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    for x in [-Decimal::ONE, Decimal::NEG_INFINITY] {
        assert!(c.expint(0, &x).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    Ok(())
}

#[test]
fn tiny_positive_argument_and_underflow() -> Test {
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    let huge: Decimal = "1e999999999999999999".parse()?;
    let mut c = Context::new(21)?.with_rounding(Rounding::Floor);
    assert_eq!(c.expint(0, &tiny), c.next_minus(&huge));
    assert_eq!(c.expint(2, &tiny), c.next_minus(&Decimal::ONE));
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.expint(0, &tiny), huge);
    assert_eq!(c.expint(2, &tiny), Decimal::ONE);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    let mut narrow = c.with_exponents(-6, 6)?.with_traps(Status::INEXACT);
    narrow.raise(Status::DIVISION_BY_ZERO);
    let x = Decimal::from(128);
    assert_eq!(narrow.expint(1, &x), narrow.next_plus(&Decimal::ZERO));
    assert_eq!(narrow.check(), Err(Status::INEXACT));
    assert!(
        narrow
            .clear_status()
            .contains(Status::DIVISION_BY_ZERO | Status::UNDERFLOW | Status::SUBNORMAL)
    );
    assert_eq!(narrow.ei(&x), Decimal::INFINITY);
    assert_eq!(
        narrow.clear_status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    Ok(())
}

#[test]
fn decay_underflow_modes_and_traps() -> Test {
    let huge: Decimal = "1e999999999999999999".parse()?;
    let proxy: Decimal = "1e-1000000000000000100".parse()?;
    for mode in MODES {
        let mut c = Context::new(40)?
            .with_rounding(mode)
            .with_traps(Status::UNDERFLOW);
        let mut oracle = c;
        for n in [0, 1, 64, u32::MAX] {
            let expected = oracle.round(&proxy);
            let actual = c.expint(n, &huge);
            assert!(actual.total_cmp(&expected).is_eq(), "E{n} {mode:?}");
            assert_eq!(c.check(), Err(Status::UNDERFLOW));
            assert_eq!(c.clear_status(), oracle.clear_status());
        }
        let expected = oracle.round(&-&proxy);
        let actual = c.ei(&-&huge);
        assert!(actual.total_cmp(&expected).is_eq(), "Ei {mode:?}");
        assert_eq!(c.check(), Err(Status::UNDERFLOW));
        assert_eq!(c.clear_status(), oracle.clear_status());
    }
    Ok(())
}

#[test]
fn recurrence_and_first_order_identity() -> Test {
    let x = Decimal::new(125, 2);
    let mut c = Context::new(66)?;
    let e = c.exp_certified(&(-&x));
    assert_eq!(c.expint(1, &x), -c.ei(&(-&x)));
    for n in [1, 2, 7, 32, 63] {
        let a = c.expint(n, &x);
        let b = c.expint(n + 1, &x);
        let mut target = Context::new(60)?;
        let sum = target.mul_add_mul(&a, &x, &b, &Decimal::from(n));
        assert_eq!(sum, target.round(&e));
    }
    Ok(())
}

#[test]
fn precision_and_order_boundaries() -> Test {
    for mut c in [Context::UNLIMITED, Context::new(257)?] {
        assert_eq!(c.expint(2, &Decimal::ZERO), Decimal::ONE);
        let y = c.ei(&Decimal::ONE);
        if numkit::FloatContext::is_unlimited(&c) {
            assert!(y.is_nan());
            assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        } else {
            assert!(y.is_finite() && y.precision() == 257);
            assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    let mut c = Context::DEFAULT;
    let mut wide = Context::new(20)?;
    // Arb expint at 65. For u32::MAX, enclose E_(n-10)(1)/exp(-1)
    // by [0,1] and use ten Arb recurrence steps at 50 decimal places.
    for (n, expected) in [
        (65, "0.0056583242100792087170"),
        (u32::MAX, "8.5653607094915567122e-11"),
    ] {
        assert_eq!(wide.expint(n, &Decimal::ONE), expected.parse::<Decimal>()?);
        assert_eq!(wide.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    assert_eq!(wide.expint(65, &Decimal::ZERO), Decimal::new(15625, 6));
    assert_eq!(wide.expint(u32::MAX, &Decimal::INFINITY), Decimal::ZERO);
    assert_eq!(wide.clear_status(), Status::EMPTY);
    // E₀ is close to 10^900. The displacement of the reciprocal
    // from that boundary is about 10^100, far larger than the exponential correction.
    let x: Decimal = format!("0.{}e-900", "9".repeat(800)).parse()?;
    c.rounding = Rounding::Floor;
    assert_eq!(c.expint(0, &x), Decimal::new(1, -900));
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    Ok(())
}

#[test]
fn positive_tail_above_the_old_work_limit() -> Test {
    // At 800 digits B = 6(832+6) = 5028, so x = 6000 takes
    // the large-positive branch. mpmath at 900 and 1000 digits.
    let mut cx = Context::new(800)?;
    let y = cx.ei(&Decimal::from(6000));
    assert_eq!(y.precision(), 800);
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(
        Context::new(70)?.round(&y),
        "9.745689479932564617081473169784405903979848047991277770849225166415777e+2601"
            .parse::<Decimal>()?
    );
    Ok(())
}

#[test]
fn maximum_order_decay_across_scales() -> Test {
    // Independent mpmath quadrature at 90 and 126 digits using
    // t = 1 + y/(x+n) to resolve the lower endpoint for large n.
    for (x, reference) in [
        (
            129,
            "2.2031900440415466202387248519805321347571898466955228983206459203826e-66",
        ),
        (
            1000,
            "1.1818385026591436090642428583889435395297855277369938336477375870879e-444",
        ),
        (
            u32::MAX,
            "7.8086182117295917001159222425129538681457902465253917640435966673252e-1865280607",
        ),
    ] {
        let x = Decimal::from(x);
        let reference: Decimal = reference.parse()?;
        for mode in [Rounding::Floor, Rounding::Ceiling, Rounding::HalfEven] {
            let mut c = Context::new(48)?.with_rounding(mode);
            let mut oracle = c;
            assert_eq!(c.expint(u32::MAX, &x), oracle.round(&reference));
            assert_eq!(c.status(), oracle.status());
        }
    }
    Ok(())
}

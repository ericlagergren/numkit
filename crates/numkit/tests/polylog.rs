//! Independent real polylogarithm reference bounds and identities.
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
    for line in include_str!("polylog.txt").lines() {
        let (order, values) = line.split_once(' ').ok_or("missing order")?;
        let s = order.parse::<u32>()?;
        let [x, lo, hi]: [Decimal; 3] = values
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "invalid reference")?;
        let check = |mut c: Context| {
            let mut oracle = c;
            let expected = oracle.round(&lo);
            let flags = oracle.clear_status();
            assert!(expected.total_cmp(&oracle.round(&hi)).is_eq());
            assert_eq!(oracle.status(), flags);
            let got = c.polylog(s, &x);
            assert!(
                got.total_cmp(&expected).is_eq(),
                "Li_{s}({x}) {c:?} got {got} expected {expected}"
            );
            assert_eq!(c.status(), flags);
        };
        for mode in MODES {
            check(Context::new(40)?.with_rounding(mode));
        }
        if s == 64 || x == Decimal::ONE || x == Decimal::new(5, 1) {
            check(Context::new(128)?);
        }
        count += 1;
    }
    assert_eq!(count, 29);
    Ok(())
}

#[test]
fn constants_and_duplication() -> Test {
    let mut c = Context::new(100)?;
    let mut w = Context::new(155)?;
    let pi = w.frac_pi_2();
    let l = w.ln_2();
    let pi2 = w.mul(&pi, &pi);
    let first = w.mul_div(&pi2, &Decimal::from(2), &Decimal::from(3));
    assert_eq!(c.dilog(&Decimal::ONE), c.round(&first));
    let second = w.mul_div(&l, &l, &Decimal::from(2));
    let third = w.div(&first, &Decimal::from(2));
    assert_eq!(c.dilog(&Decimal::new(5, 1)), c.sub(&third, &second));
    assert_eq!(c.polylog(3, &Decimal::ONE), c.apery());
    let x = Decimal::new(9375, 4);
    let square = w.mul(&x, &x);
    for n in [3, 7, 12] {
        let a = c.polylog(n, &x);
        let b = c.polylog(n, &(-&x));
        let d = c.polylog(n, &square);
        let mut target = Context::new(78)?;
        assert_eq!(
            target.add(&a, &b),
            target.div(&d, &Decimal::from(1u64 << (n - 1)))
        );
    }
    Ok(())
}

#[test]
fn near_one_and_extreme_exponents() -> Test {
    let near: Decimal = format!("0.{}", "9".repeat(1000)).parse()?;
    let mut c = Context::new(25)?;
    let mut w = Context::new(70)?;
    assert_eq!(c.polylog(1, &near), c.mul(&w.ln_10(), &Decimal::from(1000)));
    assert_eq!(c.polylog(2, &near), c.polylog(2, &Decimal::ONE));
    assert_eq!(c.polylog(3, &near), c.apery());
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    c.rounding = Rounding::Floor;
    // At either sign Li_s(x) = x + x²/2^s + O(x³) lies above x.
    for n in [1, 2, 64] {
        assert_eq!(c.polylog(n, &tiny), tiny);
        assert_eq!(c.polylog(n, &(-&tiny)), -&tiny);
    }
    assert!(
        c.clear_status()
            .contains(Status::UNDERFLOW | Status::SUBNORMAL)
    );
    c.rounding = Rounding::Ceiling;
    for n in [1, 2, 64] {
        assert_eq!(c.polylog(n, &tiny), c.next_plus(&tiny));
        assert_eq!(c.polylog(n, &(-&tiny)), c.next_plus(&(-&tiny)));
    }
    assert!(
        c.clear_status()
            .contains(Status::UNDERFLOW | Status::SUBNORMAL)
    );
    Ok(())
}

#[test]
fn domains_and_resource_limits() -> Test {
    let mut c = Context::DEFAULT;
    for x in [Decimal::ZERO, -Decimal::ZERO] {
        assert!(c.dilog(&x).total_cmp(&x).is_eq());
    }
    assert_eq!(c.polylog(3, &Decimal::NEG_INFINITY), Decimal::NEG_INFINITY);
    assert_eq!(c.dilog(&"-NaN7".parse::<Decimal>()?).to_string(), "-NaN7");
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(c.polylog(1, &Decimal::ONE), Decimal::INFINITY);
    assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
    for x in [Decimal::new(1001, 3), Decimal::INFINITY, "sNaN8".parse()?] {
        assert!(c.dilog(&x).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    assert!(c.polylog(0, &Decimal::ONE).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    c.rounding = Rounding::Ceiling;
    assert_eq!(
        c.polylog(u32::MAX, &Decimal::ONE),
        c.next_plus(&Decimal::ONE)
    );
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    for mut c in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        assert!(c.dilog(&Decimal::ONE).is_nan());
        assert_eq!(c.status(), Status::INSUFFICIENT_STORAGE);
    }
    let hard: Decimal = format!("0.{}e-500", "9".repeat(400)).parse()?;
    c.rounding = Rounding::Floor;
    assert_eq!(c.dilog(&hard), c.round(&hard));
    assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn narrow_exponents_and_sticky_flags() -> Test {
    let mut c = Context::new(4)?
        .with_exponents(-2, 2)?
        .with_rounding(Rounding::Floor)
        .with_traps(Status::INEXACT);
    c.raise(Status::DIVISION_BY_ZERO);
    assert!(c.dilog(&"1e-20".parse::<Decimal>()?).is_zero());
    assert_eq!(c.check(), Err(Status::INEXACT));
    assert!(
        c.clear_status()
            .contains(Status::DIVISION_BY_ZERO | Status::UNDERFLOW | Status::SUBNORMAL)
    );
    assert_eq!(
        c.dilog(&"-1e100".parse::<Decimal>()?),
        Decimal::NEG_INFINITY
    );
    assert_eq!(
        c.status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    Ok(())
}

#[test]
fn real_part_above_the_cut() -> Test {
    // mpmath, real part of polylog(2, x) at 75 digits.
    for (x, reference) in [
        (
            "1.00000000000000001",
            "1.64493406684822683791188097563378949008016815260989547",
        ),
        (
            "1.25",
            "2.19017701144164583233948071256309521070009214387652559",
        ),
        (
            "1.5",
            "2.37439527027248020067749976307163842396496851431381486",
        ),
        (
            "2",
            "2.46740110027233965470862274996903778382842485181019766",
        ),
        (
            "10",
            "0.536301287357862736550159769937809318933484823427923705",
        ),
    ] {
        let x: Decimal = x.parse()?;
        let expected: Decimal = reference.parse()?;
        for r in MODES {
            let mut c = Context::new(35)?.with_rounding(r);
            let mut check = c;
            assert_eq!(c.dilog_real(&x), check.round(&expected), "{x} {r:?}");
            assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
            assert!(c.dilog(&x).is_nan());
            assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        }
    }
    let mut c = Context::DEFAULT;
    assert_eq!(c.dilog_real(&Decimal::INFINITY), Decimal::NEG_INFINITY);
    Ok(())
}

#[test]
fn continued_dilog_on_both_sides_of_its_zero() -> Test {
    // Arb real-part enclosures at 120 digits. The sign is undecided at
    // the initial working precision for both inputs.
    for (x, reference) in [
        (
            "12.5951703698450161286398964948646070956542905107747667",
            "1.068130686204256022659209630699132224650010216488794e-53",
        ),
        (
            "12.5951703698450161286398964948646070956542905107747668",
            "-8.775267301143331598566397145505085264007264224314048e-54",
        ),
    ] {
        let x: Decimal = x.parse()?;
        let reference: Decimal = reference.parse()?;
        for mode in MODES {
            for mut c in [
                Context::new(12)?.with_rounding(mode),
                Context::new(8)?
                    .with_exponents(-10, 10)?
                    .with_rounding(mode),
            ] {
                let mut oracle = c;
                let expected = oracle.round(&reference);
                let got = c.dilog_real(&x);
                assert!(
                    got.total_cmp(&expected).is_eq(),
                    "{x} {mode:?}: {got} != {expected}"
                );
                assert_eq!(c.status(), oracle.status(), "{x} {mode:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn continued_dilog_preserves_special_values() -> Test {
    let mut c = Context::DEFAULT;
    let zero = -Decimal::ZERO;
    assert!(c.dilog_real(&zero).total_cmp(&zero).is_eq());
    assert_eq!(c.dilog_real(&Decimal::NEG_INFINITY), Decimal::NEG_INFINITY);
    assert_eq!(
        c.dilog_real(&"-NaN7".parse::<Decimal>()?).to_string(),
        "-NaN7"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(
        c.dilog_real(&"-sNaN8".parse::<Decimal>()?).to_string(),
        "-NaN8"
    );
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    Ok(())
}

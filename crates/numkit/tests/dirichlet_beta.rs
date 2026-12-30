//! Dirichlet beta, the nonprincipal L-function modulo four.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Up,
    Rounding::Down,
    Rounding::ZeroFiveUp,
];

#[test]
fn independent_acb_character_values() -> Test {
    let mut rows = 0;
    for line in include_str!("dirichlet_beta.txt").lines() {
        let [s, a, b]: [Decimal; 3] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "invalid fixture")?;
        let check = |mut c: Context| {
            let mut oracle = c;
            let expected = oracle.round(&a);
            assert!(expected.total_cmp(&oracle.round(&b)).is_eq());
            let result = c.dirichlet_beta(&s);
            assert_eq!(result, expected, "s={s} {c:?}");
            assert_eq!(c.status(), oracle.status(), "s={s} {c:?}");
        };
        if s <= Decimal::ZERO {
            check(Context::UNLIMITED);
        }
        for mode in MODES {
            check(Context::new(34)?.with_rounding(mode));
        }
        if s == Decimal::new(5, 1) || s == Decimal::from(3) || s == Decimal::from(215) {
            check(Context::new(96)?);
        }
        rows += 1;
    }
    assert_eq!(rows, 24);
    Ok(())
}

#[test]
fn known_constants_and_order() -> Test {
    let mut c = Context::new(48)?;
    let mut high = Context::new(72)?;
    let pi = high.pi();
    let cube = high.powi(&pi, 3);
    assert_eq!(
        c.dirichlet_beta(&Decimal::ONE),
        c.div(&pi, &Decimal::from(4))
    );
    assert_eq!(c.dirichlet_beta(&Decimal::from(2)), c.catalan());
    assert_eq!(
        c.dirichlet_beta(&Decimal::from(3)),
        c.div(&cube, &Decimal::from(32))
    );
    let mut previous = Decimal::new(5, 1);
    for s in 1..=24 {
        let x = c.dirichlet_beta(&Decimal::from(s));
        assert!(previous < x && x < Decimal::ONE);
        previous = x;
    }
    Ok(())
}

#[test]
fn tiny_and_huge_arguments() -> Test {
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    let huge: Decimal = "1e999999999999999999".parse()?;
    let mut c = Context::new(17)?.with_rounding(Rounding::Floor);
    let half = Decimal::new(5, 1);
    c.raise(Status::DIVISION_BY_ZERO);
    assert_eq!(c.dirichlet_beta(&tiny), half);
    assert_eq!(c.dirichlet_beta(&huge), c.next_minus(&Decimal::ONE));
    assert_eq!(
        c.clear_status(),
        Status::INEXACT | Status::ROUNDED | Status::DIVISION_BY_ZERO
    );
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.dirichlet_beta(&tiny), c.next_plus(&half));
    assert_eq!(c.dirichlet_beta(&huge), Decimal::ONE);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    // A subnormal destination can round half to zero. The tiny correction
    // makes the exact beta strictly greater than the midpoint.
    let mut narrow = Context::new(1)?
        .with_exponents(0, 0)?
        .with_traps(Status::INEXACT);
    assert_eq!(narrow.dirichlet_beta(&tiny), Decimal::ONE);
    assert_eq!(narrow.check(), Err(Status::INEXACT));
    Ok(())
}

#[test]
fn specials_and_limits() -> Test {
    let mut c = Context::UNLIMITED.with_traps(Status::ALL);
    for s in [Decimal::ZERO, -Decimal::ZERO] {
        assert_eq!(c.dirichlet_beta(&s), Decimal::new(5, 1));
    }
    for s in [
        "-1",
        "-3.00",
        "-259",
        "-10001",
        "-99999",
        "-1000000000000000000000000000001",
    ] {
        let zero = c.dirichlet_beta(&s.parse::<Decimal>()?);
        assert!(zero.total_cmp(&Decimal::ZERO).is_eq());
    }
    assert_eq!(c.dirichlet_beta(&Decimal::INFINITY), Decimal::ONE);
    assert_eq!(
        c.dirichlet_beta(&"-NaN7".parse::<Decimal>()?).to_string(),
        "-NaN7"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    for s in [Decimal::NEG_INFINITY, "sNaN8".parse()?] {
        assert!(c.dirichlet_beta(&s).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    for mut c in [
        Context::UNLIMITED,
        Context::new(Context::MAX_PRECISION)?,
        Context::new(Context::MAX_PRECISION - 20)?,
    ] {
        let mut trapped = c.with_traps(Status::INVALID_OPERATION);
        assert!(trapped.dirichlet_beta(&Decimal::ONE).is_nan());
        assert_eq!(trapped.check(), Ok(()));
        assert_eq!(trapped.clear_status(), Status::INSUFFICIENT_STORAGE);
        c.traps = Status::INSUFFICIENT_STORAGE;
        assert_eq!(
            c.checked(|cx| cx.dirichlet_beta(&Decimal::ONE)),
            Err(Status::INSUFFICIENT_STORAGE)
        );
    }
    let mut c = Context::DEFAULT.with_traps(Status::INVALID_OPERATION);
    for s in [
        Decimal::from(-10_000_000),
        Decimal::new(-5, 1),
        Decimal::new(-1, -1000),
        Decimal::new(-2, -1000),
    ] {
        assert!(c.dirichlet_beta(&s).is_nan());
        assert_eq!(c.check(), Ok(()));
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn rounded_euler_numbers_and_traps() -> Test {
    let mut c = Context::new(1)?;
    let s = Decimal::from(-4);
    assert_eq!(c.dirichlet_beta(&s), Decimal::from(2));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    c.rounding = Rounding::HalfUp;
    assert_eq!(c.dirichlet_beta(&s), Decimal::from(3));
    let mut narrow = Context::new(5)?
        .with_exponents(-2, 2)?
        .with_traps(Status::OVERFLOW);
    assert_eq!(
        narrow.dirichlet_beta(&Decimal::from(-10)),
        Decimal::NEG_INFINITY
    );
    assert_eq!(narrow.check(), Err(Status::OVERFLOW));
    Ok(())
}

#[test]
fn beta_one_and_three_above_former_cap() -> Test {
    let mut high = Context::new(160)?;
    let pi = high.pi();
    let quarter = high.div(&pi, &Decimal::from(4));
    let pi_cube = high.powi(&pi, 3);
    let pi_cube_32 = high.div(&pi_cube, &Decimal::from(32));

    for p in [97, 120] {
        for mode in MODES {
            let mut oracle = Context::new(p)?.with_rounding(mode);
            let expected = oracle.round(&quarter);
            let mut c = Context::new(p)?
                .with_rounding(mode)
                .with_traps(Status::INEXACT | Status::ROUNDED);
            let got = c.dirichlet_beta(&Decimal::ONE);
            assert_eq!(got, expected, "p={p} {mode:?}");
            assert_eq!(got.precision(), p);
            assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
            assert_eq!(c.check(), Err(Status::INEXACT | Status::ROUNDED));
        }
    }

    let mut oracle = Context::new(97)?;
    let expected = oracle.round(&pi_cube_32);
    let mut c = Context::new(97)?;
    assert_eq!(c.dirichlet_beta(&Decimal::from(3)), expected);
    assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn euler_beyond_former_limit_and_traps() -> Test {
    let e258_half: Decimal = "-911800276891797148555775256584607298473526496573768724584487234385168064963013710277520343389479232924889386826417297830461593915845639157474560740682060185020064688089747592210781516735262847845224710430042781494940359142296908423926415911246817478200148621882237128441918613205511702539998127897019166775310002710642426483297398097295804005445129825505554130023404544793327347995169520816033016604238380510095119256461977495082672246735336936323236550765715205e-1".parse()?;
    let e260_half: Decimal = "24884738293711759692950612320772772317457846453319538774519461845449363456574742376200389051631665793601205030327859285788040180743734780194986950592415124280494058690223214739548248147801220493242807077333016427916339411865298327641174285504518167164515603063865296077877418886615466066158377574890572875639758225414963729686859030311064081078485172321185841856884424671514146997427491988286312251882600612705955622881901556174268555047029697546889435061039251001625e-1".parse()?;

    for (n, exact) in [(-258, &e258_half), (-260, &e260_half)] {
        let s = Decimal::from(n);
        let mut unlimited = Context::UNLIMITED.with_traps(Status::ALL);
        assert_eq!(unlimited.dirichlet_beta(&s), *exact);
        assert_eq!(unlimited.status(), Status::EMPTY);
        for mode in MODES {
            let mut oracle = Context::new(40)?.with_rounding(mode);
            let expected = oracle.round(exact);
            let mut c = Context::new(40)?
                .with_rounding(mode)
                .with_traps(Status::INEXACT);
            assert_eq!(c.dirichlet_beta(&s), expected, "n={n} {mode:?}");
            assert_eq!(c.status(), oracle.status());
            assert_eq!(c.check(), Err(Status::INEXACT));
        }
    }

    let mut narrow = Context::new(20)?
        .with_exponents(-100, 100)?
        .with_traps(Status::OVERFLOW);
    assert_eq!(
        narrow.dirichlet_beta(&Decimal::from(-258)),
        Decimal::NEG_INFINITY
    );
    assert_eq!(narrow.check(), Err(Status::OVERFLOW));
    Ok(())
}

#[test]
fn hard_midpoint_resolves_past_former_work_cap() -> Test {
    // The independent enclosure places beta(s) less than 10^-280 below
    // 0.75, a midpoint at one digit. Doubling past 256 resolves it.
    let s: Decimal = include_str!("dirichlet_beta_hard.txt").trim().parse()?;
    for mode in MODES {
        let mut c = Context::new(1)?.with_rounding(mode);
        let expected = if matches!(mode, Rounding::Ceiling | Rounding::Up) {
            Decimal::new(8, 1)
        } else {
            Decimal::new(7, 1)
        };
        assert_eq!(c.dirichlet_beta(&s), expected, "{mode:?}");
        assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn one_sided_shortcuts_and_boundaries() -> Test {
    // Large integer and extreme positive orders decide below 1 in O(1)
    // without expanding 3^s.
    for s in [
        Decimal::from(10_000),
        Decimal::from(1_000_000_000_000_000u64),
        "1e999999999999999999".parse()?,
    ] {
        for mode in MODES {
            let mut c = Context::new(100)?
                .with_rounding(mode)
                .with_traps(Status::INEXACT);
            let got = c.dirichlet_beta(&s);
            let expected = if matches!(
                mode,
                Rounding::Floor | Rounding::Down | Rounding::ZeroFiveUp
            ) {
                c.next_minus(&Decimal::ONE)
            } else {
                Decimal::ONE
            };
            assert_eq!(got, expected, "s={s} {mode:?}");
            assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
            assert_eq!(c.check(), Err(Status::INEXACT));
        }
    }

    // Near-1 boundary at p = 20: threshold is 2.1 * 21 = 44.1.
    let mut high = Context::new(60)?;
    for s in [
        Decimal::from(42),
        Decimal::from(44),
        Decimal::new(441, 1),
        Decimal::from(45),
    ] {
        let reference = high.dirichlet_beta(&s);
        for mode in MODES {
            let mut oracle = Context::new(20)?.with_rounding(mode);
            let expected = oracle.round(&reference);
            let mut c = Context::new(20)?.with_rounding(mode);
            assert_eq!(c.dirichlet_beta(&s), expected, "s={s} {mode:?}");
            assert_eq!(c.status(), oracle.status());
        }
    }

    // Near-1/2 boundary at p = 10: cutoff is adjusted < -11 (s < 1e-11).
    let mut high = Context::new(50)?;
    for s in ["9e-12", "1e-11", "1e-10", "2e-10"] {
        let s: Decimal = s.parse()?;
        let reference = high.dirichlet_beta(&s);
        for mode in MODES {
            let mut oracle = Context::new(10)?.with_rounding(mode);
            let expected = oracle.round(&reference);
            let mut c = Context::new(10)?.with_rounding(mode);
            assert_eq!(c.dirichlet_beta(&s), expected, "s={s} {mode:?}");
            assert_eq!(c.status(), oracle.status());
        }
    }

    // Subnormal destination at emin = 0, p = 1 where 1/2 is a midpoint
    // and 1 - 3^(-s) lies in (0, 1).
    let small: Decimal = "1e-3".parse()?;
    let near_one: Decimal = "4.2".parse()?;
    let subnormal_flags =
        Status::SUBNORMAL | Status::UNDERFLOW | Status::INEXACT | Status::ROUNDED;
    for mode in MODES {
        let mut narrow = Context::new(1)?
            .with_exponents(0, 0)?
            .with_rounding(mode)
            .with_traps(Status::INEXACT);
        let expected_small = if matches!(mode, Rounding::Floor | Rounding::Down) {
            Decimal::ZERO
        } else {
            Decimal::ONE
        };
        assert_eq!(
            narrow.dirichlet_beta(&small),
            expected_small,
            "small {mode:?}"
        );
        assert_eq!(narrow.check(), Err(Status::INEXACT));
        assert_eq!(
            narrow.clear_status(),
            if expected_small.is_zero() {
                subnormal_flags | Status::CLAMPED
            } else {
                subnormal_flags
            }
        );

        let expected_one = if matches!(mode, Rounding::Floor | Rounding::Down) {
            Decimal::ZERO
        } else {
            Decimal::ONE
        };
        assert_eq!(
            narrow.dirichlet_beta(&near_one),
            expected_one,
            "near_one {mode:?}"
        );
        assert_eq!(narrow.check(), Err(Status::INEXACT));
        assert_eq!(
            narrow.clear_status(),
            if expected_one.is_zero() {
                subnormal_flags | Status::CLAMPED
            } else {
                subnormal_flags
            }
        );
    }

    // Normal one-digit boundaries at p = 1, emin = -1.
    let small_normal: Decimal = "9e-3".parse()?;
    for mode in MODES {
        let mut normal = Context::new(1)?
            .with_exponents(-1, 0)?
            .with_rounding(mode);
        let expected_small = if matches!(
            mode,
            Rounding::Ceiling | Rounding::Up | Rounding::ZeroFiveUp
        ) {
            Decimal::new(6, 1)
        } else {
            Decimal::new(5, 1)
        };
        assert_eq!(
            normal.dirichlet_beta(&small_normal),
            expected_small,
            "normal small {mode:?}"
        );
        assert_eq!(normal.clear_status(), Status::INEXACT | Status::ROUNDED);

        let expected_one = if matches!(
            mode,
            Rounding::Floor | Rounding::Down | Rounding::ZeroFiveUp
        ) {
            Decimal::new(9, 1)
        } else {
            Decimal::ONE
        };
        assert_eq!(
            normal.dirichlet_beta(&near_one),
            expected_one,
            "normal near_one {mode:?}"
        );
        assert_eq!(normal.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

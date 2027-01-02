//! Context norms round the exact root once, in the context's direction.
#![cfg(feature = "apd")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

fn inexact() -> Status {
    Status::INEXACT | Status::ROUNDED
}

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Down,
    Rounding::Up,
    Rounding::Ceiling,
    Rounding::Floor,
    Rounding::ZeroFiveUp,
];

/// Check `hypot` and every placement of the zero in `hypot3`.
fn check(p: usize, mode: Rounding, [x, y]: [&str; 2], want: &str, flags: Status) -> Test {
    let (x, y, zero) = (x.parse()?, y.parse()?, Decimal::ZERO);
    let cx = Context::new(p)?.with_rounding(mode);
    for swap in [false, true] {
        let (x, y): (&Decimal, &Decimal) = if swap { (&y, &x) } else { (&x, &y) };
        let mut c = cx;
        assert_eq!(
            c.hypot(x, y).to_string(),
            want,
            "hypot({x}, {y}) {p} {mode:?}"
        );
        assert_eq!((c.status(), c.rounding), (flags, mode));
        for [a, b, d] in [[x, y, &zero], [x, &zero, y], [&zero, x, y]] {
            let mut c = cx;
            let z = c.hypot3(a, b, d);
            assert_eq!(
                z,
                want.parse::<Decimal>()?,
                "hypot3({a}, {b}, {d}) {p} {mode:?}"
            );
            assert_eq!((c.status(), c.rounding), (flags, mode));
        }
    }
    Ok(())
}

/// The exact norm of 1.5 and 2 is the midpoint 2.5.
#[test]
fn ties() -> Test {
    for (mode, want) in MODES
        .into_iter()
        .zip(["2", "3", "2", "3", "2", "2", "3", "3", "2", "2"])
    {
        check(1, mode, ["1.5", "-2"], want, inexact())?;
        check(1, mode, ["-2.5", "0"], want, inexact())?;
        check(2, mode, ["1.5", "2"], "2.5", Status::EMPTY)?;
    }
    Ok(())
}

/// A zero, a small and an unreachably small second operand agree on the
/// neighbours of 1.234567. A nonzero one also moves an exact result up.
#[test]
fn small_second_operand() -> Test {
    for mode in MODES {
        let up = matches!(mode, Rounding::Up | Rounding::Ceiling);
        let nearest = !up
            && !matches!(
                mode,
                Rounding::Down | Rounding::Floor | Rounding::ZeroFiveUp
            );
        // Rounding zero-five-up increments a final zero or five.
        let above = up || mode == Rounding::ZeroFiveUp;
        for y in ["0", "1E-9", "-1E-30", "1E-5000"] {
            check(
                5,
                mode,
                ["1.234567", y],
                if above || nearest { "1.2346" } else { "1.2345" },
                inexact(),
            )?;
        }
        for y in ["1E-9", "1E-5000"] {
            check(
                5,
                mode,
                ["1", y],
                if above { "1.0001" } else { "1.0000" },
                inexact(),
            )?;
            // 1.00005 is a midpoint, so any excess breaks the tie upwards.
            let above = above || nearest;
            check(
                5,
                mode,
                ["1.00005", y],
                if above { "1.0001" } else { "1.0000" },
                inexact(),
            )?;
        }
    }
    Ok(())
}

/// Compare with a directed root of the exact sum of squares.
#[test]
fn exact_sums() -> Test {
    let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
    let mut next = |n: u64| {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed % n
    };
    let mut wide = Context::new(1000)?;
    for _ in 0..4000 {
        let mut v = [const { Decimal::ZERO }; 3];
        for x in &mut v {
            let digits = u32::try_from(next(19))?;
            let m = i128::from(next(10_u64.pow(digits)));
            let m = if next(2) == 0 { m } else { -m };
            let scale = if next(8) == 0 { next(180) } else { next(12) };
            *x = Decimal::new(m, i32::try_from(scale)?);
        }
        let [x, y, z] = &v;
        let mut sum = wide.mul(x, x);
        for a in [y, z] {
            let square = wide.mul(a, a);
            sum = wide.add(&sum, &square);
            assert_eq!(wide.status() & Status::INEXACT, Status::EMPTY);
            let p = usize::try_from(next(24))? + 1;
            let mut cx = Context::new(p)?;
            if next(3) == 0 {
                cx = cx.with_exponents(-6, 6)?.with_clamp(next(2) == 0);
            }
            for mode in MODES {
                let mut c = cx.with_rounding(mode);
                let got = if core::ptr::eq(a, y) {
                    c.hypot(x, y)
                } else {
                    c.hypot3(x, y, z)
                };
                let mut d = cx;
                let want = d.sqrt_round(&sum, mode);
                assert_eq!(got, want, "{v:?} {p} {mode:?}");
                let kinds = Status::INEXACT | Status::OVERFLOW | Status::UNDERFLOW;
                assert_eq!(c.status() & kinds, d.status() & kinds, "{v:?} {p} {mode:?}");
            }
        }
    }
    Ok(())
}

fn compare_hypot_with_root(cx: Context, x: &Decimal, y: &Decimal) {
    let mut exact = Context::UNLIMITED;
    let xx = exact.mul(x, x);
    let yy = exact.mul(y, y);
    let sum = exact.add(&xx, &yy);
    assert_eq!(exact.status(), Status::EMPTY);
    for mode in MODES {
        let mut norm = cx.with_rounding(mode);
        let mut root = norm;
        let got = norm.hypot(x, y);
        let want = root.sqrt_round(&sum, mode);
        assert_eq!(
            (got.to_string(), norm.status()),
            (want.to_string(), root.status()),
            "hypot({x}, {y}) at {cx:?}, {mode:?}"
        );
    }
}

#[test]
fn hypot_prefix_boundaries() -> Test {
    // With equal coordinates the prefix radius is sqrt(2) times the
    // truncated coordinate. The two cases per precision have q mod half
    // equal to half - 3 and half - 2 respectively. The discarded digits
    // increase the radius past q + 2, crossing the boundary only in the
    // second case.
    for (p, inputs) in [
        (16, ["2000000000000000.2799", "2000000000000000.6399"]),
        (17, ["20000000000000000.016899", "20000000000000002.845399"]),
        (
            34,
            [
                "2000000000000000000000000000000000.24199",
                "2000000000000000000000000000000002.36399",
            ],
        ),
        (
            35,
            [
                "20000000000000000000000000000000000.6499",
                "20000000000000000000000000000000001.7199",
            ],
        ),
    ] {
        for input in inputs {
            let x: Decimal = input.parse()?;
            compare_hypot_with_root(Context::new(p)?, &x, &-&x);
        }
    }

    let three = "3.000".parse()?;
    let zeros = format!("3.{}", "0".repeat(128)).parse()?;
    for p in [7, 16, 17, 25, 34, 35] {
        let cx = Context::new(p)?;
        let power = 10_i128.pow(u32::try_from(p - 1)?);
        let base = 2 * power + 10;
        // An exact 3-4-5 triangle scaled to radii on an integer and on
        // a midpoint. Move one leg just far enough to break exact ties.
        let epsilon = Decimal::new(1, i32::try_from(p + 8)?);
        for tenth in [2 * base, 2 * base + 1] {
            let x = Decimal::new(3 * tenth, 1);
            let y = Decimal::new(-4 * tenth, 1);
            for x in [&x - &epsilon, x.clone(), &x + &epsilon] {
                compare_hypot_with_root(cx, &x, &y);
            }
        }
        // Revisit both exact radii with legs whose nonzero tails extend
        // below the grid. These two unit legs come from (3 + 4i)^8 / 5^8.
        let mut exact = Context::UNLIMITED;
        for radius in [Decimal::from(base), Decimal::new(2 * base + 1, 1)] {
            let x = exact.mul(&Decimal::new(42_197_248, 8), &radius);
            let y = exact.mul(&Decimal::new(90_660_864, 8), &radius);
            compare_hypot_with_root(cx, &x, &y);
        }
        for x in [&three, &zeros] {
            compare_hypot_with_root(cx, x, &Decimal::from(-4));
        }

        let cx = cx.with_exponents(-2, 2)?.with_clamp(true);
        let x = Decimal::new(6, 3);
        let y = Decimal::new(-8, 3);
        // The radius lies below, on, or above Emin before rounding.
        for x in [&x - &epsilon, x.clone(), &x + &epsilon] {
            compare_hypot_with_root(cx, &x, &y);
        }
        let p = i32::try_from(p)?;
        let y = Decimal::new(1, p + 12);
        for x in [Decimal::new(10 * power - 5, p + 2), Decimal::new(5, p + 2)] {
            compare_hypot_with_root(cx, &x, &y);
        }
        let x = Decimal::new(100 * power - 5, p - 2);
        for x in [&x - &epsilon, x.clone(), &x + &epsilon] {
            compare_hypot_with_root(cx, &x, &y);
        }
    }
    Ok(())
}

#[test]
fn hypot_wide_operands() -> Test {
    let mut seed = 0x9e37_79b9_7f4a_7c15_u64;
    let mut operand = |digits, exp| {
        let text = (0..digits)
            .map(|i| {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                char::from(if i == 0 {
                    b'1' + (seed % 9) as u8
                } else {
                    b'0' + (seed % 10) as u8
                })
            })
            .collect::<String>();
        format!("{text}e{exp}").parse::<Decimal>()
    };
    for p in [1, 7, 16, 17, 18, 25, 34, 35, 36] {
        let cx = Context::new(p)?;
        let long: Decimal = "9".repeat(1024).parse()?;
        compare_hypot_with_root(cx, &long, &-&long);
        for digits in [p, p + 5, 240, 1024] {
            let exp = -i64::try_from(digits)?;
            let x = operand(digits, exp)?;
            for gap in [0, 3, 24, 100] {
                let y = operand(digits, exp - gap)?;
                compare_hypot_with_root(cx, &-&x, &y);
            }
        }
    }
    Ok(())
}

/// The General Decimal Arithmetic square root ignores the context mode.
#[test]
fn square_root_stays_half_even() -> Test {
    for mode in MODES {
        let mut c = Context::new(5)?.with_rounding(mode);
        assert_eq!(c.sqrt(&Decimal::from(2)).to_string(), "1.4142");
        assert_eq!(c.sqrt(&Decimal::from(3)).to_string(), "1.7321");
    }
    Ok(())
}

#[test]
fn exact_norms_and_unaddressable_scale_gaps() -> Test {
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    let mut exact = Context::UNLIMITED;
    assert_eq!(
        exact.hypot(&Decimal::from(3), &Decimal::from(4)),
        Decimal::from(5)
    );
    assert_eq!(
        exact.hypot3(&Decimal::from(3), &Decimal::from(-4), &Decimal::from(12)),
        Decimal::from(13)
    );
    assert_eq!(exact.clear_status(), Status::EMPTY);
    assert!(exact.hypot(&Decimal::ONE, &tiny).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(exact.hypot3(&Decimal::ONE, &Decimal::ZERO, &tiny).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);

    // sqrt(1 + tiny^2) is strictly above one and below its next neighbor.
    for (mode, expected) in [
        (Rounding::Floor, Decimal::ONE),
        (Rounding::Ceiling, Decimal::new(1001, 3)),
    ] {
        let mut cx = Context::new(4)?.with_rounding(mode);
        assert_eq!(cx.hypot(&Decimal::ONE, &tiny), expected);
        assert_eq!(cx.clear_status(), inexact());
        assert_eq!(cx.hypot3(&Decimal::ONE, &Decimal::ZERO, &tiny), expected);
        assert_eq!(cx.clear_status(), inexact());
    }
    Ok(())
}

#[test]
fn norm_special_values() -> Test {
    let zero = Decimal::ZERO;
    let signal: Decimal = "-sNaN42".parse()?;
    let quiet: Decimal = "NaN19".parse()?;
    let inf = -Decimal::INFINITY;
    let mut cx = Context::new(4)?;
    assert_eq!(cx.hypot(&inf, &signal).to_string(), "-NaN42");
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert_eq!(cx.hypot3(&quiet, &inf, &signal).to_string(), "-NaN42");
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert_eq!(cx.hypot(&quiet, &inf), Decimal::INFINITY);
    assert_eq!(cx.hypot3(&quiet, &zero, &inf), Decimal::INFINITY);
    assert_eq!(cx.hypot(&quiet, &zero).to_string(), "NaN19");
    assert_eq!(cx.hypot3(&zero, &quiet, &zero).to_string(), "NaN19");
    let norm = cx.hypot3(&-&zero, &zero, &-&zero);
    assert!(norm.is_zero() && !norm.is_sign_negative());
    assert_eq!(cx.clear_status(), Status::EMPTY);
    Ok(())
}

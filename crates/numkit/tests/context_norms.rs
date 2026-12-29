//! Context norms round the exact root once, in the context's direction.
#![cfg(feature = "alloc")]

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

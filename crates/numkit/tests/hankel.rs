//! Integer-order Hankel functions with independent complex K references.
#![cfg(feature = "special")]

use numkit::{Complex, Context, Decimal as D, Rounding, Status};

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

fn rounded(mut cx: Context, lo: &D, hi: &D) -> (D, Status) {
    let a = cx.round(lo);
    let flags = cx.clear_status();
    assert!(a.total_cmp(&cx.round(hi)).is_eq());
    assert_eq!(cx.status(), flags);
    (a, flags)
}

#[test]
fn acb_bounds_in_all_modes() -> Test {
    let mut count = 0;
    for row in include_str!("hankel.txt").lines() {
        let (order, rest) = row.split_once(' ').ok_or("missing order")?;
        let n: i32 = order.parse()?;
        let [x, rl, rh, il, ih]: [D; 5] = rest
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "invalid fixture")?;
        let mut check = |cx: Context| {
            let (re, real_flags) = rounded(cx, &rl, &rh);
            for second in [false, true] {
                // Negate the reference interval before rounding either endpoint.
                let (im, imag_flags) = if second {
                    rounded(cx, &-&ih, &-&il)
                } else {
                    rounded(cx, &il, &ih)
                };
                let mut work = cx;
                let got = if second {
                    work.hankel_2(n, &x)
                } else {
                    work.hankel_1(n, &x)
                };
                assert!(
                    got.re.total_cmp(&re).is_eq() && got.im.total_cmp(&im).is_eq(),
                    "n={n} x={x} second={second} {cx:?} got {got:?}, expected ({re},{im})"
                );
                assert_eq!(work.status(), real_flags | imag_flags);
                count += 1;
            }
        };
        for mode in MODES {
            check(Context::new(40)?.with_rounding(mode));
        }
        if x == D::from(64) || x == D::from(672) {
            check(Context::new(256)?);
        }
    }
    assert_eq!(count, 486);
    Ok(())
}

#[test]
fn reflected_rounding_and_sticky_extremes() -> Test {
    let mut cx = Context::new(3)?.with_rounding(Rounding::Ceiling);
    let h = cx.hankel_1(0, &D::ONE);
    let g = cx.hankel_2(0, &D::ONE);
    assert_eq!(h.im, D::new(883, 4));
    assert_eq!(g.im, D::new(-882, 4));
    assert_eq!(h.re, g.re);
    assert_eq!(cx.rounding, Rounding::Ceiling);
    let tiny: D = "1e-1000".parse()?;
    let mut up = Context::new(8)?
        .with_rounding(Rounding::Ceiling)
        .with_exponents(-4, 4)?
        .with_traps(Status::OVERFLOW);
    up.raise(Status::DIVISION_BY_ZERO);
    let mut down = up.with_rounding(Rounding::Floor);
    let h = up.hankel_2(1, &tiny);
    let g = down.hankel_2(1, &tiny);
    assert_eq!(h.im, D::INFINITY);
    assert_eq!(g.im, D::new(99999999, 3));
    assert_eq!(h.re, up.next_plus(&D::ZERO));
    assert!(g.re.is_zero() && !g.re.is_sign_negative());
    for c in [up, down] {
        assert!(c.status().contains(
            Status::OVERFLOW | Status::UNDERFLOW | Status::INEXACT | Status::DIVISION_BY_ZERO
        ));
        assert_eq!(c.check(), Err(Status::OVERFLOW));
    }
    Ok(())
}

#[test]
fn parity_and_right_hand_limits() -> Test {
    let mut cx = Context::new(24)?;
    for n in [0, 1, 2, 13, 64] {
        let a = cx.hankel_1(n, &D::from(3));
        let b = cx.hankel_2(n, &D::from(3));
        assert_eq!(a.re, b.re);
        assert_eq!(a.im, -b.im);
        let reflected = cx.hankel_1(-n, &D::from(3));
        assert_eq!(reflected, if n % 2 == 0 { a } else { -a });
    }
    cx.clear_status();
    for n in [0, 1, -1, -2, i32::MIN] {
        let flip = n < 0 && n % 2 != 0;
        for x in [D::ZERO, -D::ZERO, D::INFINITY] {
            let a = cx.hankel_1(n, &x);
            let b = cx.hankel_2(n, &x);
            let re = if n == 0 && x.is_zero() {
                D::ONE
            } else {
                D::ZERO.with_sign(flip)
            };
            let im = if x.is_zero() {
                D::INFINITY.with_sign(!flip)
            } else {
                D::ZERO.with_sign(flip)
            };
            assert!(a.re.total_cmp(&re).is_eq());
            assert!(b.re.total_cmp(&re).is_eq());
            assert!(a.im.total_cmp(&im).is_eq());
            assert!(b.im.total_cmp(&-im).is_eq());
            assert_eq!(
                cx.clear_status(),
                if x.is_zero() {
                    Status::DIVISION_BY_ZERO
                } else {
                    Status::EMPTY
                }
            );
        }
    }
    Ok(())
}

fn nan_pair(value: Complex<D>) {
    assert!(value.re.is_nan() && value.im.is_nan());
    assert!(value.re.total_cmp(&value.im).is_eq());
}

#[test]
fn invalid_arguments_nan_payloads_and_resource_limits() -> Test {
    let mut cx = Context::DEFAULT;
    for x in [-D::ONE, D::NEG_INFINITY] {
        nan_pair(cx.hankel_1(3, &x));
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        nan_pair(cx.hankel_2(3, &x));
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    for (text, expected, flags) in [
        ("-NaN7", "-NaN7", Status::EMPTY),
        ("sNaN5", "NaN5", Status::INVALID_OPERATION),
    ] {
        let x: D = text.parse()?;
        for value in [cx.hankel_1(0, &x), cx.hankel_2(0, &x)] {
            assert_eq!(value.re.to_string(), expected);
            nan_pair(value);
        }
        assert_eq!(cx.clear_status(), flags);
    }
    for n in [65, -65, i32::MIN] {
        nan_pair(cx.hankel_1(n, &D::ONE));
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for x in ["1e1572865".parse::<D>()?, "1e-1001".parse()?] {
        nan_pair(cx.hankel_2(1, &x));
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for mut c in [Context::UNLIMITED, Context::new(257)?] {
        nan_pair(c.hankel_2(1, &D::ONE));
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

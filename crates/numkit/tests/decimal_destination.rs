//! Compare reusable operations against the returning API, including status.
#![allow(clippy::unwrap_used, reason = "test literals and valid contexts")]

use core::cmp::Ordering;

use numkit::{BigUint, Context, Decimal, Rounding, Scratch, Status};

const ROUNDING_MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Ceiling,
    Rounding::Floor,
    Rounding::ZeroFiveUp,
    Rounding::Down,
    Rounding::Up,
];

fn check(
    out: &mut Decimal,
    scratch: &mut Scratch,
    ctx: Context,
    x: &Decimal,
    y: &Decimal,
    z: &Decimal,
) {
    #[cfg(has_allocator_api)]
    let allocator = std::alloc::System;
    #[cfg(has_allocator_api)]
    let mut custom = Decimal::zero_in(&allocator);
    #[cfg(has_allocator_api)]
    let mut work = Scratch::new_in(&allocator);
    macro_rules! compare {
        ($method:ident, $into:ident, $($arg:ident),+ $(; $extra:ident)?) => {{
            let mut a = ctx;
            let mut b = ctx;
            let expected = a.$method($($arg),+);
            #[cfg(has_allocator_api)]
            {
                let mut c=ctx;
                $(let $arg=&$arg.clone_in(&allocator);)+
                $(let $extra=&mut work;)?
                let result=c.$into(&mut custom,$($arg),+ $(,$extra)?);
                assert_eq!(expected.total_cmp(result),Ordering::Equal,
                    "{} {ctx:?} {x} {y} {z} custom {result} vs {expected}",stringify!($method));
                assert_eq!(a.status(),c.status(),"{} {ctx:?} {x} {y} {z}",stringify!($method));
            }
            let result = b.$into(out, $($arg),+ $(, $extra)?);
            assert_eq!(
                expected.total_cmp(result),
                Ordering::Equal,
                "{} {ctx:?} {x} {y} {z} returned {result} vs {expected}",
                stringify!($method),
            );
            assert_eq!(
                a.status(),
                b.status(),
                "{} {ctx:?} {x} {y} {z}",
                stringify!($method),
            );
        }}
    }
    compare!(add, add_into, x, y);
    compare!(sub, sub_into, x, y);
    compare!(mul, mul_into, x, y);
    compare!(mul, mul_into_with_scratch, x, y; scratch);
    compare!(div, div_into, x, y);
    compare!(div, div_into_with_scratch, x, y; scratch);
    compare!(rem, rem_into, x, y);
    compare!(rem, rem_into_with_scratch, x, y; scratch);
    compare!(round, round_into, x);
    compare!(fma, fma_into, x, y, z);
    compare!(fma, fma_into_with_scratch, x, y, z; scratch);
}

#[test]
fn reuse_with_changing_widths_and_rounding() {
    let mut dst = Decimal::ZERO;
    let mut scratch = Scratch::new();
    let mut state = 526758u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let mut operand = |width: usize, e: i32| {
        let mut s = String::from(if next() % 2 == 0 { "8" } else { "-6" });
        for _ in 1..width {
            s.push(char::from(b'0' + (next() % 10) as u8));
        }
        format!("{s}E{e}").parse::<Decimal>().unwrap()
    };
    for mode in ROUNDING_MODES {
        for p in [1, 16, 34, 38, 39, 40, 57, 100, 317] {
            for gap in [-22, -19, -5, -1, 0, 1, 5, 19, 20, 65] {
                let mut ctx = Context::new(p).unwrap().with_rounding(mode);
                if gap % 2 == 0 {
                    ctx = ctx.with_exponents(-80, 80).unwrap().with_clamp(true);
                }
                for (m, n) in [(p, p), (34, 39), (100, 1), (19, 95), (115, 76), (2, 3)] {
                    let x = operand(m, gap);
                    let y = operand(n, 0);
                    let z = operand(n, -3);
                    check(&mut dst, &mut scratch, ctx, &x, &y, &z);
                }
            }
        }
    }
}

#[test]
fn rounded_prefix_matches_full_coefficient() {
    use numkit::MAX_EXPONENT;

    let mut out = Decimal::ZERO;
    for p in [3, 16, 37, 38, 39, 57, 58, 90] {
        let ctx = Context::new(p)
            .unwrap()
            .with_exponents(-20, 20)
            .unwrap()
            .with_clamp(true);
        for (digit, drop, guard, low) in [
            ("2", 1, "5", ""),
            ("5", 18, "5", ""),
            ("5", 19, "0", ""),
            ("2", 20, "5", "1"),
            ("9", 39, "4", "1"),
            ("5", 57, "0", ""),
            ("9", 77, "5", ""),
        ] {
            let digits = format!(
                "{}{guard}{}{low}",
                digit.repeat(p),
                "0".repeat(drop - 1 - low.len())
            );
            for adjusted in [-MAX_EXPONENT, -22, -21, -20, 20, 21, MAX_EXPONENT] {
                let exp = (adjusted - (p + drop) as i64 + 1).max(-MAX_EXPONENT);
                for sign in ["", "-"] {
                    let x = format!("{sign}{digits}e{exp}").parse::<Decimal>().unwrap();
                    for mode in ROUNDING_MODES {
                        let mut cx = ctx.with_rounding(mode);
                        let mut full = cx;
                        let expected = full.finish_coefficient(
                            x.is_sign_negative(),
                            x.clone().into_coefficient(),
                            exp,
                            false,
                        );
                        cx.round_into(&mut out, &x);
                        assert!(
                            out.total_cmp(&expected).is_eq(),
                            "{x}, p={p}, {mode:?}: {out} != {expected}"
                        );
                        assert_eq!(cx.status(), full.status(), "{x}, p={p}, {mode:?}");
                    }
                }
            }
        }
    }
}

#[test]
fn round_prefix_ties_and_zero_tails() {
    let head = "2".repeat(34);
    let rounded = Status::ROUNDED;
    let inexact = rounded | Status::INEXACT;
    let mut cx = Context::new(34).unwrap();
    let mut out = Decimal::ZERO;
    for (tail, increment, flags) in [
        ("0".repeat(93), false, rounded),
        (format!("5{}", "0".repeat(92)), false, inexact),
        // The lone nonzero is in the partially discarded decimal word.
        (
            format!("5{}1{}", "0".repeat(15), "0".repeat(76)),
            true,
            inexact,
        ),
        (format!("5{}1", "0".repeat(91)), true, inexact),
    ] {
        let x = format!("{head}{tail}e-93").parse::<Decimal>().unwrap();
        let expected = Decimal::from(head.parse::<u128>().unwrap() + u128::from(increment));
        cx.round_into(&mut out, &x);
        assert!(out.total_cmp(&expected).is_eq(), "{x}: {out} != {expected}");
        assert_eq!(cx.clear_status(), flags);

        let mut exact = Context::UNLIMITED;
        exact.round_into(&mut out, &x);
        assert!(out.total_cmp(&x).is_eq());
        assert!(exact.status().is_empty());
    }
}

#[test]
fn round_prefix_at_etiny_avoids_a_second_rounding() {
    let mut cx = Context::new(70).unwrap().with_exponents(-20, 20).unwrap();
    let mut out = Decimal::ZERO;
    for (low, expected) in [(0, "1.2e-88"), (1, "1.3e-88")] {
        let x = format!("125{}{low}e-214", "0".repeat(123))
            .parse::<Decimal>()
            .unwrap();
        let expected = expected.parse::<Decimal>().unwrap();
        cx.round_into(&mut out, &x);
        assert!(out.total_cmp(&expected).is_eq(), "{x}: {out} != {expected}");
        assert_eq!(
            cx.clear_status(),
            Status::ROUNDED | Status::INEXACT | Status::SUBNORMAL | Status::UNDERFLOW
        );
    }
}

#[test]
fn exact_specials_cancellation_and_tiny_results() {
    let mut out = Decimal::ZERO;
    let mut scratch = Scratch::new();
    let big = "9".repeat(96);
    let values = [
        "-0.00",
        "0",
        "1",
        "-2",
        "3",
        "1E-920",
        "sNaN12",
        "NaN",
        "Infinity",
        "-Infinity",
        &big,
        &format!("-{big}"),
        &format!("{big}E-120"),
    ]
    .map(|s| s.parse::<Decimal>().unwrap());
    for ctx in [
        Context::DECIMAL128,
        Context::UNLIMITED,
        Context::new(40)
            .unwrap()
            .with_exponents(-10, 10)
            .unwrap()
            .with_rounding(Rounding::Floor),
        Context::DEFAULT,
    ] {
        for x in &values {
            for y in &values {
                check(&mut out, &mut scratch, ctx, x, y, &-x);
            }
        }
    }
    let mut ctx = Context::new(100).unwrap();
    let x = big.parse::<Decimal>().unwrap();
    ctx.add_into(&mut out, &x, &Decimal::ONE);
    assert_eq!(out, ctx.add(&x, &Decimal::ONE));
}

#[test]
fn maximum_precision_keeps_compact_sums_and_neighbors() -> Result<(), Box<dyn std::error::Error>> {
    let mut cx = Context::new(Context::MAX_PRECISION)?;
    let zero = Decimal::ZERO;
    let least = Decimal::from_parts(false, 1u8.into(), cx.etiny())?;
    let twice = Decimal::from_parts(false, 2u8.into(), cx.etiny())?;

    assert_eq!(
        cx.sub(&Decimal::new(15, 1), &Decimal::new(5, 1)),
        Decimal::ONE
    );
    let padded: Decimal = format!("1{}1", "0".repeat(79)).parse()?;
    assert_eq!(cx.add(&Decimal::new(1, -80), &Decimal::ONE), padded);
    assert_eq!(cx.clear_status(), Status::EMPTY);
    assert_eq!(cx.add(&zero, &least), least);
    assert_eq!(cx.clear_status(), Status::SUBNORMAL);
    assert_eq!(cx.sub(&least, &zero), least);
    assert_eq!(cx.clear_status(), Status::SUBNORMAL);
    assert_eq!(cx.sub(&zero, &least), -&least);
    assert_eq!(cx.clear_status(), Status::SUBNORMAL);

    assert_eq!(cx.next_plus(&zero), least);
    assert_eq!(cx.next_minus(&zero), -&least);
    assert_eq!(cx.next_plus(&least), twice);
    assert_eq!(cx.next_minus(&least), zero);
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn unavailable_alignment_signals_storage_failure() -> Result<(), Box<dyn std::error::Error>> {
    // The rounded alignment needs about MAX_PRECISION decimal digits.
    // On 32-bit targets this particular width may fit in memory.
    let rounded = if cfg!(target_pointer_width = "64") {
        Some(Context::new(Context::MAX_PRECISION)?)
    } else {
        None
    };
    let half = Decimal::new(5, 1);
    for mut cx in [Context::UNLIMITED].into_iter().chain(rounded) {
        for exponent in [-numkit::MAX_EXPONENT, numkit::MAX_EXPONENT] {
            let shape = Decimal::from_parts(false, 1u8.into(), exponent)?;
            let mut out = Decimal::ONE;
            assert!(cx.add_into(&mut out, &half, &shape).is_nan());
            assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
            assert!(cx.sub(&half, &shape).is_nan());
            assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
            #[cfg(feature = "special")]
            {
                assert!(cx.hurwitz_zeta(&Decimal::ZERO, &shape).is_nan());
                assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
            }
        }
    }
    Ok(())
}

#[test]
fn transform_products_with_reused_destinations() {
    let mut out = Decimal::ZERO;
    let mut scratch = Scratch::new();
    for n in [512, 833, 863, 1024, 1025, 1086, 1281, 1280, 576, 513, 37] {
        let x =
            Decimal::from_decimal_limbs(false, &vec![9_999_999_999_999_999_999; n], -7).unwrap();
        let y = Decimal::from_decimal_limbs(true, &vec![7_654_321_098_765_432_109; n], 4).unwrap();
        let mut exact = Context::UNLIMITED;
        let expected = exact.mul(&x, &y);
        assert_eq!(expected.coefficient(), x.coefficient() * y.coefficient());
        let cancel = -&expected;
        for mode in [
            Rounding::HalfEven,
            Rounding::HalfUp,
            Rounding::HalfDown,
            Rounding::HalfCeiling,
            Rounding::HalfFloor,
            Rounding::Ceiling,
            Rounding::Floor,
            Rounding::ZeroFiveUp,
            Rounding::Down,
            Rounding::Up,
        ] {
            let mut control = Context::new(43).unwrap().with_rounding(mode);
            let mut destination = control;
            let product = control.mul(&x, &y);
            assert_eq!(
                destination
                    .mul_into_with_scratch(&mut out, &x, &y, &mut scratch)
                    .total_cmp(&product),
                Ordering::Equal
            );
            assert_eq!(destination.status(), control.status());
            let mut control = Context::UNLIMITED.with_rounding(mode);
            let mut destination = control;
            let zero = control.fma(&x, &y, &cancel);
            assert!(zero.is_zero());
            assert_eq!(
                destination
                    .fma_into_with_scratch(&mut out, &x, &y, &cancel, &mut scratch)
                    .total_cmp(&zero),
                Ordering::Equal
            );
            assert_eq!(destination.status(), control.status());
        }
    }
}

#[test]
fn long_fma_matches_exact_sum_rounded_once() -> Result<(), Box<dyn std::error::Error>> {
    let wide = Context::DECIMAL128;
    let narrow = wide.with_exponents(-49, 49)?;
    let x: Decimal = "12345678901234567890123456789012345678901234567890".parse()?;
    let y = Decimal::from(7);
    let one = Decimal::ONE;
    let thousand: Decimal = "9876543210".repeat(102).parse()?;
    let other: Decimal = "9876543201".repeat(102).parse()?;
    let shifted: Decimal = "-98765432109876543210987654321098765432109876543210e40".parse()?;
    let large_addend: Decimal =
        "98765432109876543210987654321098765432109876543210e1990".parse()?;
    let nearly_cancel: Decimal = "-12345678901234567890123456789012345678901234567889".parse()?;
    let midpoint: Decimal = "12345678901234567890123456789012344999999999999999".parse()?;
    let carry: Decimal = "99999999999999999999999999999999996999999999999999".parse()?;
    let tiny: Decimal = "12345678901234567890123456789012345678901234567890e-100".parse()?;
    let cases = [
        (wide, &x, &y, &Decimal::from(3)),
        (wide, &x, &y, &shifted),
        // The aligned heads sum to 39 digits, beyond the range of i128.
        (wide, &thousand, &other, &large_addend),
        // Cancellation exposes the low digits of the product.
        (wide, &x, &one, &-&x),
        (wide, &x, &one, &nearly_cancel),
        // Exact midpoint and a carry from 34 nines into the next decade.
        (wide, &midpoint, &one, &one),
        (wide, &carry, &one, &one),
        // The carry overflows a narrower context. Tiny results take a wider cut.
        (narrow, &carry, &one, &one),
        (narrow, &tiny, &one, &"1e-151".parse()?),
    ];
    let mut scratch = Scratch::new();
    let mut out = thousand.clone();
    let mut check = |context: Context, x: &Decimal, y: &Decimal, z: &Decimal| {
        for mode in [
            Rounding::HalfEven,
            Rounding::HalfUp,
            Rounding::HalfDown,
            Rounding::HalfCeiling,
            Rounding::HalfFloor,
            Rounding::Ceiling,
            Rounding::Floor,
            Rounding::ZeroFiveUp,
            Rounding::Down,
            Rounding::Up,
        ] {
            let exact = Context::UNLIMITED.with_rounding(mode).fma(x, y, z);
            let mut reference = context.with_rounding(mode);
            reference.raise(Status::DIVISION_BY_ZERO);
            let mut returning = reference;
            let mut destination = reference;
            let expected = reference.round(&exact);

            assert_eq!(returning.fma(x, y, z).total_cmp(&expected), Ordering::Equal);
            assert_eq!(
                destination
                    .fma_into_with_scratch(&mut out, x, y, z, &mut scratch)
                    .total_cmp(&expected),
                Ordering::Equal
            );
            assert_eq!(returning.status(), reference.status());
            assert_eq!(destination.status(), reference.status());
        }
    };
    for (context, x, y, z) in cases {
        check(context, x, y, z);
    }

    let mut exact = Context::UNLIMITED;
    for width in [1008, 1016, 1024] {
        let operand = |pattern: &str| {
            pattern
                .chars()
                .cycle()
                .take(width)
                .collect::<String>()
                .parse::<Decimal>()
        };
        let x = operand("9876543210")?;
        let y = operand("8765432109")?;
        let product = exact.mul(&x, &y);
        for depth in [4, 12, 20, 22, 24] {
            let exponent = product.adjusted() - depth - 35;
            let residual: Decimal =
                format!("123456789012345678901234567890123456e{exponent}").parse()?;
            for residual in [residual.clone(), -residual] {
                let z = exact.sub(&residual, &product);
                check(wide, &x, &y, &z);
                check(wide, &-&x, &y, &-&z);
            }
        }
        // The addend's coefficient carries extra zeros at a different exponent.
        let z = Decimal::from_parts(true, product.coefficient() * BigUint::from(1000u16), -3)?;
        check(wide, &x, &y, &z);
        check(wide, &-&x, &y, &-&z);

        // Cancellation across a decade also shifts the aligned prefixes.
        for (factor, addend) in [
            (
                "100000000000123456789",
                format!("-{}", "9".repeat(2 * width - 2)),
            ),
            (
                "999999999999123456789",
                format!("-1{}", "0".repeat(2 * width)),
            ),
        ] {
            let factor: Decimal =
                format!("{factor}{}", "7".repeat(width - factor.len())).parse()?;
            let addend: Decimal = addend.parse()?;
            check(wide, &factor, &factor, &addend);
            check(wide, &-&factor, &factor, &-&addend);
        }

        // A carry past Emax and a tie in the subnormal range.
        for (adjusted, digits) in [
            (49, "99999999999999999999999999999999995"),
            (-50, "1234567890123456789012345678901235"),
        ] {
            let exponent = adjusted - (product.adjusted() - 12);
            let x = Decimal::from_parts(false, x.coefficient(), exponent)?;
            let product = exact.mul(&x, &y);
            let midpoint: Decimal =
                format!("{digits}e{}", adjusted + 1 - digits.len() as i64).parse()?;
            for offset in [-1_i8, 0, 1] {
                let tail = Decimal::from_parts(
                    offset < 0,
                    BigUint::from(offset.unsigned_abs()),
                    exponent - 3,
                )?;
                let residual = exact.add(&midpoint, &tail);
                let z = exact.sub(&residual, &product);
                check(narrow, &x, &y, &z);
                check(narrow, &-&x, &y, &-&z);
            }
        }
    }
    Ok(())
}

#[test]
fn promoted_squares_with_reused_destinations() {
    let mut out = Decimal::ZERO;
    let mut scratch = Scratch::new();
    // Keep a large root table warm for smaller transforms, including the
    // cyclic repair range and its boundary for the retained prefix.
    for n in [
        2048, 13, 14, 127, 128, 383, 384, 511, 512, 959, 960, 1024, 1025, 1280, 1281, 1284, 1285,
    ] {
        let mut limbs = vec![9_999_999_999_999_999_999; n];
        for (i, word) in limbs.iter_mut().enumerate().step_by(5) {
            *word -= i as u64 + 1;
        }
        let x = Decimal::from_decimal_limbs(true, &limbs, -7).unwrap();
        let expected = Decimal::from_parts(false, x.coefficient().pow(2), -14).unwrap();
        let mut exact = Context::UNLIMITED;
        assert_eq!(
            exact.mul(&x, &x).total_cmp(&expected),
            Ordering::Equal,
            "{n}"
        );
        assert_eq!(exact.status(), Status::EMPTY, "{n}");
        let other = x.clone();
        for y in [&x, &other] {
            exact.mul_into_with_scratch(&mut out, &x, y, &mut scratch);
            assert_eq!(out.total_cmp(&expected), Ordering::Equal, "{n}");
            assert_eq!(exact.status(), Status::EMPTY, "{n}");
        }
        for p in [16, 73] {
            let mut rounded = Context::new(p).unwrap().with_rounding(Rounding::Ceiling);
            let mut reference = rounded;
            let want = reference.round(&expected);
            rounded.mul_into_with_scratch(&mut out, &x, &x, &mut scratch);
            assert_eq!(out.total_cmp(&want), Ordering::Equal, "{n}, p={p}");
            assert_eq!(rounded.status(), reference.status(), "{n}, p={p}");
        }
        let residual = Decimal::from_parts(false, 1u8.into(), -14).unwrap();
        let correction = exact.sub(&residual, &expected);
        let mut fused = Context::new(16).unwrap();
        fused.fma_into_with_scratch(&mut out, &x, &x, &correction, &mut scratch);
        assert_eq!(out.total_cmp(&residual), Ordering::Equal, "{n}");
        assert_eq!(fused.status(), Status::EMPTY, "{n}");
    }
}

#[test]
fn exact_remainder_matches_exact_division() {
    let mut out = Decimal::ZERO;
    let mut scratch = Scratch::default();
    for (x, y) in [("1", "2"), ("99", "2"), ("1e2", "1001")] {
        let x: Decimal = x.parse().unwrap();
        let y: Decimal = y.parse().unwrap();
        let mut cx = Context::UNLIMITED;
        let mut reference = cx;
        let expected = reference.div_rem(&x, &y).1;
        let actual = cx.rem_into_with_scratch(&mut out, &x, &y, &mut scratch);
        assert_eq!(expected.total_cmp(actual), Ordering::Equal, "{x} % {y}");
        assert_eq!(cx.status(), reference.status());
    }
}

#[test]
fn exact_division_needs_no_padding() {
    // Every decimal place comes from a factor already in the divisor.
    let power = Decimal::from(BigUint::from(2u8).pow(200));
    let mut out = Decimal::ZERO;
    let mut scratch = Scratch::default();
    {
        let mut cx = Context::UNLIMITED;
        for (x, y) in [
            (Decimal::ONE, Decimal::from(8)),
            (Decimal::from(3), power.clone()),
            (power.clone(), Decimal::from(BigUint::from(5u8).pow(90))),
        ] {
            let q = cx.div(&x, &y);
            let mut exact = Context::UNLIMITED;
            assert_eq!(exact.mul(&q, &y), x);
            assert_eq!(cx.div_into_with_scratch(&mut out, &x, &y, &mut scratch), &q);
            assert_eq!(cx.status(), Status::EMPTY);
        }
    }
}

#[test]
fn same_exponent_sums_carry_into_third_and_fourth_words() {
    const NINES: u64 = 9_999_999_999_999_999_999;
    let mut ctx = Context::new(60).unwrap();
    let mut out = Decimal::ZERO;
    let unit = Decimal::new(1, 2);
    for (top, words) in [(4, &[0, 0, 5][..]), (NINES, &[0, 0, 0, 1][..])] {
        let x = Decimal::from_decimal_limbs(false, &[NINES, NINES, top], -2).unwrap();
        let expected = Decimal::from_decimal_limbs(false, words, -2).unwrap();
        for (a, b) in [(&x, &unit), (&unit, &x)] {
            assert!(ctx.add_into(&mut out, a, b).total_cmp(&expected).is_eq());
        }
        assert!(ctx.status().is_empty());
    }
}

#[test]
fn same_exponent_differences_follow_magnitude_and_preserve_zero_sign() {
    let lower = Decimal::from_decimal_limbs(false, &[1, 0, 4], -2).unwrap();
    let higher = Decimal::from_decimal_limbs(false, &[0, 0, 5], -2).unwrap();
    let magnitude = Decimal::new(10_i128.pow(38) - 1, 2);
    let mut out = Decimal::ZERO;
    for mode in [Rounding::HalfEven, Rounding::Floor] {
        let mut ctx = Context::new(60).unwrap().with_rounding(mode);
        assert!(
            ctx.sub_into(&mut out, &lower, &higher)
                .total_cmp(&-&magnitude)
                .is_eq()
        );
        assert!(
            ctx.add_into(&mut out, &-&lower, &higher)
                .total_cmp(&magnitude)
                .is_eq()
        );
        let zero = Decimal::new(0, 2).with_sign(mode == Rounding::Floor);
        assert!(
            ctx.sub_into(&mut out, &higher, &higher)
                .total_cmp(&zero)
                .is_eq()
        );
        assert!(ctx.status().is_empty());
    }
}

#[test]
fn same_exponent_sum_rounds_a_four_word_carry() {
    let x = Decimal::from_decimal_limbs(false, &[9_999_999_999_999_999_999; 3], -2).unwrap();
    let mut out = Decimal::ZERO;
    let rounded = Status::ROUNDED;
    let inexact = rounded | Status::INEXACT;
    for (addend, mode, low, flags) in [
        (1, Rounding::HalfEven, 0, rounded),
        (6, Rounding::HalfEven, 0, inexact),
        (6, Rounding::HalfUp, 1, inexact),
    ] {
        let mut ctx = Context::new(57).unwrap().with_rounding(mode);
        let expected = Decimal::from_decimal_limbs(false, &[low, 0, 10u64.pow(18)], -1).unwrap();
        ctx.add_into(&mut out, &x, &Decimal::new(addend, 2));
        assert!(out.total_cmp(&expected).is_eq());
        assert_eq!(ctx.status(), flags);
    }
}

#[test]
fn wide_product_and_exact_quotient_cross_inline_boundary() {
    let two = Decimal::from(2);
    let mut product = Decimal::ZERO;
    let mut scratch = Scratch::new();
    let mut cx = Context::new(60).unwrap();
    for coefficient in [u128::MAX, u128::MAX - 5] {
        let input = Decimal::from(coefficient);
        let expected_product = Decimal::from(BigUint::from(coefficient) * 2u8);
        let mut restored = input.clone();
        for _ in 0..3 {
            cx.mul_into_with_scratch(&mut product, &restored, &two, &mut scratch);
            assert_eq!(product.total_cmp(&expected_product), Ordering::Equal);
            cx.div_into_with_scratch(&mut restored, &product, &two, &mut scratch);
            assert_eq!(restored.total_cmp(&input), Ordering::Equal);
            assert_eq!(cx.status(), Status::EMPTY);
        }
    }

    // The quotient can also stay promoted after a terminating division,
    // or require rounding when a nonzero remainder survives scaling.
    let odd = Decimal::from(BigUint::from(u128::MAX) * 2u8 + 1u8);
    let mut out = Decimal::ZERO;
    for divisor in [2u64, 7, 12_345_678_901] {
        let divisor = Decimal::from(divisor);
        let mut reference = cx;
        let expected = reference.div(&odd, &divisor);
        cx.div_into_with_scratch(&mut out, &odd, &divisor, &mut scratch);
        assert_eq!(out.total_cmp(&expected), Ordering::Equal);
        assert_eq!(cx.clear_status(), reference.status());
    }
}

#[test]
fn stack_quotient_removes_whole_words_of_scale() {
    let q = BigUint::from(10u8).pow(36) + 1u8;
    let d = BigUint::from(10u8).pow(19) + 1u8;
    let x = Decimal::from(&q * &d);
    let d = Decimal::from(d);
    let expected = Decimal::from(q);
    let mut scratch = Scratch::new();
    let mut out = Decimal::ZERO;
    // The guarded quotient has 19 or 20 appended zeros in three words.
    for precision in [54, 55] {
        let mut cx = Context::new(precision).unwrap();
        cx.div_into_with_scratch(&mut out, &x, &d, &mut scratch);
        assert_eq!(out.total_cmp(&expected), Ordering::Equal);
        assert_eq!(cx.status(), Status::EMPTY);
    }
}

/// A full inverse window starts at 2048 words with four quotient blocks.
/// Reuse a warm inverse at shorter precisions. Changing just the low
/// word must miss, without evicting the original on a short division.
#[test]
fn repeated_inverse_windows() {
    let mut digits = vec![8_000_000_000_000_000_003; 2048];
    let mut out = Decimal::ZERO;
    #[cfg(has_allocator_api)]
    let mut scratch = Scratch::new_in(&std::alloc::System);
    #[cfg(not(has_allocator_api))]
    let mut scratch = Scratch::new();
    let x = Decimal::from_decimal_limbs(false, &digits, 7).unwrap();
    let cases = [
        (11, 4),
        (11, 1),
        (13, 1),
        (11, 2),
        (11, 4),
        (13, 4),
        (11, 4),
    ];
    for (i, (digit, windows)) in cases.into_iter().enumerate() {
        digits[0] = digit;
        let d = Decimal::from_decimal_limbs(i % 2 == 0, &digits, i as i64).unwrap();
        let mut c = Context::new(2048 * 19 * windows + 7)
            .unwrap()
            .with_rounding(Rounding::Ceiling);
        let mut reference = c;
        let expected = reference.div(&x, &d);
        c.div_into_with_scratch(&mut out, &x, &d, &mut scratch);
        assert_eq!(out.total_cmp(&expected), Ordering::Equal);
        assert_eq!(c.status(), reference.status());
    }
}

/// Exercise table growth, prefix reuse, cyclic repair, uneven tails, and
/// carry propagation across adjacent blocks. Compare to a binary integer.
#[test]
fn planned_products() {
    #[cfg(has_allocator_api)]
    let mut scratch = Scratch::new_in(&std::alloc::System);
    #[cfg(not(has_allocator_api))]
    let mut scratch = Scratch::new();
    let mut out = Decimal::ZERO;
    for (m, n) in [
        (1024, 1024),
        (1025, 2050),
        (1280, 5123),
        (1281, 1281),
        (1284, 1284),
        (1285, 1285),
        (1281, 5051),
        (512, 1216),
        (2048, 4096),
        (1025, 2700),
        (512, 512),
    ] {
        let value = |n, k| {
            let mut limbs = vec![9_999_999_999_999_999_999; n];
            for (i, x) in limbs.iter_mut().enumerate().step_by(5) {
                *x -= (i as u64 + 1) * k;
            }
            Decimal::from_decimal_limbs(false, &limbs, 0).unwrap()
        };
        let a = value(m, 3);
        let b = value(n, 5);
        let expected = Decimal::from(a.coefficient() * b.coefficient());
        for (x, y) in [(&a, &b), (&b, &a)] {
            let mut c = Context::UNLIMITED;
            c.mul_into_with_scratch(&mut out, x, y, &mut scratch);
            assert_eq!(out, expected, "{m} by {n}");
            c.fma_into_with_scratch(&mut out, x, y, &Decimal::ONE, &mut scratch);
            assert_eq!(out, c.add(&expected, &Decimal::ONE));
            let mut c = Context::new(16).unwrap();
            c.mul_into_with_scratch(&mut out, x, y, &mut scratch);
            assert_eq!(out, c.round(&expected));
        }
    }
}

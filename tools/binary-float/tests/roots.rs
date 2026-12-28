//! Check exact rational grid cells and, optionally, MPFR ternary results.

use core::cmp::Ordering;

use binary_float_lab::{Binary, Context, Error, MAX_EXPONENT, MAX_PRECISION, Round, Rounded};
use num_bigint::{BigInt, BigUint};
use num_traits::One;
use numkit::{Rational, Rounding};

const MODES: [(Round, Rounding); 5] = [
    (Round::NearestEven, Rounding::HalfEven),
    (Round::Down, Rounding::Floor),
    (Round::Up, Rounding::Ceiling),
    (Round::Zero, Rounding::Down),
    (Round::Away, Rounding::Up),
];
const WIDTHS: [u32; 14] = [
    1,
    2,
    3,
    11,
    24,
    53,
    63,
    64,
    65,
    127,
    128,
    257,
    1024,
    MAX_PRECISION,
];

fn scalar(n: impl Into<BigInt>, e: i32) -> Binary {
    let exact = Context::new(MAX_PRECISION, Round::NearestEven)
        .unwrap()
        .from_parts(&n.into(), e)
        .unwrap();
    assert_eq!(exact.relation, Ordering::Equal);
    exact.value
}

fn fraction(x: &Binary) -> Rational {
    let (n, d) = x.to_ratio();
    Rational::from_ratio(n, d).unwrap()
}

// Compare the absolute fraction with an exact power of two to locate its binade.
fn leading(x: &Rational) -> i32 {
    let k = x.numerator().bits() as i32 - x.denominator().bits() as i32;
    let abs = if x.is_sign_negative() { -x } else { x.clone() };
    k - i32::from(abs < power(k))
}

fn power(exponent: i32) -> Rational {
    Rational::from_ratio(
        BigInt::one() << exponent.max(0) as u32,
        BigUint::one() << (-exponent).max(0) as u32,
    )
    .unwrap()
}

fn check_root(out: Rounded, radicand: &Rational, bits: u32, mode: Round) {
    assert!(!out.value.negative());
    let y = fraction(&out.value);
    let direction = (&y * &y).cmp(radicand);
    assert_eq!(out.relation, direction);
    if radicand == &Rational::ZERO {
        assert_eq!(y, Rational::ZERO);
        return;
    }
    let step = power(leading(radicand).div_euclid(2) + 1 - bits as i32);
    let coefficient = y.checked_div(&step).unwrap();
    assert!(coefficient.is_integer());
    if direction.is_eq() {
        return;
    }
    // The opposite grid neighbor must strictly bracket the root.
    let adjacent = if direction.is_lt() {
        &y + &step
    } else {
        &y - &step
    };
    assert!(adjacent >= Rational::ZERO);
    assert_eq!((&adjacent * &adjacent).cmp(radicand), direction.reverse());
    match mode {
        Round::Up | Round::Away => assert!(direction.is_gt()),
        Round::Down | Round::Zero => assert!(direction.is_lt()),
        Round::NearestEven => {
            let mid = (&adjacent + &y) * Rational::new(1, 2).unwrap();
            let side = (&mid * &mid).cmp(radicand);
            if side.is_eq() {
                assert!(!coefficient.numerator().bit(0));
            } else {
                assert_eq!(side, direction.reverse());
            }
        }
    }
}

fn cases() -> Vec<(Binary, Binary, Binary)> {
    let wide: BigInt = (BigInt::one() << (MAX_PRECISION - 1)) + 1;
    let middle = BigInt::from(25) << 300u32;
    vec![
        (scalar(0, 0), scalar(0, 0), scalar(0, 0)),
        (scalar(25, -4), scalar(0, 0), scalar(-7, -2)),
        (scalar(49, -4), scalar(-2, 3), scalar(49, 0)),
        (scalar(3, -2), scalar(-1, 0), scalar(3, -2)),
        (scalar(5, -3), scalar(12, -3), scalar(-1, 0)),
        (scalar(1, -3), scalar(7, 5), scalar(1, -70)),
        (scalar(17, 7), scalar(-11, -9), scalar(-3, 1)),
        (scalar(&middle + 1, -304), scalar(1, -1024), scalar(1, 2)),
        (scalar(&middle - 1, -304), scalar(-3, -27), scalar(-1, -6)),
        (
            scalar(wide.clone(), -8191),
            scalar(&wide - 2, -8191),
            scalar(-1, 0),
        ),
    ]
}

#[test]
fn compare_exact_rational_neighbors_and_midpoints() {
    for (x, y, z) in cases() {
        let (a, b, c) = (fraction(&x), fraction(&y), fraction(&z));
        let squares = &a * &a + &b * &b;
        let fused = &a * &b + c;
        for bits in WIDTHS {
            for (mode, rounding) in MODES {
                let cx = Context::new(bits, mode).unwrap();
                check_root(cx.sqrt(&x).unwrap(), &a, bits, mode);
                check_root(cx.hypot(&x, &y).unwrap(), &squares, bits, mode);
                let out = cx.mul_add(&x, &y, &z).unwrap();
                let expected = if fused == Rational::ZERO {
                    Rational::ZERO
                } else {
                    let step = power(leading(&fused) + 1 - bits as i32);
                    fused.checked_div(&step).unwrap().round(rounding) * step
                };
                assert_eq!(fraction(&out.value), expected);
                assert_eq!(out.relation, expected.cmp(&fused));
            }
        }
    }
}

fn separated_cases() -> [(Binary, Binary); 6] {
    // At two bits, a = 5/4 - 2^-509 sits just below a midpoint.
    // With b's leading exponent -255 the gap test meets equality.
    // Increasing b's exponent by one moves the norm past the midpoint.
    let a = scalar((BigInt::from(5) << 507u32) - 1, -509);
    let small = scalar(-7, -257);
    let larger = scalar(-7, -256);
    [
        (a.clone(), small),
        (a, larger),
        (scalar(5, -2), scalar(-1, -4100)), // just above the tie at 5/4
        (scalar(7, -2), scalar(-1, -4100)), // carry at two bits
        (scalar(1, 63), scalar(-1, -4096)),
        (scalar(1, -101), scalar(-1, -4200)),
    ]
}

#[test]
fn separated_norms_preserve_the_half_step_and_strict_direction() {
    let cases = separated_cases();
    let [(a, small), (_, larger), ..] = &cases;
    let two = Context::new(2, Round::NearestEven).unwrap();
    assert_eq!(two.hypot(a, small).unwrap().value, scalar(1, 0));
    assert_eq!(two.hypot(a, larger).unwrap().value, scalar(3, -1));
    for (x, y) in cases {
        let (u, v) = (fraction(&x), fraction(&y));
        let squares = &u * &u + &v * &v;
        for bits in WIDTHS {
            for (mode, _) in MODES {
                let cx = Context::new(bits, mode).unwrap();
                let out = cx.hypot(&x, &y).unwrap();
                assert_eq!(out, cx.hypot(&y, &x).unwrap());
                check_root(out, &squares, bits, mode);
            }
        }
    }
}

#[test]
fn exponent_checks_follow_cancellation_norm_and_rounding() {
    let high = scalar(1, MAX_EXPONENT);
    let low = scalar(1, -MAX_EXPONENT);
    let negative = scalar(-1, MAX_EXPONENT);
    let smallest_grid = scalar(
        (BigInt::one() << (MAX_PRECISION - 1)) + 1,
        -MAX_EXPONENT - 8191,
    );
    for (mode, _) in MODES {
        let cx = Context::new(3, mode).unwrap();
        assert_eq!(cx.sqrt(&negative), Err(Error::Domain));
        let two = scalar(2, 0);
        assert_eq!(cx.mul(&high, &two), Err(Error::Range));
        let cancelled = cx.mul_add(&high, &two, &negative).unwrap();
        assert_eq!(cancelled.value, high);
        assert_eq!(cancelled.relation, Ordering::Equal);
        assert_eq!(cx.mul_add(&high, &two, &high), Err(Error::Range));
        assert_eq!(cx.mul(&low, &low), Err(Error::Range));
        let tiny = cx.mul_add(&low, &scalar(1, -1), &low).unwrap();
        assert_eq!(tiny.value, scalar(3, -MAX_EXPONENT - 1));
        assert_eq!(tiny.relation, Ordering::Equal);
        for x in [&high, &low] {
            let out = cx.hypot(x, x).unwrap();
            let squared = fraction(x) * fraction(x) * Rational::from_integer(2);
            check_root(out, &squared, 3, mode);
        }
        let wide = Context::new(MAX_PRECISION, mode).unwrap();
        for out in [
            wide.hypot(&smallest_grid, &negative).unwrap(),
            wide.mul_add(&smallest_grid, &smallest_grid, &high).unwrap(),
        ] {
            if matches!(mode, Round::Up | Round::Away) {
                assert_eq!(out.relation, Ordering::Greater);
                assert_eq!(
                    out.value,
                    scalar((BigInt::one() << 8191u32) + 1, MAX_EXPONENT - 8191)
                );
            } else {
                assert_eq!(out.relation, Ordering::Less);
                assert_eq!(out.value, high);
            }
        }
        let one = Context::new(1, mode).unwrap();
        for y in [&high, &low] {
            let carry = one.hypot(&high, y);
            if matches!(mode, Round::Up | Round::Away) {
                assert_eq!(carry, Err(Error::Range));
            } else {
                assert_eq!(carry.unwrap().value, high);
            }
        }
        // 0.75 times the minimum is a tie at one bit. Rounding up
        // reaches the supported exponent range.
        let rescued = one.mul_add(&low, &scalar(-1, -2), &low);
        if matches!(mode, Round::Down | Round::Zero) {
            assert_eq!(rescued, Err(Error::Range));
        } else {
            assert_eq!(rescued.unwrap().value, low);
        }
    }
}

#[cfg(feature = "compare")]
#[test]
fn mpfr_values_and_ternary_results() {
    use rug::{Float, Integer, float::Round as M, integer::Order};

    // Transfer the exact significand and exponent, with no conversion
    // to the requested output precision until the reference operation.
    fn exact(x: &Binary) -> Float {
        let n = Integer::from_digits(&x.limbs().collect::<Vec<_>>(), Order::Lsf);
        let n = if x.negative() { -n } else { n };
        let (f, ordering) = Float::with_val_round(MAX_PRECISION, n, M::Nearest);
        assert_eq!(ordering, Ordering::Equal);
        f << x.exponent()
    }

    let mut inputs = cases();
    inputs.extend(separated_cases().map(|(x, y)| (x, y, scalar(0, 0))));
    let high = scalar(1, MAX_EXPONENT);
    let low = scalar(1, -MAX_EXPONENT);
    let tiny = scalar((BigInt::one() << 8191u32) + 1, -MAX_EXPONENT - 8191);
    inputs.extend([
        (high.clone(), scalar(2, 0), scalar(-1, MAX_EXPONENT)),
        (high.clone(), high.clone(), scalar(0, 0)),
        (low.clone(), scalar(-1, -2), low.clone()),
        (tiny.clone(), tiny.clone(), high.clone()),
        (high, tiny, low),
    ]);
    let mut finite = 0;
    let mut range = 0;
    for (x, y, z) in inputs {
        let (a, b, c) = (exact(&x), exact(&y), exact(&z));
        for bits in WIDTHS {
            for (mode, mp) in [
                (Round::NearestEven, M::Nearest),
                (Round::Down, M::Down),
                (Round::Up, M::Up),
                (Round::Zero, M::Zero),
                (Round::Away, M::AwayZero),
            ] {
                let cx = Context::new(bits, mode).unwrap();
                for (got, (expected, direction)) in [
                    (cx.sqrt(&x), Float::with_val_round(bits, a.sqrt_ref(), mp)),
                    (
                        cx.hypot(&x, &y),
                        Float::with_val_round(bits, a.hypot_ref(&b), mp),
                    ),
                    (
                        cx.mul_add(&x, &y, &z),
                        Float::with_val_round(bits, a.mul_add_ref(&b, &c), mp),
                    ),
                ] {
                    if expected
                        .get_exp()
                        .is_some_and(|e| (e - 1).abs() > MAX_EXPONENT)
                    {
                        assert_eq!(got, Err(Error::Range));
                        range += 1;
                    } else {
                        let out = got.unwrap();
                        assert_eq!(exact(&out.value), expected, "{bits} {mode:?}");
                        assert_eq!(out.relation, direction, "{bits} {mode:?}");
                        finite += 1;
                    }
                }
            }
        }
    }
    assert_eq!((finite, range), (4265, 145));
}

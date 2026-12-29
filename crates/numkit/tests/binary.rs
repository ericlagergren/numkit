//! Binary rounding, exact conversions and native IEEE arithmetic.
#![cfg(feature = "alloc")]

use numkit::{
    BigUint, ConversionError, Decimal, MAX_EXPONENT, MAX_PRECISION, Rational, Rounding, Status,
    binary::{Context, Float},
};

#[test]
fn representation() {
    let x = Float::from_parts(true, 40u8.into(), -5).unwrap();
    assert_eq!(x.significand(), &BigUint::from(5u8));
    assert_eq!(x.exponent(), -2);
    assert_eq!(x.adjusted(), 0);
    assert_eq!(x.precision(), 3);
    assert_eq!(x, Float::from(-1.25));
    assert_eq!(x.to_string(), "-1.25");
    assert_eq!(x, "-0X1.4P+0".parse().unwrap());
    assert_eq!(-x, Float::from(1.25));
    assert!(Float::from_parts(false, BigUint::ONE, i64::MIN).is_err());
    assert!(Float::from_parts(false, BigUint::ONE, i64::MAX).is_err());
    assert!(Context::new(0).is_err());
    assert!(Context::new(MAX_PRECISION + 1).is_ok());
    assert!(Context::new(Context::MAX_PRECISION + 1).is_err());
    assert!(Context::DEFAULT.with_exponents(-1, -1).is_err());
    assert!(Context::DEFAULT.with_exponents(i64::MIN, 0).is_err());
    assert!(Float::from(-2) < Float::from(-1));
    assert!(Float::ZERO < Float::from(f64::MIN_POSITIVE));
    assert!(-Float::INFINITY < Float::from(i128::MIN));
    assert!(Float::from(u128::MAX) < Float::INFINITY);
    assert_eq!(Float::NAN.partial_cmp(&Float::ONE), None);
    assert_ne!(Float::NAN, Float::NAN);
}

#[test]
fn exact_and_rounded_inputs() {
    let mut cx = Context::new(256).unwrap();
    let tenth = Rational::new(1, 10).unwrap();
    assert_eq!(Float::try_from(&tenth), Err(ConversionError::Inexact));
    assert!("0.1".parse::<Float>().is_err());
    let x = cx.parse("1e-1");
    assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    assert_eq!(x, cx.from_rational(&tenth));
    assert_eq!(x, cx.from_decimal(&Decimal::new(1, 1)));
    assert_ne!(x, Float::from(0.1));
    assert_eq!(x.to_f64(), numkit::Conversion::Inexact(0.1));
    assert_eq!(x, x.to_string().parse().unwrap());
    assert_eq!(x, Float::try_from(&x.to_rational().unwrap()).unwrap());
    assert_eq!(x, Float::try_from(&x.to_decimal_exact().unwrap()).unwrap());
    assert_eq!(cx.parse("-0.0").to_string(), "-0");
    assert!(cx.parse("-0x0p1").is_sign_negative());
    for s in ["", "0x", "0x.p0", "0x1.2.3", "0x1p", "0x++1", "1ee1"] {
        cx.clear_status();
        assert!(cx.parse(s).is_nan());
        assert_eq!(
            cx.status(),
            Status::CONVERSION_SYNTAX | Status::INVALID_OPERATION
        );
    }
}

#[test]
fn high_precision() {
    let mut cx = Context::new(4096).unwrap();
    let three = Float::from(3);
    let third = cx.div(&Float::ONE, &three);
    assert_eq!(third.exponent(), -4097);
    assert_eq!(third.significand() * 3u8, (BigUint::ONE << 4097usize) + 1u8);
    assert_eq!(cx.mul(&third, &three), Float::ONE);

    let mut down = cx.with_rounding(Rounding::Floor);
    let mut up = cx.with_rounding(Rounding::Ceiling);
    let two = Float::from(2);
    let lo = down.sqrt(&two);
    let hi = up.sqrt(&two);
    let scale = BigUint::ONE << 8191usize;
    let a = lo.significand() << (lo.exponent() + 4095);
    let b = hi.significand() << (hi.exponent() + 4095);
    assert!(&a * &a < scale && &b * &b > scale);
    assert_eq!(a + 1u8, b);
    cx.clear_status();
    assert_eq!(cx.sqrt(&Float::from(0.0625)), Float::from(0.25));
    assert!(cx.status().is_empty());
}

#[test]
fn ties_and_directed_rounding() {
    // Each pair gives the rounded magnitudes of +9 and -9 at three bits.
    for (mode, pos, neg) in [
        (Rounding::HalfEven, 8, 8),
        (Rounding::HalfUp, 10, 10),
        (Rounding::HalfDown, 8, 8),
        (Rounding::Up, 10, 10),
        (Rounding::Down, 8, 8),
        (Rounding::Ceiling, 10, 8),
        (Rounding::Floor, 8, 10),
        (Rounding::ZeroFiveUp, 10, 10),
    ] {
        let mut cx = Context::new(3).unwrap().with_rounding(mode);
        assert_eq!(cx.round(&Float::from(9)), Float::from(pos));
        assert_eq!(cx.round(&Float::from(-9)), Float::from(-neg));
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    let mut cx = Context::new(3).unwrap();
    assert_eq!(cx.round(&Float::from(11)), Float::from(12));
    assert_eq!(cx.round(&Float::from(15)), Float::from(16));
    assert_eq!(cx.sqrt(&Float::from(81)), Float::from(8));
    assert_eq!(cx.sqrt(&Float::from(82)), Float::from(10));
    assert_eq!(
        cx.div(&Float::from(1001), &Float::from(111)),
        Float::from(10)
    );
}

#[test]
fn huge_gaps_and_cancellation() {
    let mut cx = Context::new(3).unwrap();
    let tiny = Float::from_parts(false, BigUint::ONE, -MAX_EXPONENT).unwrap();
    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT).unwrap();
    assert_eq!(huge.to_string().parse(), Ok(huge.clone()));
    assert_eq!(tiny.to_ratio(), Err(ConversionError::Range));
    assert_eq!(cx.sub(&huge, &tiny), huge);
    assert_eq!(cx.add(&Float::from(9), &tiny), Float::from(10));
    assert_eq!(cx.sub(&Float::from(11), &tiny), Float::from(10));
    cx.rounding = Rounding::Floor;
    assert_eq!(cx.sub(&Float::ONE, &tiny), Float::from(0.875));
    assert!(cx.sub(&huge, &huge).is_sign_negative());
    cx.clear_status();
    let a = Float::from((BigUint::ONE << 700usize) + 1u8);
    let b = Float::from((BigUint::ONE << 700usize) - 1u8);
    let c = Float::from(BigUint::ONE << 1400usize);
    assert_eq!(cx.fma(&a, &b, &-c), -Float::ONE);
    assert!(cx.status().is_empty());
}

#[test]
fn exponent_limits() {
    let mut cx = Context::new(3).unwrap().with_exponents(-2, 2).unwrap();
    assert_eq!(cx.etiny(), -4);
    assert_eq!(cx.parse("0x1p-4"), Float::from(0.0625));
    assert_eq!(cx.clear_status(), Status::SUBNORMAL);
    assert_eq!(cx.parse("0x7p-5"), Float::from(0.25));
    let tiny = Status::SUBNORMAL | Status::UNDERFLOW | Status::INEXACT | Status::ROUNDED;
    assert_eq!(cx.clear_status(), tiny);
    assert!(cx.parse("-0x1p-5").is_sign_negative());
    assert_eq!(cx.clear_status(), tiny);
    assert_eq!(cx.parse("7.5"), Float::INFINITY);
    assert_eq!(
        cx.clear_status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    cx.rounding = Rounding::Ceiling;
    assert_eq!(cx.parse("-8"), Float::from(-7));
    assert_eq!(cx.parse("0x1p-5000000000000"), Float::from(0.0625));
}

#[test]
fn special_values_and_flags() {
    let mut cx = Context::DEFAULT.with_traps(Status::DIVISION_BY_ZERO);
    assert_eq!(cx.div(&Float::ONE, &-Float::ZERO), -Float::INFINITY);
    assert_eq!(cx.check(), Err(Status::DIVISION_BY_ZERO));
    assert!(cx.add(&Float::NAN, &Float::ONE).is_nan());
    assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    assert_eq!(cx.check(), Ok(()));
    assert!(cx.div(&Float::ZERO, &Float::ZERO).is_nan());
    assert_eq!(
        cx.clear_status(),
        Status::DIVISION_UNDEFINED | Status::INVALID_OPERATION
    );
    assert!(cx.sqrt(&-Float::ZERO).is_sign_negative());
    assert_eq!(Float::ZERO, -Float::ZERO);
    for x in [
        cx.sqrt(&-Float::ONE),
        cx.mul(&Float::ZERO, &Float::INFINITY),
        cx.sub(&Float::INFINITY, &Float::INFINITY),
        cx.div(&Float::INFINITY, &Float::INFINITY),
        cx.round(&Float::SNAN),
    ] {
        assert!(x.is_nan() && !x.is_signaling());
    }
    assert_eq!(cx.status(), Status::INVALID_OPERATION);
}

#[test]
fn ieee_boundaries() {
    for f in [
        0.0,
        -0.0,
        f64::from_bits(1),
        f64::MIN_POSITIVE.next_down(),
        f64::MIN_POSITIVE,
        0.1,
        f64::MAX,
        f64::NEG_INFINITY,
    ] {
        let x = Float::from(f);
        let g = x.to_f64();
        assert!(g.is_exact());
        assert_eq!(f.to_bits(), g.value().to_bits());
    }
    // Just above a binary32 midpoint. Going through f64 loses the low bit.
    let x: Float = "0x1.00000100000000001p0".parse().unwrap();
    assert_eq!(x.to_f64().value() as f32, 1.0);
    assert_eq!(x.to_f32(), numkit::Conversion::Inexact(1.0f32.next_up()));
}

#[test]
fn native_arithmetic() {
    let mut state = 34567u64;
    let mut bits = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for _ in 0..2000 {
        let mut cx = Context::BINARY64;
        let (a, b, c) = (
            f64::from_bits(bits()),
            f64::from_bits(bits()),
            f64::from_bits(bits()),
        );
        let (x, y, z) = (Float::from(a), Float::from(b), Float::from(c));
        for (got, want) in [
            (cx.add(&x, &y), a + b),
            (cx.sub(&x, &y), a - b),
            (cx.mul(&x, &y), a * b),
            (cx.div(&x, &y), a / b),
            (cx.rem(&x, &y), a % b),
            (cx.fma(&x, &y, &z), a.mul_add(b, c)),
            (cx.sqrt(&x.abs()), a.abs().sqrt()),
        ] {
            if want.is_nan() {
                assert!(got.is_nan());
            } else {
                assert_eq!(got, Float::from(want));
                assert_eq!(got.to_f64().value().to_bits(), want.to_bits());
            }
        }
        let mut cx = Context::BINARY32;
        let (a, b) = (f32::from_bits(bits() as u32), f32::from_bits(bits() as u32));
        let (x, y) = (Float::from(a), Float::from(b));
        let got = cx.div(&x, &y);
        if (a / b).is_nan() {
            assert!(got.is_nan());
        } else {
            assert_eq!(got.to_f32().value().to_bits(), (a / b).to_bits());
        }
    }
}

#[test]
fn operators_and_exact_context() {
    let x = Float::from(BigUint::ONE << 300usize);
    let mut y = &x + Float::ONE;
    assert_eq!(&y - &x, Float::ONE);
    y *= Float::from(3);
    assert_eq!(&y % &x, Float::from(3));
    assert_eq!(Float::ONE / Float::from(3), Float::from(1.0 / 3.0));
    let values = [Float::from(2), Float::from(5)];
    assert_eq!(values.iter().sum::<Float>(), Float::from(7));
    assert_eq!(values.into_iter().product::<Float>(), Float::from(10));
    let mut cx = Context::UNLIMITED;
    assert_eq!(
        cx.div(&y, &Float::from(6)),
        (&x + Float::ONE) * Float::from(0.5)
    );
    assert_eq!(cx.sqrt(&Float::from(2.25)), Float::from(1.5));
    assert!(cx.status().is_empty());
    assert!(cx.parse("0.1").is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert!(cx.sqrt(&Float::from(2)).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT).unwrap();
    assert!(cx.add(&huge, &Float::ONE).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(&huge % Float::from(3), Float::from(2));
}

#[test]
fn zero_lies_on_every_grid() {
    for zero in [Float::ZERO, -Float::ZERO] {
        for scale in [-3, 0, 3] {
            let mut c = Context::UNLIMITED;
            let x = c.quantize(&zero, scale);
            assert_eq!(x.total_cmp(&zero), core::cmp::Ordering::Equal);
            assert_eq!(c.status(), Status::EMPTY);
        }
    }
}

#[test]
fn comparison_matches_aligned_integer_reference() {
    // Each input has its leading one at the same exponent. Include long
    // common prefixes and gaps that span entire words of zero bits.
    let widths = [
        1usize, 2, 31, 32, 33, 63, 64, 65, 95, 96, 97, 127, 128, 129, 191, 192, 193, 255, 256, 257,
        511, 512, 513,
    ];
    let mut seed = 0xa82e_1467_a05e_5821u64;
    let mut sample = |width| {
        let mut sig = BigUint::ONE;
        for _ in 1..width {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            sig = (sig << 1usize) | BigUint::from(seed & 1);
        }
        sig | BigUint::ONE
    };
    for p in widths {
        for q in widths {
            for (a, b) in [
                (sample(p), sample(q)),
                ((BigUint::ONE << p) - 1u8, (BigUint::ONE << q) - 1u8),
                (
                    (BigUint::ONE << (p - 1)) | BigUint::ONE,
                    (BigUint::ONE << (q - 1)) | BigUint::ONE,
                ),
            ] {
                let exp = MAX_EXPONENT - 512;
                let x = Float::from_parts(false, a, exp - p as i64).unwrap();
                let y = Float::from_parts(false, b, exp - q as i64).unwrap();
                // Shift by at most 512 bits even near the exponent limit.
                let low = x.exponent().min(y.exponent());
                let left = x.significand() << (x.exponent() - low);
                let right = y.significand() << (y.exponent() - low);
                let expected = left.cmp(&right);
                assert_eq!(x.total_cmp_abs(&y), expected, "{p}, {q}");
                assert_eq!(x.partial_cmp(&y), Some(expected));
                assert_eq!((-x).partial_cmp(&-y), Some(expected.reverse()));
            }
        }
    }
}

#[test]
fn binary_digit_views_agree_at_both_ends() {
    use numkit::Inspect;
    for x in [
        Float::ZERO,
        -Float::ZERO,
        Float::ONE,
        -Float::INFINITY,
        Float::NAN,
        Float::SNAN,
        Float::from_parts(true, (BigUint::ONE << 256usize) + 5u8, -MAX_EXPONENT).unwrap(),
    ] {
        // The public owning type must remain usable without the receiver.
        let mut owned: std::vec::IntoIter<u8> = x.digits();
        let mut borrowed = x.iter_digits();
        assert_eq!(borrowed.len(), x.coefficient_digits());
        while owned.len() != 0 {
            assert_eq!(borrowed.len(), owned.len());
            assert_eq!(borrowed.next(), owned.next());
            assert_eq!(borrowed.next_back(), owned.next_back());
        }
        assert_eq!(borrowed.next(), None);
        assert_eq!(borrowed.next_back(), None);
    }
}

#[test]
fn dense_quotients_and_sparse_remainders() {
    // 2^even = 1 mod 3. The quotient has an alternating significand
    // ending in one, so normalization cannot shorten it.
    let three = Float::from(3);
    let x = Float::from_parts(false, BigUint::ONE, 10_000_002).unwrap();
    let q = x.checked_div_int(&three).unwrap();
    assert_eq!(q.precision(), 10_000_001);
    assert_eq!(q.exponent(), 0);
    assert_eq!(&q * &three + Float::ONE, x);
    assert_eq!(x.checked_rem_near(&three), Ok(Float::ONE));

    // The same remainder rules work without storing a dense quotient.
    let odd = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT).unwrap();
    assert_eq!(odd.checked_div_int(&three), Err(ConversionError::Range));
    assert_eq!(odd.checked_rem_near(&three), Ok(-Float::ONE));
    assert_eq!((-&odd).checked_rem_euclid(&three), Ok(Float::ONE));
    let multiple = Float::from_parts(false, BigUint::from(3u8), MAX_EXPONENT).unwrap();
    assert_eq!(multiple.checked_div_int(&three), Ok(odd));
    assert!(multiple.checked_is_multiple_of(&three).unwrap());
}

#[test]
fn rounded_integer_division_avoids_dense_quotients() {
    let x = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT).unwrap();
    let three = Float::from(3);
    for x in [x.clone(), -x] {
        for rounding in [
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
        ] {
            for work in [Context::DEFAULT, Context::BINARY64] {
                let mut c = work.with_rounding(rounding);
                let q = c.div(&x, &three);
                let flags = c.clear_status();
                assert_eq!(c.div_int(&x, &three), q);
                assert_eq!(c.status(), flags);
                assert_eq!(flags.contains(Status::OVERFLOW), work.exponents().1 == 1023);
            }
        }
    }

    // Truncation can affect rounding when the quotient reaches a boundary.
    let mut c = Context::new(3).unwrap().with_rounding(Rounding::Up);
    let n = Float::from(32);
    let d = Float::from(5);
    assert_eq!(c.div_int(&n, &d), Float::from(6));
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(c.div(&n, &d), Float::from(7));
}

#[test]
fn compact_arithmetic_at_maximum_precision() {
    let mut c = Context::new(Context::MAX_PRECISION).unwrap();
    assert_eq!(c.div(&Float::from(15), &Float::from(3)), Float::from(5));
    assert_eq!(c.sqrt(&Float::from(9)), Float::from(3));
    assert_eq!(c.cbrt(&Float::from(-27)), Float::from(-3));
    assert_eq!(c.hypot(&Float::from(3), &Float::from(4)), Float::from(5));
    assert_eq!(c.clear_status(), Status::EMPTY);

    let tiny = Float::from_parts(false, BigUint::ONE, -MAX_EXPONENT).unwrap();
    assert_eq!(c.hypot(&Float::ONE, &tiny), Float::ONE);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    for negative in [false, true] {
        let one = Float::ONE.with_sign(negative);
        assert_eq!(c.add(&one, &tiny), one);
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        assert_eq!(c.sub(&one, &tiny), one);
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    let mut c = c.with_exponents(-MAX_EXPONENT + 8, MAX_EXPONENT).unwrap();
    let normal = Float::from_parts(false, BigUint::ONE, c.exponents().0).unwrap();
    let correction = Float::from_parts(false, BigUint::ONE, c.etiny() - 4).unwrap();
    assert_eq!(c.sub(&normal, &correction), normal);
    assert_eq!(
        c.clear_status(),
        Status::SUBNORMAL | Status::UNDERFLOW | Status::INEXACT | Status::ROUNDED
    );
}

#[test]
#[cfg(target_pointer_width = "64")]
fn declined_expansions_report_storage_errors() {
    let exp = 1_i64 << 52;
    // A platform with a wider address space may accept this reservation.
    // Only exercise the failure path when the allocator declines it.
    if Vec::<u64>::new()
        .try_reserve_exact(exp as usize / 64)
        .is_ok()
    {
        return;
    }
    let x = Float::from_parts(false, BigUint::ONE, exp).unwrap();
    let mut c = Context::UNLIMITED;
    assert!(c.add(&x, &Float::ONE).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(c.hypot(&x, &Float::ONE).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(
        (-Float::ONE).checked_rem_euclid(&x),
        Err(ConversionError::Range)
    );
    assert_eq!((-Float::ONE).checked_div_euclid(&x), Ok(-Float::ONE));
    assert_eq!(x.to_bigint(), Err(ConversionError::Range));
    assert_eq!(x.to_ratio(), Err(ConversionError::Range));
    assert_eq!(x.to_decimal_exact(), Err(ConversionError::Range));
    let x = Float::from_parts(false, BigUint::ONE, -exp).unwrap();
    assert_eq!(x.to_ratio(), Err(ConversionError::Range));
    assert_eq!(x.to_decimal_exact(), Err(ConversionError::Range));
}

#[test]
#[cfg(target_pointer_width = "64")]
fn declined_maximum_precision_rounding_reports_storage() {
    let p = Context::MAX_PRECISION;
    if Vec::<u64>::new().try_reserve_exact(p / 64).is_ok() {
        return;
    }
    let mut c = Context::new(p).unwrap();
    let two = Float::from(2);
    for value in [
        c.div(&Float::ONE, &Float::from(3)),
        c.sqrt(&two),
        c.cbrt(&two),
        c.hypot(&Float::ONE, &Float::ONE),
    ] {
        assert!(value.is_nan());
    }
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);

    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT + 1).unwrap();
    assert_eq!(c.round(&huge), Float::INFINITY);
    assert_eq!(
        c.clear_status(),
        Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
    );
    c.rounding = Rounding::Down;
    assert!(c.round(&huge).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);

    assert!(c.next_minus(&Float::INFINITY).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(c.next_toward(&-Float::INFINITY, &Float::ZERO).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(c.next_plus(&Float::ONE).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(c.next_plus(&Float::ZERO).exponent(), c.etiny());
    assert_eq!(c.status(), Status::EMPTY);
}

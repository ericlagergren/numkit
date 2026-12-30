//! Elementary functions and shared arithmetic on binary and decimal floats.
#![cfg(feature = "alloc")]

use numkit::{
    Ball, BigInt, BigUint, Complex, ConversionError, Convert, Decimal, DivRem, Dual, Factors,
    Fixed64, Integrate, Interval, LinearTable, MAX_EXPONENT, Math, Neighbors, Polynomial,
    Population, QuadraticSurd, Quadrature, Rational, RootStop, Round, Rounding, Spacing, Status,
    Term,
    binary::{Context, Float},
};

#[test]
fn reference_values() {
    // MPFR 4.2 rounded to 160 significant bits with nearest-even ties.
    let mut c = Context::new(160).unwrap();
    let x = Float::from(0.75);
    let y = Float::from(1.5);
    for (actual, expected) in [
        (c.exp(&x), "0x877ceda33ee7bdea61ab771f73b887c95882356bp-158"),
        (
            c.exp2(&x),
            "0xd744fccad69d6af439a68bb9902d3fde1d733af5p-159",
        ),
        (
            c.exp_m1(&x),
            "0x8ef9db467dcf7bd4c356ee3ee7710f92b1046ad5p-159",
        ),
        (c.ln(&x), "-0x934b1089a6dc93c1df5bb3b60554e15187a486e6p-161"),
        (
            c.log2(&x),
            "-0xd47fcb8c0852f0c0bfe9dbebf2e8a45db61832b9p-161",
        ),
        (
            c.log10(&x),
            "-0xffdfe15de3c01bac1be2585c279c50a512b0b092p-163",
        ),
        (
            c.ln_1p(&x),
            "0x8f42faf3820681ef62cd2f9f1e35f2e7ca4f4817p-160",
        ),
        (c.sin(&x), "0xae7fe0b5fc786b2d966e1d6af140a488476747c2p-160"),
        (c.cos(&x), "0xbb4ff632a908f73ec151839cb9d993b4e0bfb8f2p-160"),
        (c.tan(&x), "0xee7d1b0887775f06184cd76c016f1b8cf16b6c47p-160"),
        (
            c.asin(&x),
            "0xd91a98ae3406e040ac1ed9b06af0fd0c48db6a12p-160",
        ),
        (
            c.acos(&x),
            "0xb9051c960ecaa428dd6deb6696c73c96092931ffp-160",
        ),
        (
            c.atan(&x),
            "0xa4bc7d1934f7092419a87f2a457dac9ee3f0868ap-160",
        ),
        (
            c.sin_pi(&x),
            "0xb504f333f9de6484597d89b3754abe9f1d6f60bbp-160",
        ),
        (
            c.cos_pi(&x),
            "-0xb504f333f9de6484597d89b3754abe9f1d6f60bbp-160",
        ),
        (
            c.sinh(&x),
            "0xd283596e9e347f2ee3cf47bf04aff55af5a1eda8p-160",
        ),
        (
            c.cosh(&x),
            "0xa5b82e8f2eb53c3d516f4a5f651914e536337401p-159",
        ),
        (
            c.tanh(&x),
            "0xa2991f2a97914139d5832bf78fb11448060b1352p-160",
        ),
        (
            c.asinh(&x),
            "0xb17217f7d1cf79abc9e3b39803f2f6af40f34326p-160",
        ),
        (
            c.acosh(&y),
            "0xf661657628b04ca5f0210254b4638106993d6466p-160",
        ),
        (
            c.atanh(&x),
            "0xf913957192d2baa37b4a4b67930df023261ae732p-160",
        ),
        (
            c.sqrt(&x),
            "0xddb3d742c265539d92ba16b83c5c1dc492ec1a66p-160",
        ),
        (
            c.cbrt(&x),
            "0xe89768578d13f79ed5d709a616d17f8b80da99a0p-160",
        ),
        (c.erf(&x), "0xb60e4bace872fb62865e59788aa6cee29a94f914p-160"),
        (
            c.erfc(&x),
            "0x93e368a62f1a093af3434d0eeab2623acad60dd8p-161",
        ),
        (
            c.gamma(&x),
            "0x9cda745a87b16013d7a9256698c602bbb7a79f92p-159",
        ),
        (
            c.pow(&x, &y),
            "0xa646e17211cbfeb62e0b910a2d4516536e3113cdp-160",
        ),
        (
            c.hypot(&x, &y),
            "0xd6a99b4b1f77dd1076b5904845b256270c619d91p-159",
        ),
        (
            c.atan2(&x, &y),
            "0xed63382b0dda7b456fe445ecbc3a8d036e141587p-161",
        ),
        (c.pi(), "0xc90fdaa22168c234c4c6628b80dc1cd129024e09p-158"),
        (c.e(), "0xadf85458a2bb4a9aafdc5620273d3cf1d8b9c584p-158"),
    ] {
        assert_eq!(actual, expected.parse().unwrap(), "{expected}");
    }
    assert_eq!(c.sin_cos(&x), (c.sin(&x), c.cos(&x)));
    assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
}

#[test]
fn exact_and_special() {
    let mut c = Context::UNLIMITED;
    assert_eq!(c.exp2(&Float::from(-2)), Float::from(0.25));
    assert_eq!(c.log2(&Float::from(0.125)), Float::from(-3));
    assert_eq!(c.log10(&Float::from(1000)), Float::from(3));
    assert_eq!(
        c.log_base(&Float::from(81), &Float::from(3)),
        Float::from(4)
    );
    assert_eq!(
        c.pow(&Float::from(16), &Float::from(-0.25)),
        Float::from(0.5)
    );
    assert_eq!(c.pow(&Float::from(9), &Float::from(1.5)), Float::from(27));
    assert_eq!(c.powi(&Float::from(-3), 5), Float::from(-243));
    assert_eq!(c.cbrt(&Float::from(-3.375)), Float::from(-1.5));
    assert_eq!(
        c.hypot3(&Float::ONE, &Float::from(2), &Float::from(2)),
        Float::from(3)
    );
    assert_eq!(c.gamma(&Float::from(10)), Float::from(362880));
    assert_eq!(c.cos_pi(&Float::from(11)), -Float::ONE);
    assert_eq!(c.sin_pi(&Float::from(-1.5)), Float::ONE);
    assert_eq!(c.cos_pi(&Float::from(-0.5)), Float::ZERO);
    assert_eq!(c.erfc(&-Float::INFINITY), Float::from(2));
    assert!(c.status().is_empty());
    assert!(c.cbrt(&Float::from(3)).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);

    let mut c = Context::default();
    assert!(c.sin(&-Float::ZERO).is_sign_negative());
    assert_eq!(c.atan2(&-Float::ZERO, &-Float::ZERO), -c.pi());
    assert_eq!(c.ln(&Float::ZERO), -Float::INFINITY);
    assert_eq!(c.gamma(&-Float::ZERO), -Float::INFINITY);
    assert!(c.status().contains(Status::DIVISION_BY_ZERO));
    for z in [
        c.asin(&Float::from(2)),
        c.acosh(&Float::ZERO),
        c.sin(&Float::INFINITY),
        c.pow(&Float::ZERO, &Float::ZERO),
        c.gamma(&Float::from(-2)),
        c.ln(&-Float::ONE),
    ] {
        assert!(z.is_nan());
    }
    assert!(c.status().contains(Status::INVALID_OPERATION));
}

#[test]
fn extreme_exponents_and_directions() {
    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT).unwrap();
    let tiny = Float::from_parts(false, BigUint::ONE, -MAX_EXPONENT).unwrap();
    let mut c = Context::new(128).unwrap();
    assert_eq!(c.log2(&huge), Float::from(MAX_EXPONENT));
    assert_eq!(huge.try_div_int(&Float::ONE), Ok(huge.clone()));
    let three_quarters = c.mul(&huge, &Float::from(0.75));
    assert_eq!(c.rem_near(&three_quarters, &huge), &three_quarters - &huge);
    assert_eq!(c.exp2(&Float::from(-MAX_EXPONENT)), tiny);
    assert_eq!(c.sin_pi(&huge), Float::ZERO);
    assert_eq!(c.cos_pi(&huge), Float::ONE);
    assert_eq!(c.exp_m1(&tiny), tiny);
    assert_eq!(c.ln_1p(&tiny), tiny);
    assert_eq!(c.hypot(&huge, &tiny), huge);
    let samples = [huge.clone(), huge.clone()];
    assert_eq!(c.mean(&samples).unwrap(), huge);
    assert_eq!(Float::rms_exact(&samples).unwrap(), huge);
    assert_eq!(c.weighted_mean(&samples, &samples).unwrap(), huge);
    assert_eq!(
        c.variance(&samples, Population::Sample).unwrap(),
        Float::ZERO
    );
    assert!(c.sin(&huge).is_nan());
    assert!(c.clear_status().contains(Status::INSUFFICIENT_STORAGE));
    c.rounding = Rounding::Floor;
    assert!(c.sin(&tiny) < tiny);
    assert!(c.ln_1p(&tiny) < tiny);
    assert!(c.gamma(&tiny) < huge);
    let mut wide = Context::new(512).unwrap().with_rounding(Rounding::Floor);
    assert!(wide.tanh(&Float::from(300)) < Float::ONE);
    let lo = c.pi();
    c.rounding = Rounding::Ceiling;
    assert!(c.exp_m1(&tiny) > tiny);
    assert!(c.tan(&tiny) > tiny);
    assert_eq!(
        c.pi() - lo,
        Float::from_parts(false, BigUint::ONE, -126).unwrap()
    );
    assert!(c.hypot(&huge, &tiny) > huge);
    let a = Float::from_parts(false, (BigUint::ONE << 2048usize) + 1u8, -1).unwrap();
    assert_eq!(c.sin_pi(&a), Float::ONE);
}

#[test]
fn exponential_ranges_use_the_destination() {
    let x = Float::from(1_000_000_000_000_000_000i64);
    let odd = &x + Float::ONE;
    let max = Float::from(f64::MAX);
    let overflow = Status::OVERFLOW | Status::INEXACT | Status::ROUNDED;
    for (mode, positive_infinity, negative_infinity) in [
        (Rounding::HalfEven, true, true),
        (Rounding::Down, false, false),
        (Rounding::Ceiling, true, false),
        (Rounding::Floor, false, true),
    ] {
        let mut c = Context::BINARY64.with_rounding(mode);
        let positive = if positive_infinity {
            &Float::INFINITY
        } else {
            &max
        };
        let negative = if negative_infinity {
            &Float::INFINITY
        } else {
            &max
        };
        assert_eq!(c.exp(&x), *positive);
        assert_eq!(c.clear_status(), overflow);
        assert_eq!(c.exp_m1(&x), *positive);
        assert_eq!(c.clear_status(), overflow);
        assert_eq!(c.cosh(&-&x), *positive);
        assert_eq!(c.clear_status(), overflow);
        assert_eq!(c.sinh(&-&x), -negative);
        assert_eq!(c.clear_status(), overflow);
        assert_eq!(c.pow(&Float::from(3), &x), *positive);
        assert_eq!(c.clear_status(), overflow);
        assert_eq!(c.pow(&Float::from(-3), &odd), -negative);
        assert_eq!(c.clear_status(), overflow);
    }

    let min = Float::from(f64::from_bits(1));
    let underflow = Status::UNDERFLOW | Status::SUBNORMAL | Status::INEXACT | Status::ROUNDED;
    for (mode, positive_away, negative_away) in [
        (Rounding::HalfUp, false, false),
        (Rounding::Floor, false, true),
        (Rounding::Ceiling, true, false),
        (Rounding::ZeroFiveUp, true, true),
    ] {
        let mut c = Context::BINARY64.with_rounding(mode);
        let positive = if positive_away { &min } else { &Float::ZERO };
        let negative = if negative_away { &min } else { &Float::ZERO };
        assert_eq!(c.exp(&-&x), *positive);
        assert_eq!(c.clear_status(), underflow);
        for (base, exponent) in [(Float::from(-3), -&odd), (Float::from(-0.75), odd.clone())] {
            let z = c.pow(&base, &exponent);
            assert_eq!(z.total_cmp(&-negative), core::cmp::Ordering::Equal);
            assert_eq!(c.clear_status(), underflow);
        }
    }

    let mut c = Context::BINARY64.with_rounding(Rounding::Ceiling);
    assert_eq!(c.exp_m1(&-&x), Float::from((-1.0f64).next_up()));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);

    let mut c = Context::BINARY64.with_rounding(Rounding::HalfUp);
    // The exact power lies on the underflow midpoint and rounds away.
    assert_eq!(c.powi(&Float::from(-2), -1075), -min);
    assert_eq!(c.clear_status(), underflow);
    // A large exponent by itself does not prove overflow near base one.
    let base = Float::ONE + Float::from_parts(false, BigUint::ONE, -60).unwrap();
    assert!(c.pow(&base, &x).is_finite());
}

#[test]
fn exponentials_at_wide_range_limits() {
    let mut c = Context::DEFAULT;
    let inexact = Status::INEXACT | Status::ROUNDED;
    let overflow = Status::OVERFLOW | inexact;
    let underflow = Status::UNDERFLOW | Status::SUBNORMAL | inexact;

    // (Emax + 1) ln(2) is approximately 693147180559945309.417.
    let below = Float::from(693_147_180_559_945_309i64);
    let above = &below + Float::ONE;
    assert_eq!(c.exp(&below).adjusted(), MAX_EXPONENT);
    assert_eq!(c.clear_status(), inexact);
    assert_eq!(c.exp(&above), Float::INFINITY);
    assert_eq!(c.clear_status(), overflow);
    assert_eq!(c.exp_m1(&above), Float::INFINITY);
    assert_eq!(c.clear_status(), overflow);
    assert_eq!(
        c.exp(&Float::from(700_000_000_000_000_000i64)),
        Float::INFINITY
    );
    assert_eq!(c.clear_status(), overflow);

    // The factor of two moves the hyperbolic cutoff one exponent higher.
    assert_eq!(c.cosh(&above).adjusted(), MAX_EXPONENT);
    assert_eq!(c.clear_status(), inexact);
    let above_hyperbolic = above + Float::ONE;
    assert_eq!(c.cosh(&above_hyperbolic), Float::INFINITY);
    assert_eq!(c.clear_status(), overflow);
    assert_eq!(c.sinh(&-above_hyperbolic), -Float::INFINITY);
    assert_eq!(c.clear_status(), overflow);

    // (1 - Etiny) ln(2) is approximately 693147180559945345.461.
    let min = Float::from_parts(false, BigUint::ONE, c.etiny()).unwrap();
    assert_eq!(c.exp(&Float::from(-693_147_180_559_945_345i64)), min);
    assert_eq!(c.clear_status(), underflow);
    assert_eq!(
        c.exp(&Float::from(-693_147_180_559_945_346i64)),
        Float::ZERO
    );
    assert_eq!(c.clear_status(), underflow);
}

#[test]
#[cfg(target_pointer_width = "64")]
fn large_exponentiation_work_reports_storage() {
    let p = Context::MAX_PRECISION / 2;
    let mut c = Context::new(p).unwrap();
    // Only assert storage failure if the allocator declines the work.
    let unavailable = |bits: usize| {
        Vec::<u64>::new()
            .try_reserve_exact(bits.div_ceil(64))
            .is_err()
    };
    if unavailable(p) {
        for exp in [Context::exp, Context::exp_m1] {
            assert!(exp(&mut c, &Float::ONE).is_nan());
            assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
    }

    let x = Float::from_parts(false, (BigUint::ONE << (1usize << 21)) + 1u8, 0).unwrap();
    for count in [1usize << 30, 1usize << 34] {
        if unavailable(count * x.precision()) {
            assert!(c.pow(&x, &Float::from(count)).is_nan());
            assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
    }
}

#[test]
fn large_powers_refine_the_range_bound() {
    let mut c = Context::DEFAULT.with_rounding(Rounding::Floor);
    let power = Float::from(700_000_000_000_000_000i64);
    let odd = &power + Float::ONE;
    let three = Float::from(3);
    let overflow = Status::OVERFLOW | Status::INEXACT | Status::ROUNDED;
    let underflow = Status::UNDERFLOW | Status::SUBNORMAL | Status::INEXACT | Status::ROUNDED;
    assert_eq!(c.pow(&three, &power), c.next_minus(&Float::INFINITY));
    assert_eq!(c.clear_status(), overflow);
    assert_eq!(c.pow(&-&three, &odd), -Float::INFINITY);
    assert_eq!(c.clear_status(), overflow);

    let min = Float::from_parts(false, BigUint::ONE, c.etiny()).unwrap();
    let zero = c.pow(&three, &-&power);
    assert!(zero.is_zero() && !zero.is_sign_negative());
    assert_eq!(c.clear_status(), underflow);
    assert_eq!(c.pow(&-three, &-odd), -min);
    assert_eq!(c.clear_status(), underflow);

    // The coarse bound also admits large powers that stay in range.
    let result = c.pow(&Float::from(3), &Float::from(500_000_000_000_000_000i64));
    assert!(result.is_finite() && result > Float::ONE);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
}

#[test]
fn large_powers_keep_the_displacement_of_bases_near_one() {
    let mut c = Context::DEFAULT;
    let delta = Float::from_parts(false, BigUint::ONE, -150).unwrap();
    let large = Float::from_parts(false, BigUint::ONE, 210).unwrap();
    let within = Float::from_parts(false, BigUint::ONE, 208).unwrap();
    let inexact = Status::INEXACT | Status::ROUNDED;
    let overflow = Status::OVERFLOW | inexact;
    let underflow = Status::UNDERFLOW | Status::SUBNORMAL | inexact;

    for (base, grows_with_positive) in [(Float::ONE + &delta, true), (Float::ONE - &delta, false)] {
        let outward = large.clone().with_sign(!grows_with_positive);
        assert_eq!(c.pow(&base, &outward), Float::INFINITY);
        assert_eq!(c.clear_status(), overflow);
        let zero = c.pow(&base, &-outward);
        assert!(zero.is_zero() && !zero.is_sign_negative());
        assert_eq!(c.clear_status(), underflow);

        for exponent in [&within, &-&within] {
            let result = c.pow(&base, exponent);
            assert!(result.is_finite() && !result.is_zero());
            assert_eq!(
                result > Float::ONE,
                exponent.is_sign_negative() != grows_with_positive
            );
            assert_eq!(c.clear_status(), inexact);
        }
    }
}

#[test]
fn powers_can_refine_past_a_wide_range_boundary() {
    // Floors of 2^600 times n ln(2) for n = Emax + 1 and 1 - Etiny.
    let cutoffs = [
        concat!(
            "99e8db03256ce5d6acfb96c80e9d8528fdd4dcfc11f600eb9ed9a1fcaccc5f72f",
            "765ad3893aa5ea768120e22a6dd2b11f0c4e80cead0ba2b192a894d428709e41",
            "016d2a2497a9f44bb4f26bd999c1a62e588d",
        ),
        concat!(
            "99e8db03256ce8175fc97c31f0e8f37921dc8b08e797ba7eb573def11d1c7373a",
            "1f196be7f576d587f91f787e4ce1a28161298c097a8b12df0e0b80138f32763e",
            "b97181ae1111850255feead0d109af9fc0d8",
        ),
    ];
    let delta = Float::from_parts(false, BigUint::ONE, -800).unwrap();
    let mut c = Context::DEFAULT;
    let max = c.next_minus(&Float::INFINITY);
    let min = Float::from_parts(false, BigUint::ONE, c.etiny()).unwrap();
    let inexact = Status::INEXACT | Status::ROUNDED;
    let underflow = Status::UNDERFLOW | Status::SUBNORMAL | inexact;
    for delta in [delta.clone(), -delta] {
        let base = Float::ONE + &delta;
        for (hex, grows) in cutoffs.into_iter().zip([true, false]) {
            let floor = BigUint::parse_bytes(hex.as_bytes(), 16).unwrap();
            for crossed in [false, true] {
                let sig = &floor + u8::from(crossed);
                let exponent =
                    Float::from_parts(delta.is_sign_negative() == grows, sig, 200).unwrap();
                if grows {
                    c.rounding = Rounding::Floor;
                    assert_eq!(c.pow(&base, &exponent), max);
                    let flags = if crossed {
                        inexact | Status::OVERFLOW
                    } else {
                        inexact
                    };
                    assert_eq!(c.clear_status(), flags);
                } else {
                    c.rounding = Rounding::HalfEven;
                    let expected = if crossed { &Float::ZERO } else { &min };
                    assert_eq!(c.pow(&base, &exponent), *expected);
                    assert_eq!(c.clear_status(), underflow);
                }
            }
        }
    }
}

#[test]
fn shared_math() {
    fn calculation<T: Math + From<i32> + core::fmt::Debug>() {
        let (a, b, c) = (T::from(3), T::from(4), T::from(5));
        assert_eq!(a.try_hypot(&b).unwrap(), c);
        assert_eq!(b.try_gamma().unwrap(), T::from(6));
        assert_eq!(a.try_pow(&b).unwrap(), T::from(81));
        assert_eq!(T::try_mean_exact(&[a.clone(), c]).unwrap(), b);
        assert_eq!(T::try_norm_l2_exact(&[a, b]).unwrap(), T::from(5));
        let coefficients = [T::from(1), T::from(0), T::from(-4)];
        let p = Polynomial::new(&coefficients);
        assert_eq!(
            p.evaluate_with_derivative(&T::from(2)).unwrap(),
            (T::from(0), T::from(4))
        );
        assert_eq!(
            p.root(T::from(0), T::from(4), 20).unwrap().stop,
            RootStop::Exact
        );
    }
    calculation::<Float>();
    calculation::<Decimal>();
    let f = Float::from(1.25);
    let mut decimal = numkit::Context::new(30).unwrap();
    assert_eq!(decimal.add(&Decimal::ONE, &f), Decimal::new(225, 2));
    assert_eq!(decimal.gamma(&Float::from(4)), Decimal::from(6));
    assert_eq!(
        decimal
            .eval_with((&f, &Decimal::ONE), |(x, y)| x + y)
            .unwrap(),
        Decimal::new(225, 2)
    );
    assert_eq!(Fixed64::<2>::try_from_exact(&f).unwrap().raw(), 125);
    assert_eq!(Float::try_from_exact(&Decimal::new(125, 2)), Ok(f.clone()));
    assert_eq!(
        Float::try_from_exact(&Decimal::new(1, 1)),
        Err(ConversionError::Inexact)
    );
    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT).unwrap();
    assert_eq!(Decimal::try_from_exact(&huge), Err(ConversionError::Range));
    let z = Complex::new(Float::from(3), Float::from(4));
    assert_eq!(z.try_abs().unwrap(), Float::from(5));
    assert_eq!(
        Dual::variable(Float::ZERO).try_sin().unwrap().derivative,
        Float::ONE
    );
}

#[test]
fn fractions_and_series() {
    fn finite_fraction<C: numkit::FloatContext>(cx: &mut C) -> Option<C::Value> {
        let terms = core::iter::repeat_n(
            Term {
                a: C::ONE,
                b: C::ONE,
            },
            3,
        );
        cx.wallis(terms)
    }
    let mut c = Context::new(150).unwrap();
    assert_eq!(finite_fraction(&mut c), Some(Float::from(1.5)));
    assert_eq!(
        finite_fraction(&mut numkit::Context::default()),
        Some(Decimal::new(15, 1))
    );
    let x = Float::from(-1.25);
    assert!(
        x.continued_fraction()
            .unwrap()
            .eq([-2, 1, 3].map(BigInt::from))
    );
    assert_eq!(x.convergents().unwrap().last(), Some(x.to_ratio().unwrap()));
    assert_eq!(
        c.pi().limit_denominator(113).unwrap(),
        (355.into(), 113u8.into())
    );
    let ones = core::iter::repeat_n(
        Term {
            a: Float::ONE,
            b: Float::ONE,
        },
        240,
    );
    let wallis = c.wallis(ones.clone()).unwrap();
    assert_eq!(c.lentz(ones).unwrap(), wallis);
    assert_eq!(wallis.to_f64().value(), (1.0 + 5.0_f64.sqrt()) / 2.0);
    let terms = |i: u64| Factors {
        a: Float::ONE,
        b: Float::ONE,
        p: Float::ONE,
        q: Float::from(i.max(1)),
    };
    assert_eq!(c.binary_split(0..64, terms), c.e());
    assert_eq!(c.binary_split_dynamic(128, terms), Some(c.e()));
}

#[test]
fn reductions_and_enclosures() {
    let xs = [1, 3, 5].map(Float::from);
    let mut sample = xs.clone();
    assert_eq!(Float::median_exact(&mut sample), Ok(Float::from(3)));
    assert_eq!(Float::quantile_exact(&mut sample, 1, 4), Ok(Float::from(2)));
    let mut weighted = [(Float::from(1), 2), (Float::from(3), 2)];
    assert_eq!(
        Float::weighted_quantile_exact(&mut weighted, 1, 2, numkit::QuantileMethod::Type7),
        Ok(Float::from(2))
    );
    let mut c = Context::new(125).unwrap();
    assert_eq!(c.variance(&xs, Population::Sample).unwrap(), Float::from(4));
    assert_eq!(c.std_dev(&xs, Population::Sample).unwrap(), Float::from(2));
    assert_eq!(
        c.covariance(&xs, &xs, Population::Sample).unwrap(),
        Float::from(4)
    );
    assert_eq!(
        c.rms(&[Float::from(3), Float::from(-3)]).unwrap(),
        Float::from(3)
    );
    assert_eq!(
        Float::try_integrate_exact(&xs, Float::ONE, Quadrature::Simpson).unwrap(),
        Float::from(6)
    );
    assert_eq!(
        Float::mean_exact(&[1, 1, 2].map(Float::from)),
        Err(ConversionError::Inexact)
    );
    let points = [(Float::ZERO, Float::ONE), (Float::from(2), Float::from(3))];
    assert_eq!(
        LinearTable::new(&points).unwrap().at(&Float::ONE).unwrap(),
        Float::from(2)
    );
    let bounds = Interval::from_rational(&Rational::new(1, 3).unwrap(), &mut c).unwrap();
    let ball = Ball::from_interval_with(bounds.clone(), &mut c).unwrap();
    assert!(ball.interval_with(&mut c).unwrap().encloses(bounds));
    let root = QuadraticSurd::sqrt(Rational::from_integer(2))
        .unwrap()
        .enclose(&mut c)
        .unwrap();
    assert!(root.square_with(&mut c).unwrap().contains(Float::from(2)));
}

#[test]
fn integer_and_spacing() {
    let x = Float::from(-7.5);
    let y = Float::from(2);
    assert_eq!(
        x.try_div_rem_euclid(&y).unwrap(),
        (Float::from(-4), Float::from(0.5))
    );
    assert_eq!(x.try_rem_near(&y).unwrap(), Float::from(0.5));
    assert_eq!(x.try_floor().unwrap(), Float::from(-8));
    assert_eq!(x.try_ceil().unwrap(), Float::from(-7));
    let mut c = Context::BINARY32;
    assert_eq!(c.min_mag(&x, &y), y);
    assert_eq!(c.logb(&x), Float::from(2));
    assert!(c.is_subnormal(&Float::from(f32::from_bits(1))));
    assert!(c.min(&Float::ZERO, &-Float::ZERO).is_sign_negative());
    assert_eq!(c.div_rem(&x, &y), (Float::from(-3), Float::from(-1.5)));
    assert_eq!(c.rem_near(&x, &y), Float::from(0.5));
    assert_eq!(c.floor(&x), Float::from(-8));
    assert_eq!(c.ceil(&x), Float::from(-7));
    c.clear_status();
    for z in [
        0.0,
        -0.0,
        1.0,
        -1.0,
        f32::MAX,
        f32::MIN_POSITIVE,
        f32::from_bits(1),
        f32::INFINITY,
    ] {
        let x = Float::from(z);
        assert_eq!(
            c.next_plus(&x).to_f32().value().to_bits(),
            z.next_up().to_bits()
        );
        assert_eq!(
            c.next_minus(&x).to_f32().value().to_bits(),
            z.next_down().to_bits()
        );
    }
    assert!(c.status().is_empty());
    let up = Float::ONE.next_up();
    assert_eq!(up.to_f64(), numkit::Conversion::Exact(1.0f64.next_up()));
    assert_eq!(up.try_spacing_down().unwrap(), &up - Float::ONE);
    let d = x.try_ulp_distance(&up).unwrap();
    assert_eq!(x.try_next_up_by_wide(d).unwrap(), up);
    assert_eq!(up.try_next_down_by_wide(d).unwrap(), x);
}

#[test]
fn binary_expressions() {
    let mut c = Context::new(160)
        .unwrap()
        .with_traps(Status::DIVISION_BY_ZERO);
    let x = Float::from(0.5);
    let g = c.gamma(&x);
    let pi = Context::new(200).unwrap().pi();
    assert_eq!(g, c.sqrt(&pi));
    let third = c.eval(|f| f(&Float::ONE) / 3).unwrap();
    assert_eq!(third.precision(), 160);
    assert_eq!(
        c.eval_with((&third, &third), |(a, b)| a + b * 2),
        Ok(Float::ONE)
    );
    assert_eq!(
        c.eval_with([&third, &x], |[a, b]| -b.mul_add(&a, &a)),
        Ok(-x)
    );
    assert_eq!(c.eval(|f| f(&third) / 0), Err(Status::DIVISION_BY_ZERO));
    assert_eq!(c.eval(|f| f(&Float::ONE).sqrt()), Ok(Float::ONE));
    assert!(
        c.status()
            .contains(Status::DIVISION_BY_ZERO | Status::INEXACT)
    );
}

#[test]
fn directed_rounding_near_integers() {
    let delta = Float::from_parts(false, BigUint::ONE, -500).unwrap();
    let below = Float::ONE - &delta;
    let above = Float::ONE + &delta;
    let mut c = Context::DEFAULT.with_rounding(Rounding::Floor);
    assert_eq!(c.exp2(&below), Float::from(2).next_down());
    assert_eq!(c.gamma(&above), Float::ONE.next_down());
    assert_eq!(c.ln(&below), (-&delta).next_down());
    assert_eq!(
        c.log2(&(Float::from(4) - &delta)),
        Float::from(2).next_down()
    );
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.exp2(&above), Float::from(2).next_up());
    assert_eq!(c.gamma(&below), Float::ONE.next_up());
    assert_eq!(c.log2(&(Float::from(4) + delta)), Float::from(2).next_up());
}

#[test]
fn odd_powers_near_negative_one() {
    let delta: Float = "0x1p-160".parse().unwrap();
    let x = -(Float::ONE + delta);
    let mut c = Context::DEFAULT;
    let minus_one = -Float::ONE;
    assert_eq!(c.powi(&x, 1001), minus_one);
    assert_eq!(c.powi(&x, -1001), minus_one);
    c.rounding = Rounding::Floor;
    assert_eq!(c.powi(&x, 1001), minus_one.next_down());
    assert_eq!(c.powi(&x, -1001), minus_one);
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.powi(&x, 1001), minus_one);
    assert_eq!(c.powi(&x, -1001), minus_one.next_up());
}

#[test]
fn binary_quotient_at_the_precision_boundary() {
    let x = Float::from_parts(false, BigUint::ONE, numkit::MAX_PRECISION as i64 + 1).unwrap();
    let three = Float::from(3);
    assert_eq!(x.try_rem_near(&three).unwrap(), -Float::ONE);
    let (q, r) = x.try_div_rem_euclid(&three).unwrap();
    // The even quotient has one trailing bit removed during normalization.
    assert_eq!(q.precision(), numkit::MAX_PRECISION - 1);
    assert_eq!(q.exponent(), 1);
    assert_eq!(r, Float::from(2));
}

#[test]
fn mixed_destination_preserves_long_binary_input() {
    let x = Float::from_parts(false, BigUint::ONE, -500).unwrap();
    let mut cx = numkit::Context::UNLIMITED;
    let mut dst = Decimal::ZERO;
    cx.add_into(&mut dst, &x, &Decimal::ZERO);
    assert_eq!(dst, x.to_decimal_exact().unwrap());
}

#[test]
fn small_angles_from_long_operands() {
    // y/x lies just above a rounding boundary and atan(y/x) just below.
    let y = Float::from_parts(false, BigUint::ONE, -15).unwrap();
    let x = Float::from(2) - Float::from_parts(false, 7u8.into(), -53).unwrap();
    let mut c = Context::new(1).unwrap().with_rounding(Rounding::Down);
    assert_eq!(
        c.atan2(&y, &x),
        Float::from_parts(false, BigUint::ONE, -17).unwrap()
    );
    assert_eq!(
        c.atan2(&-&y, &x),
        Float::from_parts(true, BigUint::ONE, -17).unwrap()
    );
    c.rounding = Rounding::Up;
    assert_eq!(
        c.atan2(&y, &x),
        Float::from_parts(false, BigUint::ONE, -16).unwrap()
    );
}

#[test]
fn out_of_range_binary_base_pow_overflow_underflow_and_directions() {
    const ALL_MODES: [Rounding; 10] = [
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
    let overflow = Status::OVERFLOW | Status::INEXACT | Status::ROUNDED;
    let underflow = Status::UNDERFLOW | Status::SUBNORMAL | Status::INEXACT | Status::ROUNDED;

    let max_default = Context::default().next_minus(&Float::INFINITY);
    let min_default = Float::from_parts(false, BigUint::ONE, Context::DEFAULT.etiny()).unwrap();
    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT + 10).unwrap();
    let tiny = Float::from_parts(false, BigUint::ONE, -(MAX_EXPONENT + 10)).unwrap();
    let exp_gt_one = Float::from(1.7);

    let overflow_infinity = |mode: Rounding, neg: bool| {
        matches!(
            mode,
            Rounding::HalfEven
                | Rounding::HalfUp
                | Rounding::HalfDown
                | Rounding::HalfCeiling
                | Rounding::HalfFloor
                | Rounding::Up
        ) || (mode == Rounding::Ceiling && !neg)
            || (mode == Rounding::Floor && neg)
    };
    let underflow_away = |mode: Rounding, neg: bool| {
        matches!(mode, Rounding::Up | Rounding::ZeroFiveUp)
            || (mode == Rounding::Ceiling && !neg)
            || (mode == Rounding::Floor && neg)
    };

    for mode in ALL_MODES {
        // Exact #1274 probe: huge^(1.7) must overflow, never INSUFFICIENT_STORAGE.
        let mut c = Context::DEFAULT
            .with_rounding(mode)
            .with_traps(Status::OVERFLOW);
        let got = c.pow(&huge, &exp_gt_one);
        let want = if overflow_infinity(mode, false) {
            Float::INFINITY
        } else {
            max_default.clone()
        };
        assert_eq!(got, want, "huge^1.7 mode={mode:?}");
        assert!(!got.is_sign_negative());
        assert_eq!(c.check(), Err(Status::OVERFLOW));
        assert_eq!(c.clear_status(), overflow);
        assert_eq!(c.check(), Ok(()));

        // Tiny^(-1.7) must also overflow; huge^(-1.7) and tiny^(1.7) must underflow.
        assert_eq!(c.pow(&tiny, &-&exp_gt_one), want);
        assert_eq!(c.clear_status(), overflow);

        let mut u = Context::DEFAULT
            .with_rounding(mode)
            .with_traps(Status::UNDERFLOW);
        let want_u = if underflow_away(mode, false) {
            min_default.clone()
        } else {
            Float::ZERO
        };
        for (b, e) in [(&huge, &-&exp_gt_one), (&tiny, &exp_gt_one)] {
            let z = u.pow(b, e);
            assert_eq!(z.total_cmp(&want_u), core::cmp::Ordering::Equal);
            assert_eq!(u.check(), Err(Status::UNDERFLOW));
            assert_eq!(u.clear_status(), underflow);
        }

        // Negative non-power-of-two out-of-range base with signed integer powers.
        let huge_odd = Float::from_parts(true, BigUint::from(3u8), MAX_EXPONENT + 10).unwrap();
        let tiny_odd = Float::from_parts(true, BigUint::from(3u8), -(MAX_EXPONENT + 10)).unwrap();

        let neg_over = if overflow_infinity(mode, true) {
            -Float::INFINITY
        } else {
            -&max_default
        };
        let neg_under = if underflow_away(mode, true) {
            -&min_default
        } else {
            -Float::ZERO
        };

        for (b, e, expected) in [
            (&huge_odd, Float::from(3), &neg_over),
            (&huge_odd, Float::from(2), &want),
            (&tiny_odd, Float::from(-1), &neg_over),
            (&tiny_odd, Float::from(-2), &want),
        ] {
            let z = c.pow(b, &e);
            assert_eq!(z.total_cmp(expected), core::cmp::Ordering::Equal);
            assert_eq!(c.clear_status(), overflow);
        }

        for (b, e, expected) in [
            (&huge_odd, Float::from(-3), &neg_under),
            (&huge_odd, Float::from(-2), &want_u),
            (&tiny_odd, Float::from(3), &neg_under),
        ] {
            let z = u.pow(b, &e);
            assert_eq!(z.total_cmp(expected), core::cmp::Ordering::Equal);
            assert_eq!(u.clear_status(), underflow);
        }
    }

    // Verify sticky status preservation across calls and unrelated trap masks.
    let mut c = Context::DEFAULT.with_traps(Status::DIVISION_BY_ZERO);
    let _ = c.div(&Float::ONE, &Float::ZERO);
    assert_eq!(c.status(), Status::DIVISION_BY_ZERO);
    assert_eq!(c.pow(&huge, &exp_gt_one), Float::INFINITY);
    assert_eq!(c.status(), Status::DIVISION_BY_ZERO | overflow);
    assert_eq!(c.check(), Err(Status::DIVISION_BY_ZERO));

    let mut clean = Context::DEFAULT.with_traps(Status::UNDERFLOW | Status::INVALID_OPERATION);
    assert_eq!(clean.pow(&huge, &exp_gt_one), Float::INFINITY);
    assert_eq!(clean.check(), Ok(()));
    assert_eq!(clean.clear_status(), overflow);
}

#[test]
fn out_of_range_binary_base_pow_reenters_range_and_signs() {
    const ALL_MODES: [Rounding; 10] = [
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
    let inexact = Status::INEXACT | Status::ROUNDED;
    let overflow = Status::OVERFLOW | inexact;
    let underflow = Status::UNDERFLOW | Status::SUBNORMAL | inexact;

    // 3 * 2^(MAX_EXPONENT + 10) = 6 * 2^(4 * 250_000_000_000_000_002)
    // since MAX_EXPONENT + 10 = 1_000_000_000_000_000_009 = 4 * 250_000_000_000_000_002 + 1.
    let huge_3 = Float::from_parts(false, BigUint::from(3u8), MAX_EXPONENT + 10).unwrap();
    // 5 * 2^(-(MAX_EXPONENT + 10)) = 40 * 2^(4 * (-250_000_000_000_000_003)).
    let tiny_5 = Float::from_parts(false, BigUint::from(5u8), -(MAX_EXPONENT + 10)).unwrap();
    let q_huge = 250_000_000_000_000_002i64;
    let q_tiny = -250_000_000_000_000_003i64;

    let shift_pow2 = |v: &Float, k: i64| {
        Float::from_parts(
            v.is_sign_negative(),
            v.significand().clone(),
            v.exponent() + k,
        )
        .unwrap()
    };

    for mode in ALL_MODES {
        let mut c = Context::DEFAULT.with_rounding(mode);
        for e_sign in [false, true] {
            let y = Float::from(if e_sign { -0.25 } else { 0.25 });

            let got_huge = c.pow(&huge_3, &y);
            assert_eq!(c.clear_status(), inexact);
            let oracle_huge = shift_pow2(
                &c.pow(&Float::from(6), &y),
                if e_sign { -q_huge } else { q_huge },
            );
            assert_eq!(c.clear_status(), inexact);
            assert_eq!(got_huge, oracle_huge, "huge_3^{y} mode={mode:?}");

            let got_tiny = c.pow(&tiny_5, &y);
            assert_eq!(c.clear_status(), inexact);
            let oracle_tiny = shift_pow2(
                &c.pow(&Float::from(40), &y),
                if e_sign { -q_tiny } else { q_tiny },
            );
            assert_eq!(c.clear_status(), inexact);
            assert_eq!(got_tiny, oracle_tiny, "tiny_5^{y} mode={mode:?}");
        }
    }

    // Power-of-two out-of-range base with non-dyadic fractional exponent and its negative,
    // verified against an exact exponent split + exp2(frac) oracle.
    let huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT + 10).unwrap();
    let tiny = Float::from_parts(false, BigUint::ONE, -(MAX_EXPONENT + 10)).unwrap();
    let third = Float::from(0.3);
    for b in [&huge, &tiny] {
        for y in [third.clone(), -&third] {
            let (whole, frac) = (Float::from(b.exponent()) * &y).split().unwrap();
            let whole = i64::try_from(&whole).unwrap();
            let mut floor_c = Context::DEFAULT.with_rounding(Rounding::Floor);
            let mut ceil_c = Context::DEFAULT.with_rounding(Rounding::Ceiling);
            let mut even_c = Context::DEFAULT;

            let lo = floor_c.pow(b, &y);
            let hi = ceil_c.pow(b, &y);
            let mid = even_c.pow(b, &y);
            assert_eq!(lo, shift_pow2(&floor_c.exp2(&frac), whole));
            assert_eq!(hi, shift_pow2(&ceil_c.exp2(&frac), whole));
            assert_eq!(mid, shift_pow2(&even_c.exp2(&frac), whole));
            assert_eq!(even_c.next_plus(&lo), hi);
            assert!(lo <= mid && mid <= hi);
            assert_eq!(floor_c.clear_status(), inexact);
            assert_eq!(ceil_c.clear_status(), inexact);
            assert_eq!(even_c.clear_status(), inexact);
        }
    }

    // Re-entering subnormal range of DEFAULT via negative fractional exponent.
    let sub_exp = -Float::from_parts(false, (BigUint::ONE << 56usize) + 1u8, -56).unwrap();
    let mut c = Context::DEFAULT;
    let sub = c.pow(&huge, &sub_exp);
    assert!(c.is_subnormal(&sub) && !sub.is_zero());
    assert_eq!(c.clear_status(), underflow);

    // Exact dyadic roots on out-of-range bases (both power-of-two and non-power-of-two).
    let even_huge = Float::from_parts(false, BigUint::ONE, MAX_EXPONENT + 9).unwrap();
    let exact_pos = c.pow(&even_huge, &Float::from(0.125));
    let exact_neg = c.pow(&even_huge, &Float::from(-0.125));
    assert_eq!(
        exact_pos,
        Float::from_parts(false, BigUint::ONE, 125_000_000_000_000_001).unwrap()
    );
    assert_eq!(
        exact_neg,
        Float::from_parts(false, BigUint::ONE, -125_000_000_000_000_001).unwrap()
    );
    assert_eq!(c.status(), Status::EMPTY);

    let nine_even_huge = Float::from_parts(false, BigUint::from(9u8), MAX_EXPONENT + 9).unwrap();
    assert_eq!(
        c.pow(&nine_even_huge, &Float::from(0.5)),
        Float::from_parts(false, BigUint::from(3u8), 500_000_000_000_000_004).unwrap()
    );
    assert_eq!(c.status(), Status::EMPTY);

    // Boundary base at the maximum constructible Float exponent (±(MAX_EXPONENT + MAX_PRECISION)).
    let max_part_exp = MAX_EXPONENT + Context::MAX_PRECISION as i64;
    let edge_huge = Float::from_parts(false, BigUint::ONE, max_part_exp).unwrap();
    let edge_tiny = Float::from_parts(false, BigUint::ONE, -max_part_exp).unwrap();
    assert_eq!(c.pow(&edge_huge, &Float::from(1.7)), Float::INFINITY);
    assert_eq!(c.clear_status(), overflow);
    assert_eq!(c.pow(&edge_tiny, &Float::from(-1.7)), Float::INFINITY);
    assert_eq!(c.clear_status(), overflow);
    let edge_pos = c.pow(&edge_huge, &Float::from(0.25));
    let edge_neg = c.pow(&edge_tiny, &Float::from(0.25));
    assert!(c.is_normal(&edge_pos) && c.is_normal(&edge_neg));
    assert_eq!(c.clear_status(), inexact);

    // Negative out-of-range base: odd vs even integers and wide significand with -1.
    let neg_huge = Float::from_parts(true, BigUint::from(3u8), MAX_EXPONENT + 10).unwrap();
    let neg_sub = c.pow(&neg_huge, &Float::from(-1));
    assert!(neg_sub.is_sign_negative() && c.is_subnormal(&neg_sub));
    assert_eq!(c.clear_status(), underflow);
    let wide_neg =
        Float::from_parts(true, (BigUint::ONE << 60_000usize) + 1u8, MAX_EXPONENT + 10).unwrap();
    assert_eq!(
        c.pow(&wide_neg, &Float::from(-1)).total_cmp(&-Float::ZERO),
        core::cmp::Ordering::Equal
    );
    assert_eq!(c.clear_status(), underflow);
    let min_default = Float::from_parts(false, BigUint::ONE, Context::DEFAULT.etiny()).unwrap();
    for mode in [Rounding::Floor, Rounding::Up, Rounding::ZeroFiveUp] {
        let mut r = Context::DEFAULT.with_rounding(mode);
        let z = r.pow(&wide_neg, &Float::from(-1));
        assert_eq!(z.total_cmp(&-&min_default), core::cmp::Ordering::Equal);
        assert_eq!(r.clear_status(), underflow);
    }
    assert!(c.pow(&neg_huge, &Float::from(0.5)).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);

    // Re-entering BINARY64 range from out-of-range base, verified against a 200-bit oracle.
    let tiny_exp = Float::from_parts(false, BigUint::ONE, -50).unwrap();
    let mut wide = Context::new(200).unwrap();
    let mut b64_floor = Context::BINARY64.with_rounding(Rounding::Floor);
    let mut b64_ceil = Context::BINARY64.with_rounding(Rounding::Ceiling);
    let mut b64_even = Context::BINARY64;
    for y in [tiny_exp.clone(), -&tiny_exp] {
        let (whole, frac) = (Float::from(huge_3.exponent()) * &y).split().unwrap();
        let whole = i64::try_from(&whole).unwrap();
        let sig_pow = wide.pow(&Float::from(3), &y);
        let frac_pow = wide.exp2(&frac);
        let ref_val = shift_pow2(&wide.mul(&sig_pow, &frac_pow), whole);

        let lo = b64_floor.pow(&huge_3, &y);
        let hi = b64_ceil.pow(&huge_3, &y);
        let mid = b64_even.pow(&huge_3, &y);
        assert_eq!(b64_floor.clear_status(), inexact);
        assert_eq!(b64_ceil.clear_status(), inexact);
        assert_eq!(b64_even.clear_status(), inexact);
        assert!(b64_even.is_normal(&mid));
        assert_eq!(b64_even.next_plus(&lo), hi);
        assert_eq!(lo, b64_floor.round(&ref_val));
        assert_eq!(hi, b64_ceil.round(&ref_val));
        assert_eq!(mid, b64_even.round(&ref_val));
        assert_eq!(b64_even.clear_status(), inexact);
    }

    // Exact context: exact roots succeed; repeating/non-representable powers report appropriately.
    let mut exact = Context::UNLIMITED;
    assert_eq!(
        exact.pow(&even_huge, &Float::from(-0.5)),
        Float::from_parts(false, BigUint::ONE, -500_000_000_000_000_004).unwrap()
    );
    assert_eq!(exact.status(), Status::EMPTY);
    assert!(exact.pow(&wide_neg, &Float::from(-1)).is_nan());
    assert_eq!(exact.clear_status(), Status::INVALID_OPERATION);
    assert!(exact.pow(&huge, &Float::from(1.7)).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
}

#[test]
fn hypot_nan_and_infinity_precedence() {
    let pos_snan = Float::SNAN;
    let neg_snan = Float::SNAN.with_sign(true);
    let pos_qnan = Float::NAN;
    let neg_qnan = Float::NAN.with_sign(true);
    let pos_inf = Float::INFINITY;
    let neg_inf = -Float::INFINITY;
    let one = Float::ONE;
    let mut c = Context::BINARY64;

    for (x, y, expected_neg) in [
        (&neg_snan, &one, true),
        (&one, &neg_snan, true),
        (&pos_snan, &one, false),
        (&pos_inf, &neg_snan, true),
        (&neg_snan, &pos_inf, true),
        (&neg_inf, &pos_snan, false),
        (&neg_qnan, &neg_snan, true),
        (&pos_qnan, &neg_snan, true),
        (&neg_snan, &pos_qnan, true),
        (&pos_qnan, &pos_snan, false),
        (&neg_snan, &pos_snan, true),
        (&pos_snan, &neg_snan, false),
    ] {
        let z = c.hypot(x, y);
        assert!(z.is_nan() && !z.is_signaling(), "hypot({x}, {y}) = {z}");
        assert_eq!(z.is_sign_negative(), expected_neg, "hypot({x}, {y}) = {z}");
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }

    for (x, y, z, expected_neg) in [
        (&pos_qnan, &neg_inf, &neg_snan, true),
        (&neg_snan, &pos_inf, &pos_qnan, true),
        (&pos_qnan, &neg_inf, &pos_snan, false),
        (&pos_snan, &neg_inf, &neg_snan, false),
        (&neg_snan, &neg_inf, &pos_snan, true),
        (&pos_qnan, &neg_qnan, &neg_snan, true),
    ] {
        let r = c.hypot3(x, y, z);
        assert!(
            r.is_nan() && !r.is_signaling(),
            "hypot3({x}, {y}, {z}) = {r}"
        );
        assert_eq!(
            r.is_sign_negative(),
            expected_neg,
            "hypot3({x}, {y}, {z}) = {r}"
        );
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }

    // Quiet NaN with infinity returns +Inf without raising invalid operation.
    for (x, y) in [
        (&pos_qnan, &pos_inf),
        (&neg_qnan, &neg_inf),
        (&pos_inf, &neg_qnan),
    ] {
        assert_eq!(c.hypot(x, y), pos_inf);
        assert_eq!(c.clear_status(), Status::EMPTY);
    }
    assert_eq!(c.hypot3(&pos_qnan, &neg_qnan, &neg_inf), pos_inf);
    assert_eq!(c.clear_status(), Status::EMPTY);

    // Without infinity or signaling NaN, preserve the first quiet NaN's sign.
    let q = c.hypot(&neg_qnan, &one);
    assert!(q.is_nan() && !q.is_signaling() && q.is_sign_negative());
    assert_eq!(c.clear_status(), Status::EMPTY);
    let q = c.hypot(&pos_qnan, &neg_qnan);
    assert!(q.is_nan() && !q.is_signaling() && !q.is_sign_negative());
    assert_eq!(c.clear_status(), Status::EMPTY);
    let q = c.hypot3(&one, &neg_qnan, &pos_qnan);
    assert!(q.is_nan() && !q.is_signaling() && q.is_sign_negative());
    assert_eq!(c.clear_status(), Status::EMPTY);
}

//! A final link must succeed with neither a global allocator nor std.
//! The standalone workspace prevents feature unification with comparison.
#![cfg_attr(not(feature = "count"), no_std, no_main)]

#[cfg(feature = "count")]
mod counter;
#[cfg(feature = "count")]
mod resumption;

use core::{
    fmt::{self, Display, Write},
    hint::black_box,
    str::FromStr,
};

#[cfg(feature = "count")]
use numkit::Arithmetic;
use numkit::{
    Compact64, Convert, DotNetDecimal, Dpd, Dpd32, Dpd64, Dpd96, Dpd128, Fixed32, Fixed64, Fixed96,
    Fixed128, Fixed256, Math, Numeric, Scaled96, Scaled128, Scaled256, d32, d64, d96, d128,
};

#[cfg(not(feature = "count"))]
#[panic_handler]
fn panic(_: &core::panic::PanicInfo<'_>) -> ! {
    loop {
        core::hint::spin_loop();
    }
}

/// Write each fragment without collecting a string.
#[derive(Debug)]
struct Sink;

impl Write for Sink {
    fn write_str(&mut self, text: &str) -> fmt::Result {
        black_box(text);
        Ok(())
    }
}

/// Measure occupied storage, including a rounded finish, independently
/// of the exponent gap and the number of repeated terms.
#[cfg(feature = "count")]
fn decimal_stream_peak(positions: usize, repeats: usize) -> usize {
    use core::sync::atomic::Ordering::Relaxed;

    use numkit::{Context, Decimal, DecimalDot};

    let base = counter::LIVE.load(Relaxed);
    counter::PEAK.store(base, Relaxed);
    let mut dot = DecimalDot::new();
    for _ in 0..repeats {
        for i in 0..positions {
            let x = Decimal::new(1, i as i32 * 100_000);
            dot.add_product(black_box(&x), &Decimal::ONE).unwrap();
        }
    }
    assert_eq!(dot.occupied_bins(), positions);
    let mut cx = Context::DEFAULT;
    let _ = black_box(dot.finish_round(&mut cx));
    counter::PEAK.load(Relaxed) - base
}

/// Check the allocation cost of a short Real arithmetic pass.
#[cfg(feature = "count")]
fn check_real_arithmetic<T: numkit::real::RealEndpoint>(endpoint_scratch: usize) {
    use core::sync::atomic::Ordering::Relaxed;

    use numkit::real::Real;

    let expr = Real::<T>::from(2).sqrt() - Real::from(1);
    let expression_bytes = counter::LIVE.load(Relaxed);
    let before = counter::calls();
    let mut reference = black_box(&expr).evaluator();
    reference.step().unwrap();
    let unrestricted_allocations = counter::calls() - before;
    let work = resumption::charged(reference.progress());
    assert!(work <= 4);
    // Basic directed arithmetic needs storage for the cache, traversal
    // and proofs, plus at most one endpoint arithmetic allocation.
    assert!(unrestricted_allocations <= work + 3 + endpoint_scratch);

    let initial = counter::LIVE.load(Relaxed);
    let before = counter::calls();
    let mut sliced = black_box(&expr).evaluator();
    let paused = resumption::one_unit("sqrt(2) - 1", &reference, &mut sliced, initial).unwrap();
    let sliced_allocations = counter::calls() - before;
    let completed = counter::LIVE.load(Relaxed) - initial;
    assert_eq!(completed, initial - expression_bytes);
    assert!(sliced_allocations <= unrestricted_allocations + 4);
    assert!(paused <= 2 * completed);
    drop(sliced);
    drop(reference);
    assert_eq!(counter::LIVE.load(Relaxed), expression_bytes);
}

/// Instantiate every generic operation for one numeric type.
fn exercise<T: Math + Display + FromStr + fmt::LowerExp + fmt::UpperExp>() {
    let (Ok(a), Ok(b)) = (
        black_box("0.5").parse::<T>(),
        black_box("1.25").parse::<T>(),
    ) else {
        panic!("unexpected literal rejection");
    };
    let mut cx = numkit::InterchangeContext::default();
    let _ = black_box(cx.scope(|child| child.div(black_box(d64::ONE), black_box(d64::ZERO))));
    let _ = black_box(cx.check());
    let _ = write!(Sink, "{a} {b:.3} {a:e} {b:.4E}");
    let _ = black_box(a.try_sin_cos());
    let _ = black_box(a.try_hypot3(&b, &a));
    let _ = black_box(a.try_powi(-3));
    let _ = black_box(a.try_copy_sign(&b));
    let _ = black_box(a.try_scaleb(-2, numkit::Rounding::Down));
    let _ = black_box(a.try_quantize(1, numkit::Rounding::Floor));
    let _ = black_box(a.try_round_to_int(numkit::Rounding::HalfEven));
    let _ = black_box(a.total_cmp_abs(&b));
    let _ = black_box(a.same_quantum(&b));
    let _ = black_box(a.is_integer());
    let sample = [a, b];
    let _ = black_box(sample.first().map(|x| x.try_polyval(&sample)));
    let _ = black_box(
        sample
            .first()
            .map(|x| x.try_polyval_with_derivative(&sample)),
    );
    let [ref lo, ref hi] = sample;
    let _ = black_box(T::try_polyroot(
        &[lo.clone(), lo.try_neg().unwrap_or_else(|_| lo.clone())],
        lo.clone(),
        hi.clone(),
        2,
    ));
    let _ = black_box(T::try_integrate(
        &sample,
        lo.clone(),
        numkit::Quadrature::Trapezoid,
    ));
    let _ = black_box(lo.try_interpolate(&(lo.clone(), hi.clone()), &(hi.clone(), lo.clone())));
    let _ = black_box(lo.try_erf());
    let _ = black_box(lo.try_gamma());
    let _ = black_box(hi.try_erfc());
    let _ = black_box(T::try_mean(&sample));
    let _ = black_box(T::try_median(&mut sample.clone()));
    let _ = black_box(T::try_quantile(&mut sample.clone(), 1, 3));
    let _ = black_box(T::try_weighted_mean(&sample, &sample));
    let _ = black_box(T::try_norm_l1(&sample));
    let _ = black_box(T::try_norm_l2(&sample));
    let _ = black_box(T::try_norm_inf(&sample));
    let _ = black_box(T::try_rms(&sample));
    let _ = black_box(T::try_sum_squares(&sample));
    let _ = black_box(T::try_mean_square(&sample));
    let [a, b] = sample;
    let _ = black_box(a.try_quantum());
    let _ = black_box(a.try_ulp());
    let _ = black_box(a.try_spacing_up());
    let _ = black_box(a.try_spacing_down());
    let _ = black_box(a.try_ulp_distance(&b));
    let _ = black_box(a.try_next_up_by(17));
    let _ = black_box(a.try_next_down_by(23));
    let _ = black_box(a.try_split());
    let _ = black_box(a.try_fract());
    let _ = black_box(a.try_reduce());
    let _ = black_box(a.try_significand());
    let _ = black_box(a.try_to_ratio());
    let _ = black_box(a.try_continued_fraction().map(|mut terms| terms.next()));
    let _ = black_box(a.try_convergents().map(|mut pairs| pairs.next()));
    let _ = black_box(a.try_limit_denominator(100));
    let _ = black_box(a.digits().next_back());
    let _ = black_box(a.digit_at(-1));
    let _ = black_box(a.fits_precision_scale(4, 2));
    let _ = black_box((
        a.integer_digits(),
        a.significant_digits(),
        a.fractional_digits(),
    ));
    let _ = black_box((a.is_power_of_ten(), a.is_odd(), a.is_even()));
    let _ = black_box(a.partial_cmp(&b));
    let _ = black_box(T::try_from_exact(&a));
    let _ = black_box(T::try_from_rounded(
        &black_box(Fixed256::<70>::MAX),
        numkit::Rounding::Floor,
    ));
    let _ = black_box(T::try_pi());
    let _ = black_box(T::try_e());
    let _ = black_box(a.try_div_rem(&b));
    let _ = black_box(a.try_div_rem_euclid(&b));
    let _ = black_box(a.try_rem_near(&b));
    let _ = black_box(a.try_mul_add_mul(&b, &a, &b));
    let _ = black_box(a.try_mul_sub_mul(&b, &a, &b));
    let _ = black_box(a.cmp_products(&b, &a, &b));
    let _ = black_box(a.try_mul_add(&b, &a));
    for op in [
        T::try_add,
        T::try_sub,
        T::try_mul,
        T::try_div,
        T::try_rem,
        T::try_pow,
        T::try_log,
        T::try_atan2,
        T::try_hypot,
    ] {
        let _ = black_box(op(&a, &b));
    }
    for op in [
        T::try_abs,
        T::try_neg,
        T::try_floor,
        T::try_ceil,
        T::try_trunc,
        T::try_cbrt,
        T::try_exp2,
        T::try_exp_m1,
        T::try_ln_1p,
        T::try_log2,
        T::try_sinh,
        T::try_cosh,
        T::try_tanh,
        T::try_asinh,
        T::try_acosh,
        T::try_atanh,
        T::try_sqrt,
        T::try_exp,
        T::try_ln,
        T::try_log10,
        T::try_sin,
        T::try_sin_pi,
        T::try_cos_pi,
        T::try_cos,
        T::try_tan,
        T::try_asin,
        T::try_acos,
        T::try_atan,
    ] {
        let _ = black_box(op(&a));
    }
}

/// Select the destination without importing a carrier or enabling alloc.
fn finish_accumulators<D: numkit::DecimalInterchange>(
    sum: &numkit::ExactSum<d64>,
    dot: &numkit::ExactDot<Dpd128>,
) {
    let _ = black_box(sum.finish_to::<D>(numkit::Rounding::HalfEven));
    let _ = black_box(dot.finish_to::<D>(numkit::Rounding::Floor));
}

fn finish_fixed<D: numkit::Accumulate + numkit::DecimalFixed>(
    sum: &numkit::ExactSum<d64>,
    dot: &numkit::ExactDot<Dpd128>,
) {
    let _ = black_box(sum.try_finish_fixed::<D>(numkit::Rounding::HalfEven));
    let _ = black_box(dot.try_finish_fixed::<D>(numkit::Rounding::Floor));
}

/// Exercise all fixed-width representations without heap storage.
// SAFETY: This standalone wasm executable defines its only entry point here.
#[cfg_attr(not(feature = "count"), unsafe(no_mangle))]
pub extern "C" fn exercise_decimals() {
    let mut bytes = [0; 32];
    let mut offsets = [0; 4];
    let _ = black_box(d64::const_mul_add_from(
        black_box(d128::MAX).const_operand(),
        black_box(Dpd128::MIN_POSITIVE_SUBNORMAL).const_operand(),
        black_box(Fixed256::<70>::MIN).const_operand(),
        numkit::Rounding::HalfEven,
    ));
    let lanes = black_box([Fixed64::<3>::from_raw(1255); 3]);
    let _ = black_box(Fixed64::std_dev(&lanes, numkit::Population::Sample));
    let _ = black_box(Fixed64::variance(&lanes, numkit::Population::Sample));
    let _ = black_box(Fixed64::covariance(
        &lanes,
        &lanes,
        numkit::Population::Entire,
    ));
    let _ = black_box(numkit::batch::format(&lanes, &mut bytes, &mut offsets));
    let _ = black_box(Dpd64::const_div_from(
        black_box(d128::MAX).const_operand(),
        black_box(Fixed256::<70>::MIN).const_operand(),
        numkit::Rounding::HalfEven,
    ));
    black_box((bytes, offsets));
    let bill = black_box(numkit_finance::money::Money::<_, 2>::from_minor(
        *b"USD", 1000,
    ));
    let mut shares = [bill; 3];
    let _ = black_box(bill.allocate_into(&[1_u32, 3, 2], &mut shares));
    let _ = black_box(bill.checked_add(black_box(shares)[0]));
    let _ = black_box(bill.checked_mul(Fixed128::<3>::from_raw(125), numkit::Rounding::HalfEven));
    let mut state = numkit::ExactVariance::<Fixed64<3>>::new();
    let mut higher = numkit::ExactHigherMoments::<Fixed64<3>>::new();
    let mut pairs = numkit::ExactCovariance::<Fixed64<3>>::new();
    for x in lanes {
        let _ = black_box(state.push(x));
        let _ = black_box(higher.push(x));
        let _ = black_box(pairs.push(x, x));
    }
    let _ = black_box(state.merge(&state.clone()));
    let _ = black_box(state.std_dev(numkit::Population::Entire));
    let _ = black_box(higher.push(Fixed64::ZERO));
    let _ = black_box(higher.third());
    let _ = black_box(higher.fourth());
    let _ = black_box(higher.skewness(numkit::Population::Sample));
    let _ = black_box(higher.excess_kurtosis(numkit::Population::Entire));
    let _ = black_box(pairs.covariance(numkit::Population::Sample));
    let mut fit = numkit::ExactRegression::<Fixed64<3>>::new();
    let _ = black_box(fit.push(Fixed64::ZERO, Fixed64::ZERO));
    for x in lanes {
        let _ = black_box(fit.push(x, x));
    }
    let _ = black_box(fit.merge(&fit.clone()));
    let _ = black_box(fit.slope());
    let _ = black_box(fit.intercept());
    let _ = black_box(fit.correlation());
    let mut cents = [Fixed64::<2>::ZERO; 3];
    let _ = black_box(Fixed64::batch_mul_to(
        &lanes,
        &lanes,
        &mut cents,
        numkit::Rounding::HalfEven,
    ));
    black_box(cents);
    let _ = black_box(Fixed64::batch_parse_exact(
        black_box(&["1.20", "2", "-0.01"]),
        &mut cents,
    ));
    black_box(cents);
    let mut small = [Fixed32::<2>::ZERO; 9];
    let mut large = [Fixed64::<2>::ZERO; 9];
    let _ = black_box(d32::batch_to_fixed_exact(
        black_box(&[d32::ONE; 9]),
        &mut small,
    ));
    let _ = black_box(d64::batch_to_fixed_exact(
        black_box(&[d64::ONE; 9]),
        &mut large,
    ));
    black_box((small, large));
    #[cfg(feature = "serde")]
    {
        use serde::{
            Deserialize,
            de::value::{Error, StrDeserializer},
        };

        let s = StrDeserializer::<Error>::new(black_box("-123.4500"));
        let _ = black_box(numkit::deserialize_exact::<_, d64>(s));
        let _ = black_box(d64::deserialize(s));
        let _ = black_box(Dpd64::deserialize(s));
        let _ = black_box(Fixed96::<4>::deserialize(s));
        let _ = black_box(DotNetDecimal::deserialize(s));
    }
    let _ = black_box(d64::parse_exact(black_box("123.4500")));
    let _ = black_box(Dpd128::parse_quantum(black_box("0e-9000")));
    let _ = black_box(Dpd32::parse_round(
        black_box("-1.23456789"),
        numkit::Rounding::Floor,
    ));
    let x = black_box(d64::ONE);
    let y = black_box(Dpd64::ONE);
    let mut cx = numkit::InterchangeContext::new(numkit::Rounding::Floor);
    let _ = black_box(cx.checked(|c| {
        let _ = c.record(x.atan2_round(y, c.rounding));
        let _ = c.record(x.atan2_pi_round(y, c.rounding));
        let _ = c.record(y.tan_pi_round(c.rounding));
        let _ = c.record(x.acos_pi_round(c.rounding));
        let _ = black_box(c.log_base(x.next_down(), y.next_up()));
        let _ = c.record(y.ln_1p_round(c.rounding));
        let _ = c.record(x.exp_round(c.rounding));
        let _ = c.record(x.exp10m1_round(c.rounding));
        let _ = c.record(y.log2p1_round(c.rounding));
        let _ = c.record(x.asinh_round(c.rounding));
        let (s, t) = y.sin_cos_round(c.rounding);
        (c.record(s), c.record(t))
    }));
    let _ = black_box((x + y, y - x, x * y, y / x, x % y));
    let _ = black_box(y.mul_add_round(x, y, numkit::Rounding::HalfEven));
    let _ = black_box(x.next_up().next_down().next_toward(d64::ZERO));
    let _ = black_box(cx.pow(x, y));
    let _ = black_box(cx.nth_root(x, black_box(3)));
    let _ = black_box(cx.recip_nth_root(y, black_box(3)));
    let _ = black_box(cx.compound(x, black_box(-7)));
    let _ = black_box(x.sqrt_round(numkit::Rounding::Down));
    let _ = black_box(Dpd64::const_sqrt_from(
        black_box(Fixed256::<70>::MAX).const_operand(),
        numkit::Rounding::HalfEven,
    ));
    let _ = black_box(x.rem_round(x, numkit::Rounding::Ceiling));
    let _ = black_box(u128::try_from(x));
    let _ = black_box(Dpd128::try_from(black_box(i128::MIN)));
    let _ = black_box(numkit::rat!(-2 / 3 as numkit::Rational64));
    macro_rules! rational {
        ($t:ty) => {{
            if let Ok(x) = <$t>::parse_decimal(black_box("-0.1(6)")) {
                let _ = black_box(x.decimal_digits().take(12).sum::<u8>());
                let _ = black_box(x.write_repeating_decimal(&mut [0; 16]));
                let mode = numkit::Rounding::HalfEven;
                if let (Ok(a), Ok(b), Ok(c)) =
                    (x.fixed(2, mode), x.scientific(2, mode), x.percent(2, mode))
                {
                    let _ = write!(Sink, "{a} {b} {c}");
                }
            }
            let _ = black_box(black_box("-006/012").parse::<$t>());
            let r = black_box(<$t>::ONE);
            let _ = black_box((
                r.checked_add(r),
                r.checked_sub(r),
                r.checked_mul(r),
                r.checked_div(r),
            ));
        }};
    }
    let _ = black_box(black_box(Fixed256::<62>::from_i128(125625)).to_rational());
    rational!(numkit::Rational32);
    rational!(numkit::Rational64);
    rational!(numkit::Rational128);
    rational!(numkit::Rational256);
    let mut sum = numkit::BoundedRationalSum::new();
    let min = black_box(numkit::Rational256::from_integer(Fixed256::MIN));
    let _ = black_box(sum.add_product(min, min));
    let _ = black_box(numkit::Bid128::from_rational_sum_round(
        &sum,
        numkit::Rounding::HalfEven,
    ));
    let q = black_box(numkit::Rational32::from_integer(i32::MIN));
    let r = black_box(q.widen());
    let wide = black_box(r.widen()).widen();
    let _ = black_box(numkit::Rational256::from(r));
    let _ = black_box(numkit::Rational128::try_from(black_box(wide)));
    let edge = black_box(numkit::Rational256::new(Fixed256::MIN, [u64::MAX; 4]).unwrap());
    let _ = black_box(edge.checked_mul_sub_mul(edge, edge, edge));
    let u = black_box(numkit::binary_fixed::UQ128::<128>::MAX);
    let _ = black_box(u.checked_mul(u, numkit::Rounding::HalfEven));
    let _ = black_box(u.checked_div(u, numkit::Rounding::Floor));
    let _ = black_box(numkit::Rational256::from(u));
    let _ = black_box(d128::from_uq128_round(u, numkit::Rounding::HalfEven));
    let _ = black_box(black_box(d64::ONE).to_q128_round::<96>(numkit::Rounding::Floor));
    let _ = black_box(numkit::binary_fixed::Q128::<128>::from_rational_round(
        edge,
        numkit::Rounding::HalfEven,
    ));
    if let Ok(cx) = numkit::RationalContext::new(256, 256, numkit::RationalRounding::Nearest) {
        let _ = black_box(edge.mul_add_mul_round(edge, edge, edge, cx));
    }
    let a = black_box(Fixed256::<70>::MAX).const_operand();
    let b = black_box(d128::MIN).const_operand();
    let c = black_box(Dpd128::MAX).const_operand();
    let d = black_box(d32::ONE).const_operand();
    let _ = black_box(d64::const_mul_add_mul_from(
        a,
        b,
        c,
        d,
        numkit::Rounding::Floor,
    ));
    let _ = black_box(Dpd64::const_mul_sub_mul_from(
        a,
        b,
        c,
        d,
        numkit::Rounding::Ceiling,
    ));
    exercise::<d32>();
    exercise::<d64>();
    exercise::<d96>();
    exercise::<d128>();
    exercise::<Dpd32>();
    exercise::<Dpd64>();
    exercise::<Dpd96>();
    exercise::<Dpd128>();
    exercise::<numkit::Bid256>();
    exercise::<numkit::Dpd256>();
    // Keep the nearby-base power series live in the allocator-free link.
    let x = numkit::Bid256::parse_exact(black_box(
        "3.00000000000000000000000000000000000000000000000000000000000000000005",
    ))
    .unwrap();
    let _ = black_box(x.try_powi_round(black_box(5), numkit::Rounding::HalfEven));
    // Also exercise rejection of a dense coefficient.
    let dense = numkit::Bid256::parse_exact(black_box(
        "3.141592653589793238462643383279502884197169399375105820974944592307816",
    ))
    .unwrap();
    let _ = black_box(dense.try_powi_round(black_box(5), numkit::Rounding::Ceiling));
    if let Ok(x) = numkit::Interval::new(black_box(d64::ONE), black_box(d64::MAX)) {
        let _ = black_box(x.try_div(x));
        let _ = black_box(x.try_mul_add(x, x));
        let _ = black_box(x.try_acosh());
        let _ = black_box(x.try_atan2(x));
    }
    if let Ok(x) = numkit::Ball::new(black_box(d64::ONE), black_box(d64::EPSILON)) {
        let _ = black_box(x.try_exp());
        let _ = black_box(x.try_ln());
    }
    if let Ok(x) = numkit::Interval::singleton(black_box(Fixed64::<2>::from_raw(123))) {
        let _ = black_box(x.try_square());
        let _ = black_box(x.try_sqrt());
    }
    // Exercise the very last narrow window with and without alloc.
    if let Ok(edge) = numkit::Bid256::parse_exact(black_box("1e32840")) {
        let _ = black_box(edge.sin_cos_round(numkit::Rounding::HalfEven));
        if let Ok(arc) = numkit::Interval::singleton(edge) {
            let _ = black_box((arc.try_sin(), arc.try_cos(), arc.try_tan()));
        }
    }
    let _ = black_box(numkit::Dpd256::MAX.cos_pi_round(numkit::Rounding::Floor));
    {
        use numkit::PostgresNumeric;
        let mut buf = [0; 48];
        if let Ok(bytes) = black_box(Fixed256::<2>::MAX).write_pg_numeric(&mut buf) {
            let _ = black_box(Fixed256::<2>::from_pg_numeric(black_box(bytes)));
        }
    }
    if let Ok(cents) = black_box("184467440737095516.15").parse::<numkit::UFixed64<2>>() {
        let _ = write!(Sink, "{cents}");
        let _ = black_box(numkit::UFixed128::<18>::try_from_exact(&cents));
        let _ = black_box(cents.checked_rescale::<0>(numkit::Rounding::HalfEven));
    }
    let quantity = numkit::UScaled128::new(black_box(u128::MAX), black_box(18));
    if let Ok(price) = numkit::UScaled128::parse_quantum(black_box("67.4292703919"))
        && let Ok(amount) = quantity.checked_mul_to(price, black_box(2), numkit::Rounding::HalfEven)
    {
        let _ = write!(Sink, "{amount}");
        let _ = black_box(numkit::UFixed128::<2>::try_from(amount));
    }
    let balance = black_box(numkit::UFixed128::<18>::MAX);
    let _ = black_box(balance.checked_mul_div_to::<18, 18, 18>(
        balance,
        balance,
        numkit::Rounding::HalfEven,
    ));
    let reserve = black_box(numkit::UFixed256::<64>::MAX);
    let supply = black_box(numkit::UFixed256::<60>::MAX);
    if let Ok(held) = supply.checked_sub(numkit::UFixed256::from_u128(1))
        && let Ok(payout) =
            reserve.checked_mul_div_to::<60, 60, 64>(held, supply, numkit::Rounding::Down)
    {
        let _ = write!(Sink, "{payout}");
    }
    exercise::<Fixed32<4>>();
    exercise::<Fixed64<2>>();
    exercise::<Fixed96<6>>();
    exercise::<Fixed256<60>>();
    exercise::<Numeric<19, 2>>();
    exercise::<Numeric<76, 60>>();
    {
        use numkit::Saturating;
        let balance = Saturating(black_box(Fixed64::<2>::MAX));
        let rate = Saturating(black_box(Fixed64::<2>::from_raw(200)));
        let _ = black_box(balance * rate - balance);
        let _ = black_box(balance.mul_add(rate, -balance, numkit::Rounding::HalfEven));
        let _ = black_box(balance.try_div(rate));
    }
    let a = black_box(Fixed256::<4>::from_i128(12300));
    let b = black_box(Fixed256::<3>::from_i128(1004));
    let _ = black_box(a.checked_mul_div_to::<3, 4, 2>(b, a, numkit::Rounding::HalfEven));
    let _ = black_box(a.checked_mul_to::<3, 2>(b, numkit::Rounding::HalfEven));
    let _ = black_box(a.rescale_exact::<2>());
    exercise::<Fixed128<18>>();
    let low = black_box(Fixed128::<18>::MIN);
    let high = black_box(Fixed128::<18>::MAX);
    let _ = black_box(low.widening_sub(high));
    let _ = black_box(high.widening_add(high));
    let _ = black_box(low.widening_mul(black_box(Fixed128::<-4>::MIN)));
    {
        let mut buf = [0u8; 32];
        let x = Numeric::<76, 2>::MIN;
        if let Ok(codec) = numkit::ArrowDecimal::new(32, 76, 2, numkit::ByteOrder::Little)
            && codec.write(black_box(&x), &mut buf).is_ok()
        {
            let original = buf;
            let _ = black_box(codec.read(black_box(&original)));
        }
    }
    {
        let mut buf = [0; 32];
        if let Ok(codec) = numkit::ParquetDecimal::new(numkit::ParquetStorage::Bytes, 76, 2)
            && let Ok(bytes) = codec.write(black_box(&Numeric::<76, 2>::MIN), &mut buf)
        {
            let _ = black_box(codec.read(black_box(bytes)));
        }
    }
    {
        let mut buf = [0; 42];
        if let Ok(bytes) = numkit::write_cbor_decimal(black_box(&Scaled256::MIN), &mut buf) {
            let _ = black_box(numkit::read_cbor_decimal(black_box(bytes)));
        }
    }
    exercise::<Scaled96>();
    exercise::<Scaled128>();
    exercise::<Compact64>();
    exercise::<Scaled256>();
    let step = black_box(Scaled256::new([3, 0, 0, 0], i32::MAX));
    let _ = black_box(
        black_box(Scaled256::MAX).checked_round_to_increment(step, numkit::Rounding::HalfEven),
    );
    if let (Ok(x), Ok(step)) = (
        DotNetDecimal::new(false, 1025, 3),
        DotNetDecimal::new(false, 5, 2),
    ) {
        let _ = black_box(
            black_box(x).checked_round_to_increment(black_box(step), numkit::Rounding::HalfEven),
        );
    }
    let _ = black_box(black_box(numkit::Bid256::MAX).round_to_increment_round(
        black_box(numkit::Dpd256::MIN_POSITIVE_SUBNORMAL),
        numkit::Rounding::HalfFloor,
    ));
    let _ = black_box(black_box(numkit::Bid256::MAX).mul_div_round(
        black_box(numkit::Dpd256::MAX),
        black_box(numkit::Bid256::MAX),
        numkit::Rounding::HalfEven,
    ));
    let _ = black_box(black_box(Scaled256::MAX).checked_mul_div_to(
        black_box(Scaled256::MAX),
        black_box(Scaled256::MAX),
        i32::MIN,
        numkit::Rounding::HalfEven,
    ));
    let mut runtime = numkit::SparseDot::<Scaled256, 24>::new();
    let _ = black_box(runtime.add_product(black_box(Scaled256::MAX), black_box(Scaled256::MAX)));
    let _ = black_box(runtime.add_product(
        black_box(Scaled256::from_i128(1, i32::MAX)),
        black_box(Scaled256::from_i128(1, i32::MAX)),
    ));
    let _ = black_box(runtime.merge(&runtime.clone()));
    let _ = black_box(runtime.finish_to(2, numkit::Rounding::HalfEven));
    let mut sum = numkit::ExactSum::<d64>::new();
    let _ = black_box(sum.push(black_box(d64::ONE)));
    let _ = black_box(sum.finish_round(numkit::Rounding::HalfEven));
    let mut dot = numkit::ExactDot::<Dpd128>::new();
    let _ = black_box(dot.add_product(black_box(Dpd128::ONE), black_box(Dpd128::ONE)));
    let _ = black_box(dot.finish_round(numkit::Rounding::HalfEven));
    finish_accumulators::<Dpd32>(&sum, &dot);
    finish_accumulators::<numkit::Bid256>(&sum, &dot);
    finish_fixed::<Fixed256<2>>(&sum, &dot);
    finish_fixed::<Numeric<12, -3>>(&sum, &dot);
    let mut fixed = numkit::ExactDot::<Fixed256<2>>::new();
    let _ = black_box(fixed.add_product(black_box(Fixed256::MIN), black_box(Fixed256::MAX)));
    let _ = black_box(fixed.finish_round::<2>(numkit::Rounding::HalfEven));
    let sample = numkit::Complex::new(d64::ONE, d64::ZERO);
    let mut signal = black_box([sample; 3]);
    let mut scratch = [sample; 16];
    let _ = black_box(numkit::Complex::try_fft_with_scratch(
        &mut signal,
        numkit::FftDirection::Forward,
        &mut scratch,
    ));
    black_box(signal);
    let mut real = black_box([d64::ONE; 3]);
    let mut bins = [sample; 2];
    let mut work = [sample; 19];
    let _ = black_box(numkit::Complex::try_rfft_with_scratch(
        &real, &mut bins, &mut work,
    ));
    let _ = black_box(numkit::Complex::try_irfft_with_scratch(
        &bins, &mut real, &mut work,
    ));
    let _ = black_box(real);
    exercise::<DotNetDecimal>();
    let _ = black_box(d64::try_from_exact(&Dpd(black_box(1u32))));
    let _ = black_box(d128::try_from_exact(&Dpd(black_box(1u64))));
    let _ = black_box(Fixed128::<8>::try_from_exact(&Dpd(black_box(1u128))));
}

#[cfg(feature = "count")]
fn main() {
    let before = counter::calls();
    // The packed reducer handles both decimal256 encodings in fixed space.
    let _ = black_box(black_box(numkit::Dpd256::MAX).sin_cos_round(numkit::Rounding::Floor));
    let _ = black_box(black_box(numkit::Bid256::MAX).tan_round(numkit::Rounding::HalfEven));
    // Large individual exponents alone never require a heap buffer.
    let mut sum = numkit::ExactSum::<numkit::Bid256>::new();
    let mut dot = numkit::ExactDot::<numkit::Dpd256>::new();
    for _ in 0..8 {
        sum.push(black_box(numkit::Bid256::MAX)).unwrap();
        dot.add_product(
            black_box(numkit::Dpd256::ONE),
            black_box(numkit::Dpd256::ONE),
        )
        .unwrap();
    }
    sum.merge(&sum.clone()).unwrap();
    let mut nearby = numkit::ExactDot::<numkit::Dpd256>::new();
    let shifted = numkit::Dpd256::ONE
        .scaleb_round(18, numkit::Rounding::HalfEven)
        .0;
    nearby
        .add_product(black_box(shifted), numkit::Dpd256::ONE)
        .unwrap();
    dot.merge(&nearby).unwrap();
    let _ = black_box(sum.finish_round(numkit::Rounding::HalfEven));
    let _ = black_box(dot.finish_round(numkit::Rounding::HalfEven));
    exercise_decimals();
    let a = black_box("9.999999999999999e384".parse::<d64>().unwrap());
    let _ = black_box(a.add_round(a, numkit::Rounding::Down));
    let a = black_box(
        "1.234567890123456789012345678901234"
            .parse::<d128>()
            .unwrap(),
    );
    let b = black_box(
        "1.234567890123456789012345678901234e-10"
            .parse::<d128>()
            .unwrap(),
    );
    let _ = black_box(a + b);
    let _ = black_box(a.try_add(&b));
    let _ = black_box(a.sqrt());
    let p = black_box(Dpd128::from(a));
    let q = black_box(Dpd128::from(b));
    let _ = black_box(p + q);
    let _ = black_box(p.try_add(&q));
    let _ = black_box(p.sqrt());
    let _ = black_box(p.mul_add(q, p));
    let x = black_box(Fixed128::<38>::from_raw(10i128.pow(38)));
    let _ = black_box(x.try_mul(&x));
    let _ = black_box(x.try_sqrt());
    let _ = black_box(x.try_sin_cos_round(numkit::Rounding::Floor));
    let _ = black_box(x.try_exp_round(numkit::Rounding::Ceiling));
    let _ = black_box(x.try_hypot3(&x, &x));
    let _ = black_box(x.try_cbrt());
    let max = DotNetDecimal::new(false, DotNetDecimal::MAX_COEFFICIENT, 0).unwrap();
    let min = DotNetDecimal::new(false, 1, 28).unwrap();
    let _ = black_box(black_box(max).checked_add(black_box(min)));
    assert_eq!(
        counter::calls() - before,
        0,
        "fixed-width operations allocated"
    );

    check_real_arithmetic::<numkit::Decimal>(0);
    // The shifted radicand and its truncated root squared each need
    // two 32-bit limbs, in both directed binary square roots.
    let binary_scratch = if usize::BITS == 32 { 4 } else { 0 };
    check_real_arithmetic::<numkit::binary::Float>(binary_scratch);
    resumption::verify_shared_cache::<numkit::Decimal>().unwrap();
    resumption::verify_shared_cache::<numkit::binary::Float>().unwrap();

    let long = format!("1.{}5", "0".repeat(1000))
        .parse::<numkit::Decimal>()
        .unwrap();
    let mut text = [0; 1003];
    let before = counter::calls();
    assert_eq!(black_box(&long).plain_len(), Ok(text.len()));
    let _ = black_box(black_box(&long).write_plain(&mut text).unwrap());
    assert!(black_box(&long).write_plain(&mut text[..32]).is_err());
    assert_eq!(counter::calls(), before, "plain decimal output allocated");

    let tenth = numkit::Decimal::from(black_box(0.1_f64));
    let before = counter::calls();
    assert_eq!(black_box(&long).to_f64(), numkit::Conversion::Inexact(1.0));
    assert_eq!(black_box(&long).to_f32(), numkit::Conversion::Inexact(1.0));
    assert_eq!(black_box(&tenth).to_f64(), numkit::Conversion::Exact(0.1));
    assert_eq!(black_box(&tenth).to_f32(), numkit::Conversion::Inexact(0.1));
    let _ = black_box(numkit::Decimal::from(black_box(0.1_f32)));
    let _ = black_box(numkit::Decimal::from(black_box(2.0_f64.powi(-55))));
    let _ = black_box(numkit::DecimalUint::from_f64(black_box(2.0_f64.powi(127))).unwrap());
    let _ = black_box(numkit::Rational::from_f64(black_box(2.0_f64.powi(-255))).unwrap());
    let _ = black_box(numkit::Rational::from_f64(black_box(2.0_f64.powi(255))).unwrap());
    assert_eq!(
        counter::calls(),
        before,
        "inline float conversion allocated"
    );

    let before = counter::calls();
    let price = numkit::Decimal::new(-125625, 4);
    let _ = black_box(black_box(&price).to_rational().unwrap());
    assert_eq!(
        counter::calls(),
        before,
        "compact decimal conversion allocated"
    );

    let before = counter::calls();
    let _ = black_box(black_box("-1.2300e+4").parse::<numkit::Decimal>().unwrap());
    assert_eq!(counter::calls(), before, "short decimal input allocated");

    // Include a promoted input with a long fractional tail. The
    // destinations all fit in their own storage.
    let padded = format!("{}.{}", u128::MAX, "0".repeat(100))
        .parse::<numkit::Decimal>()
        .unwrap();
    let before = counter::calls();
    let _ = black_box(u128::try_from(black_box(&padded)).unwrap());
    let _ = black_box(Fixed256::<0>::try_from(black_box(&padded)).unwrap());
    let fixed = Fixed256::<4>::try_from(black_box(&price)).unwrap();
    let _ = black_box(numkit::Decimal::from(black_box(fixed)));
    let _ = black_box(Numeric::<15, 4>::try_from(black_box(&price)).unwrap());
    let _ = black_box(Scaled256::try_from(black_box(&price)).unwrap());
    assert_eq!(counter::calls(), before, "decimal conversion allocated");

    // Construct the inputs before measuring. Reusing a four-word pair
    // must not allocate scratch buffers, even with a mixed-width operand.
    let x =
        numkit::Rational::from_ratio(numkit::BigInt::from(1u8) << 200usize, 3u8.into()).unwrap();
    let y =
        numkit::Rational::from_ratio(numkit::BigInt::from(1u8) << 199usize, 5u8.into()).unwrap();
    let z = numkit::Rational::new(-7, 13).unwrap();
    let before = counter::calls();
    let _ = black_box(black_box(&x) + black_box(&y));
    let _ = black_box(black_box(&x) - black_box(&z));
    let _ = black_box(black_box(&x) * black_box(&z));
    let _ = black_box(black_box(&x).checked_div(black_box(&y)).unwrap());
    let _ = black_box(black_box(&x).cmp(black_box(&y)));
    assert_eq!(
        counter::calls(),
        before,
        "inline rational arithmetic allocated"
    );

    // Compare extraction against cloning both components on each side of
    // a change in storage. Consecutive integers are already coprime.
    for bits in [
        128usize, 129, 256, 257, 960, 961, 1024, 1025, 1920, 1921, 2048, 2049,
    ] {
        let n = numkit::BigUint::from(1u8) << (bits - 1);
        let x = numkit::Rational::from_ratio(-numkit::BigInt::from(n.clone()), n + 1u8).unwrap();
        let before = counter::calls();
        let _ = black_box(black_box(&x).numerator_limbs().sum::<u64>());
        let _ = black_box(black_box(&x).denominator_limbs().sum::<u64>());
        assert_eq!(
            counter::calls(),
            before,
            "limb access allocated at {bits} bits"
        );

        let before = counter::calls();
        let cloned = black_box((x.numerator(), x.denominator()));
        let baseline = counter::calls() - before;
        let before = counter::calls();
        let owned = black_box(x.into_parts());
        let calls = counter::calls() - before;
        assert_eq!(owned, cloned);
        assert!(calls <= baseline, "extra component copies at {bits} bits");
        if matches!(bits, 257 | 960 | 1025 | 1920 | 2049) {
            assert_eq!(calls, 0, "owned buffers copied at {bits} bits");
        }
    }

    // A promoted integer already owns enough space for these updates.
    let mut acc =
        numkit::Rational::from_ratio(numkit::BigInt::from(1u8) << 1024usize, 1u8.into()).unwrap();
    let before = counter::calls();
    let wide = numkit::Rational256::try_from(black_box(&x)).unwrap();
    let _ = black_box(numkit::Rational::from(black_box(wide)));
    let _ = black_box(numkit::Rational256::try_from(black_box(&acc)));
    let _ = black_box(black_box(&acc).numerator_limbs().fold(0, |a, b| a | b));
    let _ = black_box(black_box(&acc).denominator_limbs().next());
    assert_eq!(counter::calls(), before, "rational conversion allocated");

    // Repeated first terms should use the destination retained by clear.
    for bits in [257usize, 1024, 2048, 4096] {
        let n = numkit::BigUint::from(1u8) << (bits - 1);
        let x = numkit::Rational::from_ratio(numkit::BigInt::from(n.clone()), n + 1u8).unwrap();
        let mut sum = numkit::RationalSum::default();
        let mut product = numkit::RationalProduct::default();
        sum.push(&x).unwrap();
        product.push(&x).unwrap();
        let before = counter::calls();
        sum.clear();
        product.clear();
        sum.push(black_box(&x)).unwrap();
        product.push(black_box(&x)).unwrap();
        black_box((sum.value(), product.value()));
        assert_eq!(
            counter::calls(),
            before,
            "destination copied at {bits} bits"
        );
    }

    let one = numkit::Rational::ONE;
    let before = counter::calls();
    acc += black_box(&one);
    acc -= black_box(&one);
    black_box(&acc);
    assert_eq!(counter::calls(), before, "integer accumulator reallocated");

    // Even a 3.1-million-place span should use only the occupied bins.
    // Repeating the stream must not retain a buffer per input.
    let sparse = decimal_stream_peak(32, 1);
    let repeated = decimal_stream_peak(32, 128);
    assert!(sparse < 64 * 1024 && repeated < 64 * 1024);
    assert!(repeated <= 2 * sparse);
    assert!(decimal_stream_peak(2, 128) < repeated);
}

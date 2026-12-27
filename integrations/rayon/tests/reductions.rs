//! Serial equivalence and failure order across chunk boundaries and thread pools.
use numkit::{
    Bid64, Context, ConversionError, Decimal, DecimalDot, DecimalSum, Dpd128, ExactCovariance,
    ExactDot, ExactHigherMoments, ExactRegression, ExactSum, ExactVariance, Fixed32, MAX_PRECISION,
    Population, Rational, Rational32, Rounding, Scaled128, Status,
};
use numkit_rayon::{Error, ParallelMoments, ParallelReduce};
use rayon::ThreadPoolBuilder;

type Test = Result<(), Box<dyn std::error::Error + Send + Sync>>;

fn partitioned(run: impl Fn(usize) -> Test + Sync) -> Test {
    for threads in [1, 2, 4] {
        let pool = ThreadPoolBuilder::new().num_threads(threads).build()?;
        for chunk in [1, 2, 3, 7, 16, 31, 32, 64, 129, usize::MAX] {
            pool.install(|| run(chunk))?;
        }
    }
    Ok(())
}

#[test]
fn bid_sum_and_dot_match_serial_bits_and_flags() -> Test {
    let a = [
        Bid64::MAX,
        "1.234567890123456".parse()?,
        -Bid64::MAX,
        "-0.00".parse()?,
    ];
    let b = [
        Bid64::MAX,
        "2.000000000000001".parse()?,
        Bid64::MAX,
        Bid64::ONE,
    ];
    let x = a.repeat(67);
    let y = b.repeat(67);
    let mut sum = ExactSum::<Bid64>::new();
    let mut dot = ExactDot::<Bid64>::new();
    for (&a, &b) in x.iter().zip(&y) {
        sum.push(a)?;
        dot.add_product(a, b)?;
    }
    partitioned(|chunk| {
        let s = x.par_exact_sum(chunk)?;
        let d = x.par_exact_dot(&y, chunk)?;
        assert_eq!(s.len(), x.len() as u64);
        assert_eq!(d.len(), s.len());
        for mode in [
            Rounding::HalfEven,
            Rounding::HalfUp,
            Rounding::HalfDown,
            Rounding::HalfFloor,
            Rounding::HalfCeiling,
            Rounding::Up,
            Rounding::Down,
            Rounding::Floor,
            Rounding::Ceiling,
            Rounding::ZeroFiveUp,
        ] {
            let bits = |(x, flags): (Bid64, Status)| (x.to_bits(), flags);
            assert_eq!(bits(s.finish_round(mode)), bits(sum.finish_round(mode)));
            assert_eq!(bits(d.finish_round(mode)), bits(dot.finish_round(mode)));
        }
        Ok(())
    })
}

#[test]
fn signed_zero_and_quantum_survive_partitioning() -> Test {
    let x = ["-0.000".parse::<Dpd128>()?, "-0.0".parse()?, -Dpd128::ZERO];
    let expected = "-0.000".parse::<Dpd128>()?.to_bits();
    partitioned(|chunk| {
        let sum = x.par_exact_sum(chunk)?;
        let dot = x.par_exact_dot(&[Dpd128::ONE; 3], chunk)?;
        assert_eq!(sum.finish_round(Rounding::HalfEven).0.to_bits(), expected);
        assert_eq!(dot.finish_round(Rounding::HalfEven).0.to_bits(), expected);
        Ok(())
    })
}

#[test]
fn fixed_partials_are_never_rounded_or_narrowed() -> Test {
    type T = Fixed32<1>;
    let half = T::from_raw(5);
    let tenth = T::from_raw(1);
    partitioned(|chunk| {
        // Two half-even ties would each round to zero on their own.
        let dot = [half; 2].par_exact_dot(&[tenth; 2], chunk)?;
        assert_eq!(dot.finish_round::<1>(Rounding::HalfEven)?, tenth);
        let mut sum = [T::MAX, T::MAX, -T::MAX].par_exact_sum(chunk)?;
        assert_eq!(sum.finish()?, T::MAX);
        sum.push(-T::MAX)?;
        assert_eq!(sum.finish()?, T::ZERO);
        Ok(())
    })
}

#[test]
fn decimal_cancellation_and_context_rounding() -> Test {
    let huge = Decimal::new(1, -5000);
    let x = [
        huge.clone(),
        Decimal::new(1245, 3),
        -huge,
        Decimal::new(1, 5000),
    ];
    let y = [Decimal::ONE, Decimal::new(7, 1), Decimal::ONE, Decimal::ONE];
    let mut sum = DecimalSum::new();
    let mut dot = DecimalDot::new();
    for (a, b) in x.iter().zip(&y) {
        sum.push(a)?;
        dot.add_product(a, b)?;
    }
    partitioned(|chunk| {
        let s = x.par_exact_sum(chunk)?;
        let d = x.par_exact_dot(&y, chunk)?;
        let mut got = Context::new(3)?;
        let mut reference = got;
        assert_eq!(s.finish_round(&mut got), sum.finish_round(&mut reference));
        assert_eq!(got.status(), reference.status());
        assert!(got.status().contains(Status::INEXACT));
        let mut got = Context::new(3)?;
        let mut reference = got;
        assert_eq!(d.finish_round(&mut got), dot.finish_round(&mut reference));
        assert_eq!(got.status(), reference.status());
        Ok(())
    })
}

#[test]
fn rational_inputs_remain_exact() -> Test {
    let huge = Rational::from_integer(2).checked_powi(400)?;
    let third = Rational::new(1, 3)?;
    let x = [huge.clone(), third.clone(), -&huge];
    let y = [huge.clone(), third.clone(), huge];
    let small = [Rational32::new(1, 3)?, Rational32::new(1, 7)?];
    partitioned(|chunk| {
        assert_eq!(x.par_exact_sum(chunk)?.into_inner(), third);
        assert_eq!(
            x.par_exact_dot(&y, chunk)?.into_inner(),
            Rational::new(1, 9)?
        );
        assert_eq!(
            small.par_exact_sum(chunk)?.into_inner(),
            Rational::new(10, 21)?
        );
        assert_eq!(
            small.par_exact_dot(&small, chunk)?.into_inner(),
            Rational::new(58, 441)?
        );
        Ok(())
    })
}

#[test]
fn failures_follow_logical_order_across_chunks() -> Test {
    let mut x = [Bid64::ONE; 137];
    x[73] = Bid64::INFINITY;
    x[74] = Bid64::NAN;
    let mut y = [Bid64::ONE; 137];
    y[54] = Bid64::NAN;
    let bad = |index| Error::Element {
        index,
        source: ConversionError::NonFinite,
    };
    // For chunk size two the second chunk sees a local NaN. Its first
    // element already exceeds the allowed span relative to the first chunk.
    let values = [
        Decimal::ONE,
        Decimal::ONE,
        Decimal::new(1, MAX_PRECISION as i32),
        Decimal::NAN,
    ];
    let ones = [const { Decimal::ONE }; 4];
    let span = Error::Element {
        index: 2,
        source: ConversionError::Range,
    };
    partitioned(|chunk| {
        assert_eq!(x.par_exact_sum(chunk).unwrap_err(), bad(73));
        assert_eq!(x.par_exact_dot(&y, chunk).unwrap_err(), bad(54));
        assert_eq!(values.par_exact_sum(chunk).unwrap_err(), span);
        assert_eq!(ones.par_exact_dot(&values, chunk).unwrap_err(), span);
        Ok(())
    })
}

#[test]
fn sparse_capacity_reports_the_first_unrepresentable_position() -> Test {
    let values = (0..35)
        .map(|i| Scaled128::new(1, 36 * i))
        .collect::<Vec<_>>();
    let ones = [Scaled128::new(1, 0); 35];
    let err = Error::Element {
        index: 32,
        source: ConversionError::Range,
    };
    partitioned(|chunk| {
        assert_eq!(values.par_exact_sum(chunk).unwrap_err(), err);
        assert_eq!(values.par_exact_dot(&ones, chunk).unwrap_err(), err);
        Ok(())
    })
}

#[test]
fn shape_and_empty_inputs() -> Test {
    let empty: [Bid64; 0] = [];
    let x = [Bid64::NAN];
    assert!(empty.par_exact_sum(1)?.is_empty());
    assert!(empty.par_exact_dot(&[], 2)?.is_empty());
    assert_eq!(empty.par_exact_sum(0).unwrap_err(), Error::ZeroChunkSize);
    assert_eq!(x.par_exact_dot(&x, 0).unwrap_err(), Error::ZeroChunkSize);
    for chunk in [0, 1, 2] {
        assert_eq!(
            x.par_exact_dot(&[], chunk).unwrap_err(),
            Error::Length { left: 1, right: 0 }
        );
        assert_eq!(
            empty.par_exact_dot(&x, chunk).unwrap_err(),
            Error::Length { left: 0, right: 1 }
        );
    }
    Ok(())
}

#[test]
fn parallel_statistics_preserve_bits_flags_and_quantum() -> Test {
    let x = [
        "10000000000000.1",
        "10000000000000.2",
        "9999999999999.98",
        "10000000000000.0",
    ]
    .map(|s| s.parse::<Bid64>().unwrap())
    .repeat(17);
    let y = ["-0.00", "2", "3.001", "4.50"]
        .map(|s| s.parse::<Bid64>().unwrap())
        .repeat(17);
    let mut v = ExactVariance::<Bid64>::new();
    let mut c = ExactCovariance::<Bid64>::new();
    let mut h = ExactHigherMoments::<Bid64>::new();
    let mut fit = ExactRegression::<Bid64>::new();
    for (&a, &b) in x.iter().zip(&y) {
        v.push(a)?;
        c.push(a, b)?;
        h.push(a)?;
        fit.push(a, b)?;
    }
    partitioned(|chunk| {
        let pv = x.par_exact_variance(chunk)?;
        let pc = x.par_exact_covariance(&y, chunk)?;
        let ph = x.par_exact_higher_moments(chunk)?;
        let pf = x.par_exact_regression(&y, chunk)?;
        for n in [pv.len(), pc.len(), ph.len(), pf.len()] {
            assert_eq!(n, x.len() as u64);
        }
        for mode in [Rounding::HalfEven, Rounding::Ceiling, Rounding::Floor] {
            let bits = |(value, flags): (Bid64, Status)| (value.to_bits(), flags);
            for pop in [Population::Entire, Population::Sample] {
                assert_eq!(
                    bits(pv.variance_round(pop, mode)?),
                    bits(v.variance_round(pop, mode)?)
                );
                assert_eq!(
                    bits(pc.covariance_round(pop, mode)?),
                    bits(c.covariance_round(pop, mode)?)
                );
            }
            assert_eq!(bits(ph.third_round(mode)?), bits(h.third_round(mode)?));
            assert_eq!(bits(ph.fourth_round(mode)?), bits(h.fourth_round(mode)?));
            assert_eq!(bits(pf.slope_round(mode)?), bits(fit.slope_round(mode)?));
            assert_eq!(
                bits(pf.intercept_round(mode)?),
                bits(fit.intercept_round(mode)?)
            );
        }
        Ok(())
    })
}

#[test]
fn moments_replay_capacity_and_nonfinite_failures_in_input_order() -> Test {
    let x = (0..66)
        .map(|i| Scaled128::new(1, 36 * i))
        .collect::<Vec<_>>();
    let y = [Scaled128::new(1, 0); 66];
    let mut wide = [Bid64::ONE; 18];
    for (i, z) in wide.iter_mut().take(17).enumerate() {
        *z = format!("1e{}", (i as i32 - 8) * 36).parse()?;
    }
    wide[17] = Bid64::NAN;
    let mut response = [Bid64::ONE; 18];
    response[11] = Bid64::NAN;
    let range = |index| Error::Element {
        index,
        source: ConversionError::Range,
    };
    let invalid = Error::Element {
        index: 11,
        source: ConversionError::NonFinite,
    };
    partitioned(|chunk| {
        assert_eq!(x.par_exact_variance(chunk).unwrap_err(), range(16));
        assert_eq!(x.par_exact_covariance(&y, chunk).unwrap_err(), range(16));
        assert_eq!(x.par_exact_regression(&y, chunk).unwrap_err(), range(16));
        assert_eq!(x.par_exact_higher_moments(chunk).unwrap_err(), range(64));
        assert_eq!(wide.par_exact_variance(chunk).unwrap_err(), range(16));
        assert_eq!(
            wide.par_exact_regression(&response, chunk).unwrap_err(),
            invalid
        );
        assert_eq!(
            wide.par_exact_covariance(&response, chunk).unwrap_err(),
            invalid
        );
        assert_eq!(
            response.par_exact_higher_moments(chunk).unwrap_err(),
            invalid
        );
        Ok(())
    })
}

#[test]
fn moment_shape_empty_and_continuation() -> Test {
    type T = Fixed32<0>;
    let empty: [T; 0] = [];
    let x = [T::from_raw(1), T::from_raw(1)];
    let mismatch = Error::Length { left: 2, right: 0 };
    assert_eq!(x.par_exact_regression(&empty, 0).unwrap_err(), mismatch);
    assert_eq!(x.par_exact_covariance(&empty, 0).unwrap_err(), mismatch);
    assert_eq!(x.par_exact_variance(0).unwrap_err(), Error::ZeroChunkSize);
    assert_eq!(
        x.par_exact_higher_moments(0).unwrap_err(),
        Error::ZeroChunkSize
    );
    assert!(empty.par_exact_regression(&empty, 1)?.is_empty());
    assert!(empty.par_exact_covariance(&empty, 1)?.is_empty());
    assert!(empty.par_exact_variance(1)?.is_empty());
    assert!(empty.par_exact_higher_moments(1)?.is_empty());
    let mut h = x.par_exact_higher_moments(1)?;
    h.push(T::from_raw(4))?;
    assert_eq!(h.fourth_exact()?.raw(), 6);
    let mut f = x.par_exact_regression(&x, 1)?;
    assert!(f.slope_exact().is_err());
    f.push(T::from_raw(4), T::from_raw(7))?;
    assert_eq!(f.slope_exact()?.raw(), 2);
    Ok(())
}

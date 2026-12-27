//! Standardization before rounding, population and sample corrections.
use numkit::{
    Bid32, Bid256, ConversionError, Dpd64, ExactHigherMoments, Fixed64, Fixed256,
    Population::{Entire, Sample},
    Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;
type F = Fixed64<6>;

#[test]
fn fractions_and_partitions() -> Test {
    for line in include_str!("standardized_moments.txt").lines() {
        let data = line
            .split_whitespace()
            .map(str::parse::<i64>)
            .collect::<Result<Vec<_>, _>>()?;
        let [sample, s, sf, sc, k, kf, kc, row @ ..] = data.as_slice() else {
            return Err("incomplete fixture".into());
        };
        let population = if *sample == 0 { Entire } else { Sample };
        for at in 0..=row.len() {
            let (a, b) = row.split_at(at);
            let mut first = ExactHigherMoments::<F>::new();
            let mut second = ExactHigherMoments::<F, 16>::new();
            for &x in a {
                first.push(F::from_raw(x))?;
            }
            for &x in b.iter().rev() {
                second.push(F::from_raw(x))?;
            }
            first.merge(&second)?;
            assert_eq!(first.skewness(population)?.raw(), *s, "{line}");
            assert_eq!(first.excess_kurtosis(population)?.raw(), *k, "{line}");
            for (mode, skewness, excess) in
                [(Rounding::Floor, *sf, *kf), (Rounding::Ceiling, *sc, *kc)]
            {
                let (x, flags) = first.skewness_round(population, mode)?;
                assert_eq!(x.raw(), skewness);
                assert_eq!(flags.contains(Status::INEXACT), sf != sc);
                let (y, flags) = first.excess_kurtosis_round(population, mode)?;
                assert_eq!(y.raw(), excess);
                assert_eq!(flags.contains(Status::INEXACT), kf != kc);
            }
        }
    }
    Ok(())
}

#[test]
fn small_and_constant_samples() -> Test {
    let mut state = ExactHigherMoments::<Dpd64>::new();
    assert_eq!(state.skewness(Entire), Err(ConversionError::Invalid));
    assert_eq!(state.excess_kurtosis(Entire), Err(ConversionError::Invalid));
    state.push(Dpd64::ZERO)?;
    assert_eq!(state.skewness(Entire), Err(ConversionError::DivisionByZero));
    state.push(Dpd64::ONE)?;
    assert_eq!(state.skewness(Sample), Err(ConversionError::Invalid));
    assert_eq!(state.skewness_exact(Entire)?, Dpd64::ZERO);
    assert_eq!(state.excess_kurtosis_exact(Entire)?, "-2".parse()?);
    state.push(Dpd64::ONE)?;
    assert_eq!(state.excess_kurtosis(Sample), Err(ConversionError::Invalid));
    assert_eq!(state.skewness_exact(Sample), Err(ConversionError::Inexact));
    assert_eq!(state.excess_kurtosis_exact(Entire)?, "-1.5".parse()?);
    state.push(Dpd64::ONE)?;
    assert_eq!(state.skewness_exact(Sample)?, "-2".parse()?);
    assert_eq!(state.excess_kurtosis_exact(Sample)?, "4".parse()?);
    let mut constant = ExactHigherMoments::<F>::new();
    for _ in 0..4 {
        constant.push(F::from_raw(-1))?;
    }
    assert_eq!(
        constant.skewness(Sample),
        Err(ConversionError::DivisionByZero)
    );
    assert_eq!(
        constant.excess_kurtosis(Sample),
        Err(ConversionError::DivisionByZero)
    );
    Ok(())
}

#[test]
fn ties_and_unrounded_variance() -> Test {
    type Z = Fixed64<0>;
    let mut data = ExactHigherMoments::<Z>::new();
    for x in [0, 0, 1] {
        data.push(Z::from_raw(x))?;
    }
    assert_eq!(data.fourth()?, Z::ZERO);
    assert_eq!(data.skewness(Entire)?.raw(), 1);
    assert_eq!(data.excess_kurtosis(Entire)?.raw(), -2);
    assert_eq!(
        data.excess_kurtosis_round(Entire, Rounding::HalfCeiling)?
            .0
            .raw(),
        -1
    );
    assert_eq!(
        data.excess_kurtosis_exact(Entire),
        Err(ConversionError::Inexact)
    );
    let mut big = ExactHigherMoments::<Bid32>::new();
    for x in [Bid32::MAX, Bid32::MAX, Bid32::MAX, -Bid32::MAX] {
        big.push(x)?;
    }
    assert!(big.fourth()?.is_infinite());
    assert_eq!(big.excess_kurtosis_exact(Sample)?, "4".parse()?);
    assert_eq!(big.skewness_exact(Sample)?, "-2".parse()?);
    Ok(())
}

#[test]
fn full_count_and_wide_cancellation() -> Test {
    type Z = Fixed256<76>;
    let hi = Z::MAX;
    let lo = hi.checked_add(Z::from_i128(-1))?;
    let mut state = ExactHigherMoments::<Z>::new();
    for x in [lo, lo, hi] {
        state.push(x)?;
    }
    let three = state.clone();
    for _ in 1..32 {
        state.merge(&state.clone())?;
        state.merge(&state.clone())?;
        state.merge(&three)?;
    }
    assert_eq!(state.len(), u64::MAX);
    assert_eq!(
        state.skewness(Entire)?,
        "0.7071067811865475244008443621048490392848359376884740365883398689953662392311".parse()?
    );
    assert_eq!(state.excess_kurtosis_exact(Entire)?, "-1.5".parse()?);
    assert!(state.skewness(Sample)? > state.skewness(Entire)?);
    assert!(state.excess_kurtosis(Sample)? < state.excess_kurtosis(Entire)?);
    Ok(())
}

#[test]
fn sparse_subnormal_and_exact_cancellation() -> Test {
    let h = "1e1000000".parse::<Bid256>()?;
    let t = "1e-1000000".parse::<Bid256>()?;
    let mut state = ExactHigherMoments::<Bid256>::new();
    for x in [-h, t, h] {
        state.push(x)?;
    }
    for population in [Entire, Sample] {
        let (x, status) = state.skewness_round(population, Rounding::Floor)?;
        assert_eq!(x, -Bid256::MIN_POSITIVE_SUBNORMAL);
        assert!(status.contains(Status::UNDERFLOW | Status::INEXACT));
        assert!(state.skewness(population)?.is_zero());
    }
    assert_eq!(state.excess_kurtosis_exact(Entire)?, "-1.5".parse()?);
    Ok(())
}

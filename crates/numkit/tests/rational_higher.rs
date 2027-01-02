//! Independent centered-power references and transactional merges.
#![cfg(all(feature = "apd", feature = "apr"))]

use numkit::{
    ConversionError::{self, DivisionByZero, Invalid, NonFinite, Range},
    Decimal,
    Population::{Entire, Sample},
    QuadraticSurd, Rational as Q, RationalHigherMoments as State,
};

type Test = Result<(), ConversionError>;

fn partial(xs: &[Q]) -> Result<State, ConversionError> {
    let mut s = State::new();
    for x in xs {
        s.push(x)?;
    }
    Ok(s)
}

#[test]
fn centered_powers_and_every_partition() -> Test {
    let r = Q::from_integer;
    for offset in [Q::ZERO, r(10).checked_powi(120)?] {
        for len in 4..=13 {
            let xs = (0..len)
                .map(|k| Ok(&offset + Q::new(17 - 4 * k * k, (k + 1) as u128)?))
                .collect::<Result<Vec<_>, ConversionError>>()?;
            let state = partial(&xs)?;
            let mean = xs.iter().sum::<Q>() / r(len);
            let centered = |order| -> Result<Q, ConversionError> {
                let mut sum = Q::ZERO;
                for x in &xs {
                    sum += (x - &mean).checked_powi(order)?;
                }
                Ok(sum / r(len))
            };
            let variance = centered(2)?;
            let m3 = centered(3)?;
            let m4 = centered(4)?;
            assert_eq!(state.lower().mean()?, mean);
            assert_eq!(state.lower().variance(Entire)?, variance);
            assert_eq!(state.third()?, m3);
            assert_eq!(state.fourth()?, m4);
            let g = m3.checked_powi(2)? / variance.checked_powi(3)?;
            let k = m4 / variance.checked_powi(2)?;
            for (population, skew_sq, excess) in [
                (Entire, g.clone(), &k - r(3)),
                (
                    Sample,
                    g * r(len * (len - 1)) / r((len - 2) * (len - 2)),
                    (r(len * len - 1) * k - r(3 * (len - 1) * (len - 1)))
                        / r((len - 2) * (len - 3)),
                ),
            ] {
                let value = state.skewness(population)?;
                let expected = QuadraticSurd::sqrt(skew_sq)?;
                assert_eq!(value, if m3 < Q::ZERO { -expected } else { expected });
                assert_eq!(state.excess_kurtosis(population)?, excess);
            }
            for split in 0..=xs.len() {
                let (left, right) = xs.split_at(split);
                let mut merged = partial(right)?;
                merged.merge(&partial(left)?)?;
                assert_eq!(merged, state);
            }
        }
    }
    Ok(())
}

#[test]
fn decimal_cohorts_and_zero_signs() -> Test {
    let mut s = State::default();
    for x in [
        Decimal::new(120, 2),
        Decimal::new(12, 1),
        -Decimal::ZERO,
        Decimal::ZERO,
        Decimal::new(18, 1),
    ] {
        s.push_decimal(&x)?;
    }
    assert_eq!(
        s,
        partial(&[
            Q::new(6, 5)?,
            Q::new(6, 5)?,
            Q::ZERO,
            Q::ZERO,
            Q::new(9, 5)?
        ])?
    );
    let saved = s.clone();
    assert_eq!(s.push_decimal(&Decimal::NAN), Err(NonFinite));
    assert_eq!(s, saved);
    Ok(())
}

#[test]
fn corrections_and_constant_data() -> Test {
    let mut s = State::new();
    assert!(s.is_empty());
    assert_eq!(s.third(), Err(Invalid));
    assert_eq!(s.fourth(), Err(Invalid));
    for n in 1..=5 {
        s.push(&Q::ONE)?;
        assert_eq!(s.len(), n);
        assert_eq!(s.third()?, Q::ZERO);
        assert_eq!(s.fourth()?, Q::ZERO);
        assert_eq!(s.skewness(Entire), Err(DivisionByZero));
        assert_eq!(s.excess_kurtosis(Entire), Err(DivisionByZero));
        assert_eq!(
            s.skewness(Sample),
            Err(if n < 3 { Invalid } else { DivisionByZero })
        );
        assert_eq!(
            s.excess_kurtosis(Sample),
            Err(if n < 4 { Invalid } else { DivisionByZero })
        );
    }
    Ok(())
}

#[test]
fn fourth_sum_count_and_component_overflow_leave_state_intact() -> Test {
    assert_eq!(State::with_max_bits(0), Err(Invalid));
    let mut s = State::with_max_bits(5)?;
    let x = Q::from_integer(2);
    s.push(&x)?;
    let saved = s.clone();
    // Two fourth powers of 2 require six bits. All earlier sums fit.
    assert_eq!(s.push(&x), Err(Range));
    assert_eq!(s.merge(&saved), Err(Range));
    assert_eq!(s.push_decimal(&Decimal::new(1, 10000)), Err(Range));
    assert_eq!(s, saved);
    s.clear();
    assert!(s.is_empty());
    assert_eq!(s.push(&Q::new(1, 3)?), Err(Range));
    s.push(&Q::ZERO)?;
    for _ in 0..63 {
        s.merge(&s.clone())?;
    }
    let saved = s.clone();
    assert_eq!(s.merge(&saved), Err(Range));
    assert_eq!(s, saved);
    Ok(())
}

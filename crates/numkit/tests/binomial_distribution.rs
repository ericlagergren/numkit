//! Independent binomial checks by direct enumeration and incomplete beta.
#![cfg(feature = "alloc")]

use numkit::{Context, ConversionError, Decimal, Rational as Q, discrete::Binomial};

type Test = Result<(), ConversionError>;

#[test]
fn all_weighted_coin_sequences() -> Test {
    for n in 0..=8 {
        for p in 0..=3i128 {
            let law = Binomial::new(n, Q::new(p, 3)?)?;
            assert_eq!(law.trials(), n);
            // Three equiprobable faces, of which p count as heads.
            let size = 3u32.pow(n);
            let mut counts = vec![0i128; n as usize + 1];
            for mut word in 0..size {
                let mut successes = 0usize;
                for _ in 0..n {
                    successes += usize::from(i128::from(word % 3) < p);
                    word /= 3;
                }
                counts[successes] += 1;
            }
            let mut total = 0;
            for (k, count) in (0i64..).zip(counts) {
                let weight = |v| Q::new(v, u128::from(size));
                total += count;
                assert_eq!(law.pmf(k)?, weight(count)?);
                assert_eq!(law.cdf(k)?, weight(total)?);
                assert_eq!(law.sf(k)?, weight(i128::from(size) - total)?);
                if count > 0 {
                    assert_eq!(i64::from(law.quantile(&weight(total)?)?), k);
                    let q = weight(i128::from(size) - total)?;
                    assert_eq!(i64::from(law.isf(&q)?), k);
                    // Every positive atom has at least one sequence. Move
                    // half a sequence to either side of this exact jump.
                    let half = Q::new(1, 2 * u128::from(size))?;
                    assert_eq!(i64::from(law.isf(&(&q + &half))?), k);
                    if q > Q::ZERO {
                        assert_eq!(i64::from(law.isf(&(&q - &half))?), k + 1);
                    }
                }
            }
            assert_eq!(law.cdf(i64::MIN)?, Q::ZERO);
            assert_eq!(law.sf(i64::MIN)?, Q::ONE);
            assert_eq!(law.pmf(i64::MAX)?, Q::ZERO);
            assert_eq!(law.pmf(-1)?, Q::ZERO);
            assert_eq!(law.cdf(i64::MAX)?, Q::ONE);
            assert_eq!(law.sf(i64::MAX)?, Q::ZERO);
            let (lo, hi) = law.support();
            assert_eq!(law.quantile(&Q::ZERO)?, lo);
            assert_eq!(law.quantile(&Q::ONE)?, hi);
            assert_eq!(law.isf(&Q::ZERO)?, hi);
            assert_eq!(law.isf(&Q::ONE)?, lo);
        }
    }
    Ok(())
}

#[test]
fn beta_identity_and_small_tails() -> Test {
    for p in [Decimal::new(1, 5), Decimal::new(7, 1), Decimal::new(999, 3)] {
        let mut cx = Context::UNLIMITED;
        let n = 42;
        let b = Binomial::new(n, p.to_rational()?)?;
        for k in [0, 1, 2, 20, 40, 41] {
            let a = Decimal::from(k + 1);
            let d = Decimal::from(n - k);
            assert_eq!(
                b.cdf(i64::from(k))?,
                cx.regularized_beta_complement(&p, &a, &d).to_rational()?
            );
            assert_eq!(
                b.sf(i64::from(k))?,
                cx.regularized_beta(&p, &a, &d).to_rational()?
            );
        }
    }
    let rare = Binomial::new(1000, Q::new(1, 100)?)?;
    let tail = Q::from_integer(10).checked_powi(-2000)?;
    assert_eq!(rare.sf(999)?, tail);
    assert_eq!(rare.isf(&tail)?, 999);
    assert_eq!(rare.isf(&(&tail / Q::from_integer(2)))?, 1000);
    assert_eq!(rare.quantile(&(Q::ONE - &tail))?, 999);
    assert_eq!(rare.quantile(&(Q::ONE - &tail / Q::from_integer(2)))?, 1000);
    Ok(())
}

#[test]
fn exact_quantile_at_and_between_jumps() -> Test {
    let law = Binomial::new(100, Q::new(2, 7)?)?;
    for i in 1..=127 {
        let q = Q::new(i, 127)?;
        let k = i64::from(law.quantile(&q)?);
        assert!(law.cdf(k - 1)? < q && q <= law.cdf(k)?);
        if q < Q::ONE {
            let upper = law.isf(&q)?;
            let j = i64::from(upper);
            assert!(law.sf(j)? <= q && q < law.sf(j - 1)?);
            assert_eq!(law.quantile(&(Q::ONE - q))?, upper);
        }
    }
    let law = Binomial::new(Binomial::MAX_TRIALS, Q::new(1, 2)?)?;
    assert_eq!(law.quantile(&Q::new(1, 2)?)?, Binomial::MAX_TRIALS / 2);
    Ok(())
}

#[test]
fn bounds_are_checked_before_exponentiation() -> Test {
    assert!(matches!(
        Binomial::new(1, -Q::ONE),
        Err(ConversionError::Invalid)
    ));
    assert!(matches!(
        Binomial::new(1, Q::from_integer(2)),
        Err(ConversionError::Invalid)
    ));
    assert!(matches!(
        Binomial::new(u32::MAX, Q::ONE),
        Err(ConversionError::Range)
    ));
    assert!(matches!(
        Binomial::new(4096, Q::new(1, 65536)?),
        Err(ConversionError::Range)
    ));
    let law = Binomial::new(2, Q::ONE)?;
    let boundary = Q::from_integer(2).checked_powi(-65535)?;
    let fair = Binomial::new(2, Q::new(1, 2)?)?;
    assert_eq!(fair.isf(&boundary)?, 2);
    assert_eq!(fair.isf(&(Q::ONE - boundary))?, 0);
    let tiny = Q::from_integer(2).checked_powi(-65536)?;
    assert_eq!(law.quantile(&tiny), Err(ConversionError::Range));
    assert_eq!(law.isf(&tiny), Err(ConversionError::Range));
    assert_eq!(law.isf(&-Q::ONE), Err(ConversionError::Invalid));
    assert_eq!(law.isf(&Q::from_integer(2)), Err(ConversionError::Invalid));
    assert_eq!(law.quantile(&-Q::ONE), Err(ConversionError::Invalid));
    Ok(())
}

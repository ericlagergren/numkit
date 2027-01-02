//! Conditional table probabilities and exact sign inference.
#![cfg(feature = "stats")]

use numkit::{
    Bid64,
    ConversionError::{Invalid, NonFinite, Range},
    Fixed32, Rational as Q,
    inference::{
        Alternative::{Greater, Less, TwoSided},
        MAX_OBSERVATIONS, fisher_exact, sign_test,
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn reference_tables() -> Test {
    // Python math.comb and fractions.Fraction, cross-checked with
    // scipy.stats.fisher_exact 1.17.0 for each tail convention.
    for (table, answers) in [
        ([[6, 2], [1, 4]], ["427/429", "37/429", "4/39"]),
        ([[1, 9], [11, 3]], ["41/29716", "29715/29716", "41/14858"]),
        ([[0, 12], [8, 2]], ["1/7106", "1", "1/7106"]),
        ([[8, 2], [1, 5]], ["1143/1144", "7/286", "5/143"]),
        ([[3, 22], [1, 8]], ["1533/2108", "16675/23188", "1"]),
        (
            [[10, 20], [30, 40]],
            [
                "222975860153/880175727969",
                "763677397975/880175727969",
                "782820179214422/1551749808409347",
            ],
        ),
        (
            [[42, 73], [69, 27]],
            [
                "1844003156838389917648987751260720398642827/7935283130249253021626207102435133234978134091820",
                "7935282735569562103855036036213539562822311686993/7935283130249253021626207102435133234978134091820",
                "32858474956740773739456372323828327610453739/115061605388614168813580002985309431907182944331390",
            ],
        ),
    ] {
        for (alternative, s) in [Less, Greater, TwoSided].into_iter().zip(answers) {
            assert_eq!(fisher_exact(table, alternative)?, s.parse::<Q>()?);
        }
    }
    Ok(())
}

#[test]
fn enumerate_all_assignments_for_small_margins() -> Test {
    for n in 0u32..=9 {
        for row in 0..=n {
            for column in 0..=n {
                // Enumerate row labels on n slots with the first column
                // occupying a fixed prefix. No special functions needed.
                let mut mass = vec![0u32; n as usize + 1];
                let mut total = 0u32;
                for mask in 0u32..(1 << n) {
                    if mask.count_ones() == row {
                        let a = (mask & ((1 << column) - 1)).count_ones();
                        mass[a as usize] += 1;
                        total += 1;
                    }
                }
                for (i, &count) in mass.iter().enumerate().filter(|(_, m)| **m != 0) {
                    let a = i as u32;
                    let t = [[a, row - a], [column - a, n - row - (column - a)]];
                    for alternative in [Less, Greater, TwoSided] {
                        let mut numerator = 0;
                        for (j, &weight) in mass.iter().enumerate() {
                            if match alternative {
                                Less => j <= i,
                                Greater => j >= i,
                                TwoSided => weight <= count,
                            } {
                                numerator += weight;
                            }
                        }
                        let expected = Q::new(i128::from(numerator), u128::from(total))?;
                        assert_eq!(
                            fisher_exact(t, alternative)?,
                            expected,
                            "{t:?} {alternative:?}"
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn sign_tail_against_all_bit_patterns() -> Test {
    for n in 1usize..=10 {
        let y = vec![Q::ZERO; n];
        let outcomes = 1u32 << n;
        for positive in 0..=n {
            let x = (0..n)
                .map(|i| if i < positive { Q::ONE } else { -Q::ONE })
                .collect::<Vec<_>>();
            for alternative in [Less, Greater, TwoSided] {
                let mut accept = 0i128;
                for bits in 0..outcomes {
                    let k = bits.count_ones() as usize;
                    if match alternative {
                        Less => k <= positive,
                        Greater => k >= positive,
                        TwoSided => k.abs_diff(n - k) >= positive.abs_diff(n - positive),
                    } {
                        accept += 1;
                    }
                }
                let result = sign_test(&x, &y, alternative)?;
                assert_eq!(result.p_value, Q::new(accept, u128::from(outcomes))?);
                assert_eq!(result.positive as usize, positive);
                assert_eq!(result.negative as usize, n - positive);
                assert_eq!(result.tied, 0);
            }
        }
    }
    Ok(())
}

#[test]
fn ties_use_numerical_equality_and_differences_need_not_fit() -> Test {
    let x = ["-0", "1.00", "2", "-1", "3"].map(|s| s.parse::<Bid64>().unwrap());
    let y = ["0.0", "1", "0", "0", "0"].map(|s| s.parse::<Bid64>().unwrap());
    let s = sign_test(&x, &y, Greater)?;
    assert_eq!((s.positive, s.negative, s.tied), (2, 1, 2));
    assert_eq!(s.p_value, Q::new(1, 2)?);
    type T = Fixed32<0>;
    let t = sign_test(&[T::from_raw(i32::MAX)], &[T::from_raw(i32::MIN)], Less)?;
    assert_eq!(t.p_value, Q::ONE);
    Ok(())
}

#[test]
fn fisher_at_the_count_type_limit() -> Test {
    assert_eq!(fisher_exact([[u32::MAX, 1], [0, 0]], Less), Err(Range));
    let n = u32::MAX;
    assert_eq!(fisher_exact([[0, 0], [n, 0]], TwoSided)?, Q::ONE);
    // One exceptional observation. Each table has just two possible
    // outcomes, even when a margin is n−1.
    let rare = Q::new(1, u128::from(n))?;
    for table in [[[1, 0], [0, n - 1]], [[n - 1, 0], [0, 1]]] {
        assert_eq!(fisher_exact(table, Greater)?, rare);
        assert_eq!(fisher_exact(table, TwoSided)?, rare);
        assert_eq!(fisher_exact(table, Less)?, Q::ONE);
    }
    assert_eq!(fisher_exact([[0, n - 1], [1, 0]], Less)?, rare);
    Ok(())
}

#[test]
fn fisher_beyond_twenty_thousand() -> Test {
    // At equal margins only the two endpoint tables have weight one.
    let k = 10_001;
    let denominator = numkit::discrete::binomial(2 * k, k)?;
    assert_eq!(
        fisher_exact([[k, 0], [0, k]], TwoSided)?,
        Q::from_ratio(2.into(), denominator)?
    );
    Ok(())
}

#[test]
fn tiny_sign_tails_and_invalid_pairs() -> Test {
    assert_eq!(
        sign_test(&[Bid64::NAN], &[Bid64::ONE], Less),
        Err(NonFinite)
    );
    assert_eq!(sign_test(&[Bid64::ONE], &[], Less), Err(Invalid));
    assert_eq!(sign_test(&[Q::ONE], &[Q::ONE], Less), Err(Invalid));
    assert_eq!(MAX_OBSERVATIONS, 20_000);
    let n = MAX_OBSERVATIONS as usize + 1;
    let mut x = vec![Q::ONE; n + 1];
    let y = vec![Q::ZERO; n + 1];
    x[n] = Q::ZERO;
    let expected = Q::from_integer(2).checked_powi(-(n as i32))?;
    let result = sign_test(&x, &y, Greater)?;
    assert_eq!(
        (result.positive, result.negative, result.tied),
        (20_001, 0, 1)
    );
    assert_eq!(result.p_value, expected);
    assert_eq!(sign_test(&y, &x, Less)?.p_value, expected);
    assert_eq!(sign_test(&x, &y, TwoSided)?.p_value, &expected + &expected);
    // With an odd number of non-ties, a bare majority has tail 1/2.
    x[..n / 2].fill(-Q::ONE);
    assert_eq!(sign_test(&x, &y, Greater)?.p_value, Q::new(1, 2)?);
    Ok(())
}

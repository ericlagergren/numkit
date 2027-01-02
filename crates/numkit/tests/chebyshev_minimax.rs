//! Exact uniform approximation bounds for finite Chebyshev series.
#![cfg(all(feature = "poly", feature = "solve"))]

use numkit::{
    ConversionError, Rational as Q, RationalPolynomial as P,
    orthogonal::{ChebyshevSeries, MAX_DEGREE},
};

type Test = Result<(), ConversionError>;

fn q(n: i128) -> Q {
    Q::from_integer(n)
}

#[test]
fn zero_error_and_wide_degree_witnesses() -> Test {
    let padded = [Q::ZERO, Q::ZERO, q(3)];
    for coefficients in [&[][..], &padded[..], &[Q::ZERO][..]] {
        let series = ChebyshevSeries::new(coefficients)?;
        let cut = series.minimax_bounds(0);
        assert_eq!(cut.lower_bound(), &Q::ZERO);
        assert_eq!(cut.upper_bound(), &Q::ZERO);
        assert_eq!(cut.witness_degree(), None);
        assert!(cut.certifies_minimax());
        assert_eq!(cut.truncation(), &series.truncate(0));
    }
    let degree = MAX_DEGREE + 2;
    let mut terms = vec![Q::ZERO; degree as usize + 1];
    terms[0] = Q::ONE;
    terms[1] = q(-2);
    let series = ChebyshevSeries::new(&terms)?;
    for m in [degree, u32::MAX] {
        let full = series.minimax_bounds(m);
        assert_eq!(full.truncation().series, series);
        assert!(full.certifies_minimax());
        assert_eq!(full.upper_bound(), &Q::ZERO);
        assert_eq!(full.witness_degree(), None);
    }
    let leading = series.minimax_bounds(degree - 1);
    assert_eq!(leading.witness_degree(), Some(degree));
    assert_eq!(leading.lower_bound(), &Q::ONE);
    assert!(leading.certifies_minimax());
    let cut = series.minimax_bounds(0);
    assert_eq!(cut.lower_bound(), &q(2));
    assert_eq!(cut.upper_bound(), &q(3));
    // Only the odd degree contributes at j = 1.
    assert_eq!(cut.witness_degree(), Some(1));
    Ok(())
}

#[test]
fn one_degree_drop_on_affine_intervals() -> Test {
    // On [c−h,c+h] substitute x=c+ht. For xⁿ the best error of
    // degree n−1 is hⁿ/2ⁿ⁻¹. The center does not affect that term.
    for (center, half_width) in [(Q::ZERO, Q::ONE), (q(3), q(2)), (q(-7), Q::new(2, 5)?)] {
        let x = P::new([half_width.clone(), center]);
        let mut power = P::new([Q::ONE]);
        for n in 1..=12 {
            power = &power * &x;
            let terms = power.to_chebyshev();
            let bounds = ChebyshevSeries::new(&terms)?.minimax_bounds(n - 1);
            let expected = half_width.checked_powi(n as i32)? / q(2).checked_powi(n as i32 - 1)?;
            assert_eq!(bounds.lower_bound(), &expected);
            assert_eq!(bounds.witness_degree(), Some(n));
            assert!(bounds.certifies_minimax());
            let cut = bounds.truncation().series;
            assert_eq!(power.evaluate(&Q::ONE) - cut.evaluate(&Q::ONE), expected);
        }
    }
    Ok(())
}

#[test]
fn alias_reinforcement_cancellation_and_ties() -> Test {
    // T₂, T₆ and T₁₀ agree at the extrema of T₂.
    let mut terms = vec![Q::ZERO; 11];
    terms[0] = Q::new(-1, 3)?;
    terms[4] = Q::new(-1, 6)?;
    terms[8] = Q::new(-1, 2)?;
    terms[9] = q(40);
    terms[10] = q(-8);
    let sharp = ChebyshevSeries::new(&terms)?.minimax_bounds(1);
    assert_eq!(sharp.lower_bound(), &Q::ONE);
    assert_eq!(sharp.witness_degree(), Some(2));
    assert!(sharp.certifies_minimax());

    terms[8] = Q::new(1, 2)?;
    let gap = ChebyshevSeries::new(&terms)?.minimax_bounds(1);
    assert_eq!(gap.upper_bound(), &Q::ONE);
    assert_eq!(gap.lower_bound(), &Q::new(1, 3)?);
    assert_eq!(gap.witness_degree(), Some(10));
    assert!(!gap.certifies_minimax());

    // T₂ + T₁ = 2x² + x − 1. Extrema at 1 and −1/4 imply the
    // optimal constant is 7/16 with uniform error 25/16.
    let mixed = [Q::ONE, Q::ONE, Q::ZERO];
    let series = ChebyshevSeries::new(&mixed)?;
    let b = series.minimax_bounds(0);
    assert_eq!(b.witness_degree(), Some(1));
    assert_eq!(b.lower_bound(), &Q::ONE);
    assert_eq!(b.upper_bound(), &q(2));
    let low = series.evaluate(&Q::new(-1, 4)?);
    let high = series.evaluate(&Q::ONE);
    assert_eq!((&low + &high) / q(2), Q::new(7, 16)?);
    let optimum = (high - low) / q(2);
    assert_eq!(optimum, Q::new(25, 16)?);
    assert!(b.lower_bound() < &optimum && &optimum < b.upper_bound());

    // Odd symmetry makes zero the optimal constant for T₁−T₃,
    // even though these bounds do not certify that fact.
    let odd = [-Q::ONE, Q::ZERO, Q::ONE, Q::ZERO];
    let inconclusive = ChebyshevSeries::new(&odd)?.minimax_bounds(0);
    assert_eq!(inconclusive.lower_bound(), &Q::ONE);
    assert_eq!(inconclusive.upper_bound(), &q(2));
    assert!(!inconclusive.certifies_minimax());
    Ok(())
}

// Build T_j from the three-term recurrence. Remainder modulo
// (x²−1) T'_j interpolates the target at all j+1 extrema of T_j.
// Its leading term of degree j divided by that of T_j gives the
// signed average, without cosine evaluations or index selection.
fn extrema_averages(target: &P, n: u32) -> Result<Vec<Q>, ConversionError> {
    let twice_x = P::new([q(2), Q::ZERO]);
    let endpoints = P::new([Q::ONE, Q::ZERO, -Q::ONE]);
    let mut previous = P::new([Q::ONE]);
    let mut current = P::new([Q::ONE, Q::ZERO]);
    let mut values = vec![Q::ZERO];
    for j in 1..=n {
        let nodes = &endpoints * current.derivative();
        let interpolation = target.checked_rem(&nodes)?;
        let value = if interpolation.degree() == Some(j as usize) {
            &interpolation.coefficients()[0] / &current.coefficients()[0]
        } else {
            Q::ZERO
        };
        values.push(if value.is_sign_negative() {
            -value
        } else {
            value
        });
        (previous, current) = (current.clone(), &twice_x * current - previous);
    }
    Ok(values)
}

#[test]
fn compare_all_cuts_to_extrema_interpolation() -> Test {
    let mut count = 0;
    for n in [1, 2, 3, 6, 9, 12, 18, 24] {
        for seed in 0..4 {
            let terms = (0..=n)
                .map(|i| {
                    let k = i128::from(i);
                    Q::new(
                        (17 * k + 9 * seed + k * k) % 23 - 11,
                        (1 + (k + seed) % 5) as u128,
                    )
                })
                .collect::<Result<Vec<_>, _>>()?;
            let series = ChebyshevSeries::new(&terms)?;
            let target = P::from_chebyshev(&terms);
            let values = extrema_averages(&target, n)?;
            for m in 0..=n {
                let bounds = series.minimax_bounds(m);
                let mut best = Q::ZERO;
                let mut witness = None;
                for j in m + 1..=n {
                    if values[j as usize] > best {
                        best = values[j as usize].clone();
                        witness = Some(j);
                    }
                }
                assert_eq!(bounds.lower_bound(), &best);
                assert_eq!(bounds.witness_degree(), witness);
                assert_eq!(bounds.truncation(), &series.truncate(m));
                assert!(bounds.upper_bound() >= bounds.lower_bound());
                count += 1;
            }
        }
    }
    assert_eq!(count, 332);
    Ok(())
}

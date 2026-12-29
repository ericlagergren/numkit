//! Exact verification of proposed uniform minimax error and alternation.
#![cfg(feature = "alloc")]

use numkit::{ConversionError, Rational as Q, RationalPolynomial as P};

type Test = Result<(), ConversionError>;

fn q(n: i128) -> Q {
    Q::from_integer(n)
}

fn p<const N: usize>(c: [i128; N]) -> P {
    P::new(c.map(q))
}

fn t(n: usize) -> P {
    let mut c = vec![Q::ONE];
    c.resize(n + 1, Q::ZERO);
    P::from_chebyshev(&c)
}

#[test]
fn best_constant_and_error_are_separate_claims() -> Test {
    // 2x²+x−1 takes values −9/8 at −1/4 and 2 at 1.
    let f = p([2, 1, -1]);
    let best = P::new([Q::new(7, 16)?]);
    let check = |candidate: &P, error: Q| f.certify_minimax(candidate, 0, &error, q(-1)..=q(1), 8);
    assert_eq!(check(&best, Q::new(25, 16)?)?, Some(true));
    assert_eq!(check(&best, Q::new(24, 16)?)?, Some(false));
    assert_eq!(check(&best, Q::new(26, 16)?)?, Some(false));
    assert_eq!(check(&P::ZERO, q(2))?, Some(false));
    assert_eq!(check(&f, Q::ZERO)?, Some(false));
    // A nonoptimal constant with the correct maximum error.
    assert_eq!(check(&p([1]), Q::new(17, 8)?)?, Some(false));
    Ok(())
}

#[test]
fn chebyshev_alternation_on_affine_intervals() -> Test {
    let linear = P::new([Q::new(1, 2)?, Q::new(-3, 2)?]);
    let mut checked = 0;
    for n in 1..=18 {
        let residual = t(n).compose(&linear);
        let candidate = if n == 1 { p([1]) } else { p([2, -5]) };
        for sign in [-1, 1] {
            let height = Q::new(7, 11)?;
            let f = &candidate + &residual * P::new([q(sign) * &height]);
            for m in [n - 1, n / 2] {
                assert_eq!(
                    f.certify_minimax(&candidate, m, &height, q(1)..=q(5), 128)?,
                    Some(true)
                );
                checked += 1;
            }
            assert_eq!(
                f.certify_minimax(&candidate, n, &height, q(1)..=q(5), 128)?,
                Some(false)
            );
        }
    }
    assert_eq!(checked, 72);
    Ok(())
}

#[test]
fn irrational_contacts_and_an_exhausted_budget() -> Test {
    // T₄ reaches its extremes at −1, −1/√2, 0, 1/√2 and 1.
    // One split separates the interior points and leaves the two
    // irrational contacts isolated in adjacent open intervals.
    let f = t(4);
    let check = |m, steps| f.certify_minimax(&P::ZERO, m, &Q::ONE, -Q::ONE..=Q::ONE, steps);
    assert_eq!(check(3, 0)?, None);
    assert_eq!(check(3, 1)?, Some(true));
    assert_eq!(check(0, 1)?, Some(true));
    assert_eq!(check(3, P::MAX_MINIMAX_STEPS)?, Some(true));
    // With only four possible contacts (the left endpoint excluded by
    // changing the domain), the count alone refutes optimality for degree three.
    assert_eq!(
        f.certify_minimax(&P::ZERO, 3, &Q::ONE, Q::new(-3, 4)?..=Q::ONE, 0)?,
        Some(false)
    );
    Ok(())
}

#[test]
fn repeated_contacts_and_extra_runs() -> Test {
    // T₃ is monotone between two stationary endpoints, at opposite levels.
    let f = t(3);
    let half = Q::new(1, 2)?;
    assert_eq!(
        f.certify_minimax(&P::ZERO, 0, &Q::ONE, -&half..=half, 0)?,
        Some(true)
    );

    // The middle contact at zero has multiplicity four.
    let f = p([2, 0, 0, 0, -1]);
    for domain in [q(-1)..=q(1), q(-1)..=q(0)] {
        let m = usize::from(domain.end() == &Q::ONE);
        assert_eq!(
            f.certify_minimax(&P::ZERO, m, &Q::ONE, domain, 0)?,
            Some(true)
        );
    }

    // 32/9 (x²−1/4)² − 1 has signs +,−,−,+ at −1,−1/2,1/2,1.
    // The two equal signs count as one run.
    let f = p([32, 0, -16, 0, -7]) * P::new([Q::new(1, 9)?]);
    for (m, want) in [(0, true), (1, true), (2, false)] {
        assert_eq!(
            f.certify_minimax(&P::ZERO, m, &Q::ONE, q(-1)..=q(1), 1)?,
            Some(want)
        );
    }
    Ok(())
}

#[test]
fn crossing_the_levels_invalidates_alternation() -> Test {
    // Both endpoints have value zero. Interior contacts with ±1
    // are present, but the polynomial crosses both levels.
    let f = p([-4, 0, 4, 0]);
    assert_eq!(
        f.certify_minimax(&P::ZERO, 0, &Q::ONE, q(-1)..=q(1), 16)?,
        Some(false)
    );
    // On [−1,1], T₃ has four alternating contacts at ±1. On [−1,2]
    // the final one is a simple interior root. Check every contact
    // even when the earlier ones already give enough alternations.
    let g = t(3);
    assert_eq!(
        g.certify_minimax(&P::ZERO, 0, &Q::ONE, q(-1)..=q(2), 16)?,
        Some(false)
    );
    Ok(())
}

#[test]
fn exact_targets_and_invalid_domains() -> Test {
    let f = p([3, 1]);
    let check = |candidate: &P, m, e| f.certify_minimax(candidate, m, &q(e), q(-1)..=q(1), 0);
    assert_eq!(check(&f, 0, 0)?, Some(false));
    assert_eq!(check(&f, 1, 0)?, Some(true));
    assert_eq!(check(&f, usize::MAX, 0)?, Some(true));
    assert_eq!(check(&f, 2, 1)?, Some(false));
    assert_eq!(check(&p([3, 0]), 1, 0)?, Some(false));
    // The contact polynomial vanishes identically for both shifts.
    assert_eq!(check(&p([3, 0]), 1, 1)?, Some(false));
    assert_eq!(check(&p([3, 2]), 1, 1)?, Some(false));
    assert_eq!(check(&P::ZERO, 0, 0)?, Some(false));
    assert_eq!(check(&P::ZERO, 0, -1), Err(ConversionError::Invalid));
    assert_eq!(
        P::ZERO.certify_minimax(&P::ZERO, 0, &Q::ZERO, q(-1)..=q(1), 0)?,
        Some(true)
    );
    for end in [q(-1), q(0)] {
        assert_eq!(
            f.certify_minimax(&f, 1, &Q::ZERO, Q::ZERO..=end, 0),
            Err(ConversionError::Invalid)
        );
    }
    Ok(())
}

#[test]
fn large_components_and_exact_shortcuts() -> Test {
    let scale = q(2).checked_powi(512)?;
    let candidate = t(17) * P::new([scale.clone()]);
    let f = &candidate + &t(18) * P::new([scale.clone()]);
    let check = |m, e: &Q| f.certify_minimax(&candidate, m, e, q(-1)..=q(1), u32::MAX);
    assert_eq!(check(17, &scale)?, Some(true));
    assert_eq!(check(16, &scale)?, Some(false));
    assert_eq!(check(17, &-&scale), Err(ConversionError::Invalid));
    assert_eq!(check(usize::MAX, &Q::ZERO)?, Some(false));
    assert_eq!(
        f.certify_minimax(&f, usize::MAX, &Q::ZERO, -&scale..=scale, u32::MAX)?,
        Some(true)
    );
    Ok(())
}

#[test]
fn large_common_denominator() -> Test {
    // Pairwise coprime denominators with product above 2^1024.
    // This odd, strictly increasing polynomial has opposite extrema
    // at ±1, so zero is the best constant with error a + b + c.
    let a = q(2).checked_powi(-400)?;
    let b = q(3).checked_powi(-250)?;
    let c = q(5).checked_powi(-170)?;
    let error = &a + &b + &c;
    let f = P::new([a, Q::ZERO, b, Q::ZERO, c, Q::ZERO]);
    for (m, want) in [(0, true), (1, false)] {
        assert_eq!(
            f.certify_minimax(&P::ZERO, m, &error, q(-1)..=q(1), 0)?,
            Some(want)
        );
    }
    Ok(())
}

#[test]
fn contact_order_after_4097_splits() -> Test {
    // The two simple contacts are 1 and 2. After 4096 splits both
    // remain in (0, 4). The next midpoint exposes the crossing at 2.
    let f = p([2, -3]);
    let end = q(2).checked_powi(4098)?;
    let check = |steps| f.certify_minimax(&P::ZERO, 0, &Q::ONE, Q::ZERO..=end.clone(), steps);
    assert_eq!(check(4096)?, None);
    assert_eq!(check(4097)?, Some(false));
    assert_eq!(check(u32::MAX)?, Some(false));
    Ok(())
}

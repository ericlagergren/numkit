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
fn all_allowed_degrees_on_affine_intervals() -> Test {
    let linear = P::new([Q::new(1, 2)?, Q::new(-3, 2)?]);
    let mut checked = 0;
    for n in 1..=P::MAX_MINIMAX_DEGREE {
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
    assert_eq!(checked, 64);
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
fn size_limits_precede_shortcuts() -> Test {
    let range = Err(ConversionError::Range);
    let check = |f: &P, g: &P, e: &Q, end: Q, steps| {
        f.certify_minimax(g, usize::MAX, e, Q::ZERO..=end, steps)
    };
    let zero = P::ZERO;
    assert_eq!(
        check(&zero, &zero, &Q::ZERO, Q::ONE, P::MAX_MINIMAX_STEPS + 1),
        range
    );
    let large = q(2).checked_powi(P::MAX_MINIMAX_BITS as i32)?;
    assert_eq!(check(&zero, &zero, &Q::ZERO, large.clone(), 0), range);
    assert_eq!(check(&zero, &zero, &large, Q::ONE, 0), range);
    let denominators = P::new([
        q(2).checked_powi(-400)?,
        q(3).checked_powi(-250)?,
        q(5).checked_powi(-170)?,
    ]);
    for invalid in [t(P::MAX_MINIMAX_DEGREE + 1), P::new([large]), denominators] {
        assert_eq!(check(&invalid, &zero, &Q::ZERO, Q::ONE, 0), range);
        assert_eq!(check(&zero, &invalid, &Q::ZERO, Q::ONE, 0), range);
    }
    Ok(())
}

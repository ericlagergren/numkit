//! Principal branch and exact Gaussian binomial witnesses.

use super::{
    D, G, P, RealError, Test, check, g,
    guarded::{enlarge, verify},
    point, rect,
};

fn signed(root: G, sign: i128) -> Test<G> {
    if sign > 0 {
        Ok(root)
    } else {
        Ok(g(1, 0).checked_div(&root)?)
    }
}

#[test]
fn exact_binomial_witnesses_for_nonreal_uncertain_inputs() -> Test {
    // P = c + az². At c = (2+i)² = 3+4i choose a so that
    // P(1) = (2+3i/4)² or (2+5i/4)². All roots are principal.
    let c = g(3, 4);
    let family = P::new(&[
        rect("-0.0625", "0.5", "0", "1")?,
        point(0, 0)?,
        rect("3.005", "0.005", "3.995", "0.005")?,
    ])?;
    let domain = rect("0.875", "0.125", "0", "0.125")?;
    let one = point(1, 0)?;
    for (sign, formal, model) in [
        (
            1,
            P::sqrt_series_at as fn(&P, _, _) -> _,
            P::truncated_sqrt_on as fn(&P, _, _, _) -> _,
        ),
        (-1, P::recip_sqrt_series_at, P::truncated_recip_sqrt_on),
    ] {
        for (n, p) in [(0, 1), (1, 20), (6, 1), (9, 24), (12, 36)] {
            let prefix = formal(&family, n, p)?;
            let result = model(&family, n, &domain, p)?;
            assert_eq!(result.0, prefix);
            let image = enlarge(result, &one, p)?;
            for y in [3, 5] {
                let root = g(8, y).checked_div(&g(4, 0))?;
                let scaled = (&root * &root - &c).checked_div(&c)?;
                let mut term = signed(g(2, 1), sign)?;
                let mut sum = term.clone();
                check(&prefix, 0, &term)?;
                for i in 1..=n {
                    if i % 2 == 0 {
                        // binom(σ/2,k) / binom(σ/2,k−1), i=2k.
                        let ratio = g(sign + 2 - i as i128, 0).checked_div(&g(i as i128, 0))?;
                        term = term * &scaled * ratio;
                        check(&prefix, i, &term)?;
                        sum += &term;
                    } else {
                        check(&prefix, i, &g(0, 0))?;
                    }
                }
                verify(&image, &signed(root, sign)?, &sum)?;
            }
        }
    }
    Ok(())
}

#[test]
fn sparse_terms_above_the_prefix_and_at_degree_128() -> Test {
    let mut terms = vec![point(0, 0)?; 65];
    terms[0] = rect("0.125", "0", "0", "0")?;
    terms[64] = point(1, 0)?;
    let p = P::new(&terms)?;
    let z = point(1, 0)?;
    // P = 1 + z^64/8. Order 63 needs the input term against
    // q₀. Order 64 needs the product of two degree-64 terms.
    let (f, b) = p.truncated_sqrt_on(63, &z, 20)?;
    assert_eq!(f.coefficients().len(), 1);
    assert!(b > D::new(76, 3) && b < D::new(77, 3));
    let (f, b) = p.truncated_recip_sqrt_on(63, &z, 20)?;
    assert_eq!(f.coefficients().len(), 1);
    assert!(b > D::new(71, 3) && b < D::new(72, 3));
    let (f, b) = p.truncated_sqrt_on(64, &z, 20)?;
    check(&f, 64, &g(1, 0).checked_div(&g(16, 0))?)?;
    assert!(b > D::new(238, 5) && b < D::new(24, 4));
    let (f, b) = p.truncated_recip_sqrt_on(64, &z, 20)?;
    check(&f, 64, &g(-1, 0).checked_div(&g(16, 0))?)?;
    assert!(b > D::new(669, 5) && b < D::new(67, 4));
    Ok(())
}

#[test]
fn branch_policy_for_constant_boxes_and_the_full_disk() -> Test {
    let zero = point(0, 0)?;
    let linear = P::new(&[point(1, 0)?, point(1, 0)?])?;
    for (box0, reason) in [
        (zero.clone(), RealError::Domain),
        (rect("-2", "2", "0", "0")?, RealError::Domain),
        (rect("-2", "0", "-1", "1")?, RealError::Unresolved),
        (rect("0", "1", "0", "0")?, RealError::Unresolved),
        (rect("1", "1", "0", "0")?, RealError::Unresolved),
    ] {
        let f = P::new(&[box0])?;
        assert_eq!(f.sqrt_series_at(0, 16), Err(reason));
        assert_eq!(f.recip_sqrt_series_at(0, 16), Err(reason));
        assert_eq!(f.truncated_sqrt_on(0, &zero, 16), Err(reason));
        assert_eq!(f.truncated_recip_sqrt_on(0, &zero, 16), Err(reason));
    }
    for model in [P::truncated_sqrt_on, P::truncated_recip_sqrt_on] {
        // P(1) and P(2) are positive, but their disks touch or cross the cut.
        for z in [point(1, 0)?, point(2, 0)?, rect("0", "0", "1", "0.1")?] {
            assert_eq!(model(&linear, 4, &z, 24), Err(RealError::Unresolved));
        }
        assert!(model(&linear, 4, &rect("0.99", "0", "0", "0")?, 24)?.1 > D::ZERO);
        assert_eq!(model(&linear, 4, &zero, 24)?.1, D::ZERO);
        assert_eq!(model(&P::new(&[])?, 0, &zero, 16), Err(RealError::Domain));
    }
    Ok(())
}

#[test]
fn near_cut_signs_and_distinct_radial_bound() -> Test {
    let unit = point(1, 0)?;
    for below in [false, true] {
        let y = if below { "-1e-30" } else { "1e-30" };
        let f = P::new(&[rect("1e-32", "0", "0", "0")?, rect("-1", "0", y, "0")?])?;
        for reciprocal in [false, true] {
            let (p, b) = if reciprocal {
                f.truncated_recip_sqrt_on(0, &unit, 12)?
            } else {
                f.truncated_sqrt_on(0, &unit, 12)?
            };
            let c = p.coefficients().last().unwrap();
            assert!(c.re.center() > c.re.radius());
            assert_eq!(c.im.center() < &D::ZERO, below != reciprocal);
            // The modulus stays near one despite a distance to the cut
            // of only 10^−30. Using the latter alone would give ~0.005.
            assert!(b > D::ZERO && b < D::new(1, 31));
        }
    }
    Ok(())
}

#[test]
fn tiny_constants_perfect_squares_and_limits() -> Test {
    let zero = point(0, 0)?;
    let f = P::new(&[
        rect("1e-1000", "0", "0", "0")?,
        rect("4e-1000", "0", "0", "0")?,
    ])?;
    let z = point(1, 0)?;
    for (p, expected) in [
        (f.truncated_sqrt_on(4, &z, 20)?, "2e-500"),
        (f.truncated_recip_sqrt_on(4, &z, 20)?, "5e499"),
    ] {
        let c = p.0.coefficients().last().unwrap();
        assert!(c.re.contains(&expected.parse::<D>()?) && c.im.contains(&D::ZERO));
        assert!(p.1 > D::ZERO);
    }
    let square = P::new(&[point(1, 0)?, point(4, 0)?, point(4, 0)?])?;
    let (s, b) = square.truncated_sqrt_on(3, &rect("0.25", "0", "0", "0")?, 20)?;
    assert_eq!(s.coefficients(), &[point(1, 0)?, point(2, 0)?]);
    assert_eq!(b, D::ZERO);
    let constant = P::new(&[point(1, 0)?])?;
    for model in [P::truncated_sqrt_on, P::truncated_recip_sqrt_on] {
        assert_eq!(model(&constant, 64, &z, 4096)?.1, D::ZERO);
        for (n, p) in [
            (65, 1),
            (usize::MAX, 16),
            (1, 0),
            (2, usize::MAX),
            (0, usize::MAX),
        ] {
            assert_eq!(model(&constant, n, &zero, p), Err(RealError::Limit));
            assert_eq!(constant.sqrt_series_at(n, p), Err(RealError::Limit));
            assert_eq!(constant.recip_sqrt_series_at(n, p), Err(RealError::Limit));
        }
    }
    Ok(())
}

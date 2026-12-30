//! Reproducible multivariate normal transforms.

use numkit::{Context, ConversionError::NonFinite, Decimal as D};

use super::{Invalid, Pcg32, Range, Test};

#[test]
fn correlated_vectors_and_replay() -> Test {
    let mean = [D::new(15, 1), D::new(-75, 2), D::new(125, 3)];
    let lower = [
        D::from(2),
        D::ZERO,
        D::ZERO,
        D::new(-5, 1),
        D::from(3),
        D::ZERO,
        D::new(25, 2),
        -D::ONE,
        D::new(125, 2),
    ];
    let mut raw = Pcg32::new(42, 54)?;
    let mut count = 0;
    // Independent standard scores from sqrt(2)*erfinv(2u-1),
    // followed by direct affine projections at 190 and 335 digits.
    for line in include_str!("multivariate.txt").lines() {
        let references = line
            .split('|')
            .map(str::parse)
            .collect::<Result<Vec<D>, _>>()?;
        let mut next = raw.clone();
        next.advance(6);
        for p in [1, 16, 96] {
            let mut c = Context::new(p)?;
            let mut g = raw.clone();
            let values = g.multivariate_normal(&mean, &lower, p)?;
            assert_eq!(
                values,
                references.iter().map(|v| c.round(v)).collect::<Vec<_>>()
            );
            assert_eq!(g, next);
        }
        raw = next;
        count += 1;
    }
    assert_eq!(count, 3);
    Ok(())
}

#[test]
fn diagonal_matches_scalar_with_extreme_zero_quanta() -> Test {
    let mut g = Pcg32::new(99, 31)?;
    g.advance(u64::MAX - 2);
    let mut replay = g.clone();
    let zero: D = "-0e-999999999999".parse()?;
    let mut lower = vec!["0e999999999999".parse::<D>()?; 256];
    let mut mean = vec![zero; 16];
    let mut expected = Vec::new();
    for (i, location) in mean.iter_mut().enumerate() {
        let scale = D::new(1, if i % 2 == 0 { 128 } else { -128 });
        if i % 3 == 0 {
            *location = D::from(7);
        }
        expected.push(replay.normal(location, &scale, 34)?);
        lower[17 * i] = scale;
    }
    let values = g.multivariate_normal(&mean, &lower, 34)?;
    assert_eq!(values, expected);
    assert_eq!(g, replay);
    Ok(())
}

#[test]
fn deep_cancellation_reuses_vector_words() -> Test {
    let mut g = Pcg32::new(42, 54)?;
    let mut replay = g.clone();
    let tiny: D = "1e-128".parse()?;
    let location: D = "0.04622196003962136293602437474644994790473867649300649745871069209315637987002867205515810640360258642492619937351596297144".parse()?;
    let lower = [D::ONE, D::ZERO, D::ONE, tiny.clone()];
    let values = g.multivariate_normal(&[D::ZERO, location], &lower, 96)?;
    // 315- and 530-digit independent evaluations of the second row.
    let reference: D = "1.752575667999510655735249089808806955101294241042721880631409088933833339435808023268684838802368713864283572325132e-123".parse()?;
    assert_eq!(values[1], Context::new(96)?.round(&reference));
    replay.advance(4);
    assert_eq!(g, replay);

    // A rational approximation to the first score cancels over 230
    // digits. The second component includes the other score at 1e-128.
    // Independent erfinv evaluations at 370 and 600 digits agree.
    let mean: D = "45719510852927033088618843931226360630776686897470698806337903286828934781008630144373941883424140691162336804006551".parse()?;
    let scale: D = "989129643436504390883483162648433177290689491893043062441752026546654708038175111583396112786073187955835311365597846".parse()?;
    let lower = [D::ONE, D::ZERO, scale, tiny];
    let initial = Pcg32::new(42, 54)?;
    let mut g = initial.clone();
    let values = g.multivariate_normal(&[D::ZERO, mean], &lower, 34)?;
    assert_eq!(
        values[1],
        "5.001498489193606668701567252375210e-118".parse::<D>()?
    );
    assert_eq!(g, replay);
    Ok(())
}

#[test]
fn parameter_and_factor_checks() -> Test {
    let initial = Pcg32::new(42, 54)?;
    let mut g = initial.clone();
    assert_eq!(g.multivariate_normal(&[], &[], 1), Err(Invalid));
    assert_eq!(g.multivariate_normal(&vec![D::ONE; 17], &[], 1), Err(Range));
    assert_eq!(
        g.multivariate_normal(&[D::ONE, D::ONE], &[D::ONE], 1),
        Err(Invalid)
    );
    for p in [0, 97, usize::MAX] {
        assert_eq!(g.multivariate_normal(&[D::ZERO], &[D::ONE], p), Err(Range));
    }
    for (x, error) in [
        (D::NAN, NonFinite),
        (D::INFINITY, NonFinite),
        ("1e129".parse()?, Range),
        ("1e-129".parse()?, Range),
        (format!("1.{}", "0".repeat(128)).parse()?, Range),
    ] {
        assert_eq!(
            g.multivariate_normal(core::slice::from_ref(&x), &[D::ONE], 16),
            Err(error)
        );
        assert_eq!(g.multivariate_normal(&[D::ZERO], &[x], 16), Err(error));
    }
    for x in [D::ZERO, -D::ZERO, -D::ONE] {
        assert_eq!(g.multivariate_normal(&[D::ONE], &[x], 1), Err(Invalid));
    }
    let upper = [D::ONE, D::new(1, 128), D::ZERO, D::ONE];
    assert_eq!(
        g.multivariate_normal(&[D::ONE, D::ONE], &upper, 1),
        Err(Invalid)
    );
    assert_eq!(g, initial);
    assert_eq!(
        g.multivariate_normal(&[D::ONE], &[D::ONE], 16)?,
        [initial.clone().normal(&D::ONE, &D::ONE, 16)?]
    );
    Ok(())
}

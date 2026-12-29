//! Quantiles of the midpoint grid for positive shape parameters.

use numkit::{Context, ConversionError::NonFinite, Decimal as D};

use super::{Invalid, Pcg32, Range, Test};

#[test]
fn independent_quantiles_and_stream_positions() -> Test {
    let mut raw = Pcg32::new(42, 54)?;
    let mut count = 0;
    // Independent PCG words. Bisect the regularized gamma integral
    // P(2.5, x/2.25) on [0,256] and beta I_x(2.5,1.75) on [0,1].
    // Both brackets agreed to 108 digits after 397 bisections at
    // 150 and 210 decimal digits using mpmath.
    for row in include_str!("shapes.txt").lines() {
        let fields: Vec<_> = row.split('|').collect();
        let start = raw.clone();
        let word = u64::from_str_radix(fields[0], 16)?;
        assert_eq!(raw.next_u64(), word);
        for precision in [1, 16, 96, 97] {
            let mut c = Context::new(precision)?;
            let mut gamma = start.clone();
            let mut beta = start.clone();
            let a = D::new(25, 1);
            assert_eq!(
                gamma.gamma(&a, &D::new(225, 2), precision)?,
                c.round(&fields[1].parse::<D>()?)
            );
            assert_eq!(
                beta.beta(&a, &D::new(175, 2), precision)?,
                c.round(&fields[2].parse::<D>()?)
            );
            assert_eq!(gamma, raw);
            assert_eq!(beta, raw);
        }
        count += 1;
    }
    assert_eq!(count, 4);
    Ok(())
}

#[test]
fn elementary_laws_and_rounded_endpoint() -> Test {
    let mut start = Pcg32::new(42, 54)?;
    let h = D::new(5, 1);
    let mut exact = Context::UNLIMITED;
    let mut c = Context::new(96)?;
    for _ in 0..12 {
        let u = start.clone().unit_open();
        let q = exact.sub(&D::ONE, &u);
        let q2 = exact.mul(&q, &q);
        let x = exact.sub(&D::ONE, &q2);
        assert_eq!(start.clone().beta(&D::ONE, &D::ONE, 96)?, u);
        assert_eq!(
            start.clone().beta(&h, &D::ONE, 96)?,
            c.round(&exact.mul(&u, &u))
        );
        assert_eq!(start.clone().beta(&D::ONE, &h, 96)?, c.round(&x));
        start.advance(2);
    }

    let mut start = Pcg32::new(42, 54)?;
    for (scale, rate) in [("1", "1"), ("1e-128", "1e128"), ("1e128", "1e-128")] {
        let mut g = start.clone();
        let mut e = start.clone();
        assert_eq!(
            g.gamma(&D::ONE, &scale.parse::<D>()?, 40)?,
            e.exponential(&rate.parse::<D>()?, 40)?
        );
        assert_eq!(g, e);
    }
    start.advance(8);
    let u = start.clone().unit_open();
    assert!(u > D::new(95, 2) && u < D::ONE);
    assert_eq!(start.beta(&D::ONE, &D::ONE, 1)?, D::ONE);
    Ok(())
}

#[test]
fn parameters_and_inverse_rejections_are_atomic() -> Test {
    let initial = Pcg32::new(42, 54)?;
    let mut g = initial.clone();
    for p in [0, Context::MAX_PRECISION + 1, usize::MAX] {
        assert_eq!(g.gamma(&D::ONE, &D::ONE, p), Err(Range));
        assert_eq!(g.beta(&D::from(2), &D::from(2), p), Err(Range));
    }
    // The uniform beta quantile requires no iterative inversion.
    assert_eq!(
        g.clone().beta(&D::ONE, &D::ONE, 129)?,
        g.clone().unit_open()
    );
    for (x, error) in [
        (D::NAN, NonFinite),
        (D::INFINITY, NonFinite),
        (-D::INFINITY, NonFinite),
        (D::ZERO, Invalid),
        (-D::ZERO, Invalid),
        (-D::ONE, Invalid),
        ("1e-129".parse()?, Range),
        ("1e129".parse()?, Range),
        (format!("1.{}", "0".repeat(128)).parse()?, Range),
    ] {
        assert_eq!(g.gamma(&x, &D::ONE, 16), Err(error));
        assert_eq!(g.gamma(&D::ONE, &x, 16), Err(error));
        assert_eq!(g.beta(&x, &D::ONE, 16), Err(error));
        assert_eq!(g.beta(&D::ONE, &x, 16), Err(error));
    }
    for x in [D::new(1, 17), "1000000.0001".parse()?] {
        assert_eq!(g.gamma(&x, &D::ONE, 16), Err(Range));
        assert_eq!(g.beta(&x, &D::ONE, 16), Err(Range));
        assert_eq!(g.beta(&D::ONE, &x, 16), Err(Range));
    }
    assert_eq!(g, initial);
    // Let the inverse determine whether this extreme beta quantile
    // is available. A failure must leave both words for the next call.
    let mut replay = initial.clone();
    let u = replay.unit_open();
    let a = D::new(1, 16);
    let quantile = Context::new(16)?.beta_inv(&u, &a, &D::ONE);
    if quantile.is_finite() && quantile > D::ZERO {
        assert_eq!(g.beta(&a, &D::ONE, 16)?, quantile);
        assert_eq!(g, replay);
    } else {
        for _ in 0..2 {
            assert_eq!(g.beta(&a, &D::ONE, 16), Err(Range));
            assert_eq!(g, initial);
        }
        assert_eq!(g.unit_open(), u);
    }
    Ok(())
}

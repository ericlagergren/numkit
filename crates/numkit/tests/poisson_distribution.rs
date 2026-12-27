//! Poisson mass, direct probability tails and discrete inverse thresholds.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn independent_reference_values() -> Test {
    let mut count = 0;
    for row in include_str!("poisson_distribution.txt").lines() {
        let mut fields = row.split_whitespace();
        let rate: Decimal = fields.next().unwrap().parse()?;
        let k: i64 = fields.next().unwrap().parse()?;
        let [mass, cdf, sf, p, q] =
            [(); 5].map(|_| fields.next().unwrap().parse::<Decimal>().unwrap());
        let mut c = Context::new(28)?;
        let mut oracle = c;
        assert_eq!(
            c.poisson_pmf(k, &rate),
            oracle.round(&mass),
            "mass at {k}, rate {rate}"
        );
        assert_eq!(
            c.poisson_cdf(k, &rate),
            oracle.round(&cdf),
            "cdf at {k}, rate {rate}"
        );
        assert_eq!(
            c.poisson_sf(k, &rate),
            oracle.round(&sf),
            "sf at {k}, rate {rate}"
        );
        c.clear_status();
        if p < Decimal::ONE {
            assert_eq!(
                c.poisson_inv(&p, &rate),
                Decimal::from(k),
                "p at {k}, rate {rate}"
            );
        }
        if q < Decimal::ONE {
            assert_eq!(
                c.poisson_isf(&q, &rate),
                Decimal::from(k),
                "q at {k}, rate {rate}"
            );
        }
        assert_eq!(c.status(), Status::EMPTY);
        count += 1;
    }
    assert_eq!(count, 12);
    Ok(())
}

#[test]
fn jump_sides_and_unresolved_comparisons() -> Test {
    let one = Decimal::ONE;
    let mut c = Context::new(2)?;
    let mut down = Context::new(120)?.with_rounding(Rounding::Floor);
    let mut up = down.with_rounding(Rounding::Ceiling);
    // The first jump occurs at exp(−1). These probabilities round
    // identically at the output precision, but lie on opposite sides.
    let low = down.exp_certified(&(-&one));
    let high = up.exp_certified(&(-&one));
    assert_eq!(c.poisson_inv(&low, &one), Decimal::ZERO);
    assert_eq!(c.poisson_inv(&high, &one), one);
    let mut exact = Context::UNLIMITED;
    assert_eq!(c.poisson_isf(&exact.sub(&one, &low), &one), Decimal::ZERO);
    assert_eq!(c.poisson_isf(&exact.sub(&one, &high), &one), one);
    assert_eq!(c.clear_status(), Status::EMPTY);
    let mut wide = Context::new(400)?;
    let unresolved = wide.exp_certified(&(-&one));
    assert!(c.poisson_inv(&unresolved, &one).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    // The reverse survival sum also has to resolve the jump independently.
    let two = Decimal::from(2);
    let e = wide.exp_certified(&(-&two));
    let jump = exact.mul(&e, &Decimal::from(5));
    let q = exact.sub(&one, &jump);
    assert!(c.poisson_isf(&q, &two).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn endpoints_and_support() -> Test {
    let mut c = Context::DEFAULT;
    let (z, o) = (Decimal::ZERO, Decimal::ONE);
    for rate in [&z, &o] {
        assert_eq!(c.poisson_pmf(i64::MIN, rate), z);
        assert_eq!(c.poisson_cdf(-1, rate), z);
        assert_eq!(c.poisson_sf(-1, rate), o);
        assert_eq!(c.poisson_inv(&z, rate), z);
        assert_eq!(c.poisson_isf(&o, rate), z);
    }
    assert_eq!(c.poisson_pmf(0, &z), o);
    assert_eq!(c.poisson_pmf(i64::MAX, &z), z);
    assert_eq!(c.poisson_cdf(0, &z), o);
    assert_eq!(c.poisson_sf(0, &z), z);
    assert_eq!(c.poisson_inv(&o, &z), z);
    assert_eq!(c.poisson_isf(&z, &z), z);
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(c.poisson_inv(&o, &o), Decimal::INFINITY);
    assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
    assert_eq!(c.poisson_isf(&z, &o), Decimal::INFINITY);
    assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
    Ok(())
}

#[test]
fn range_invalid_parameters_and_limits() -> Test {
    let one = Decimal::ONE;
    let half = Decimal::new(5, 1);
    let mut c = Context::new(1)?;
    for rate in [Decimal::INFINITY, -&one] {
        assert!(c.poisson_pmf(0, &rate).is_nan());
        assert!(c.poisson_sf(-1, &rate).is_nan());
        assert!(c.poisson_inv(&Decimal::ZERO, &rate).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    assert!(c.poisson_inv(&(-&one), &one).is_nan());
    assert!(c.poisson_isf(&Decimal::from(2), &one).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert_eq!(
        c.poisson_cdf(0, &"-NaN2".parse::<Decimal>()?).to_string(),
        "-NaN2"
    );
    assert_eq!(
        c.poisson_pmf(1, &"sNaN3".parse::<Decimal>()?).to_string(),
        "NaN3"
    );
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.poisson_pmf(i64::MAX, &one).is_nan());
    assert!(c.poisson_sf(16384, &one).is_nan());
    assert!(c.poisson_inv(&half, &Decimal::from(4097)).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    // A one-digit context cannot return 15 exactly.
    assert!(c.poisson_inv(&half, &Decimal::from(15)).is_nan());
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut exact = Context::UNLIMITED;
    assert_eq!(
        exact.poisson_inv(&half, &Decimal::from(15)),
        Decimal::from(15)
    );
    assert_eq!(exact.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn very_small_tails_and_rounding_direction() -> Test {
    let tiny: Decimal = "1e-2000".parse()?;
    let rate = Decimal::from(2);
    let mut c = Context::new(20)?;
    let k = i64::try_from(&c.poisson_isf(&tiny, &rate))?;
    assert!(c.poisson_sf(k, &rate) <= tiny);
    assert!(c.poisson_sf(k - 1, &rate) > tiny);
    assert_eq!(c.poisson_cdf(k, &rate), Decimal::ONE);
    c.rounding = Rounding::Floor;
    assert_eq!(c.poisson_pmf(0, &tiny), c.next_minus(&Decimal::ONE));
    assert_eq!(c.poisson_pmf(1, &tiny), c.next_minus(&tiny));
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.poisson_pmf(1, &tiny), tiny);
    Ok(())
}

#[test]
fn monotone_quantiles_and_exhausted_sweep() -> Test {
    let mut c = Context::new(3)?;
    let rate = Decimal::new(2375, 2);
    let mut previous = Decimal::ZERO;
    for i in 1..100 {
        let p = Decimal::new(i, 2);
        let q = Decimal::new(100 - i, 2);
        let k = c.poisson_inv(&p, &rate);
        assert!(k >= previous);
        assert_eq!(k, c.poisson_isf(&q, &rate));
        previous = k;
    }
    assert_eq!(c.clear_status(), Status::EMPTY);
    let tail: Decimal = "1e-10000".parse()?;
    assert!(c.poisson_isf(&tail, &Decimal::from(4096)).is_nan());
    assert_eq!(c.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

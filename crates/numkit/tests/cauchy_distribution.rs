//! Direct Cauchy probabilities and inversion in the original tail.
#![cfg(feature = "special")]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn independent_mpmath_values() -> Test {
    let mut count = 0;
    for row in include_str!("cauchy_distribution.txt").lines() {
        let mut fields = row.split_whitespace();
        let [m, s, x, pdf, p, q] =
            [(); 6].map(|_| fields.next().unwrap().parse::<Decimal>().unwrap());
        let mut c = Context::new(32)?;
        let mut exact = c;
        assert_eq!(c.cauchy_pdf(&x, &m, &s), exact.round(&pdf), "pdf {x}");
        assert_eq!(c.cauchy_cdf(&x, &m, &s), exact.round(&p), "cdf {x}");
        assert_eq!(c.cauchy_sf(&x, &m, &s), exact.round(&q), "sf {x}");
        if p < Decimal::ONE {
            assert_eq!(
                c.cauchy_inv(&p, &m, &s),
                exact.round(&x),
                "inv {x} {:?}",
                c.status()
            );
        }
        if q < Decimal::ONE {
            assert_eq!(
                c.cauchy_isf(&q, &m, &s),
                exact.round(&x),
                "isf {x} {:?}",
                c.status()
            );
        }
        count += 1;
    }
    assert_eq!(count, 13);
    Ok(())
}

#[test]
fn median_quartiles_and_infinite_endpoints() -> Test {
    let mut c = Context::UNLIMITED;
    let m = Decimal::from(-3);
    let s = Decimal::from(4);
    let z = Decimal::ZERO;
    let o = Decimal::ONE;
    for (i, point) in [(1, -7), (2, -3), (3, 1)] {
        let p = Decimal::new(i * 25, 2);
        let q = Decimal::new(100 - i * 25, 2);
        let x = Decimal::from(point);
        assert_eq!(c.cauchy_inv(&p, &m, &s), x);
        assert_eq!(c.cauchy_isf(&q, &m, &s), x);
        assert_eq!(c.cauchy_cdf(&x, &m, &s), p);
        assert_eq!(c.cauchy_sf(&x, &m, &s), q);
    }
    for tail in [Decimal::NEG_INFINITY, Decimal::INFINITY] {
        assert_eq!(c.cauchy_pdf(&tail, &m, &s), z);
        let (p, q) = if tail.is_sign_negative() {
            (&z, &o)
        } else {
            (&o, &z)
        };
        assert_eq!(c.cauchy_cdf(&tail, &m, &s), *p);
        assert_eq!(c.cauchy_sf(&tail, &m, &s), *q);
        assert_eq!(c.clear_status(), Status::EMPTY);
        assert_eq!(c.cauchy_inv(p, &m, &s), tail);
        assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
        assert_eq!(c.cauchy_isf(q, &m, &s), tail);
        assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
    }
    Ok(())
}

#[test]
fn extreme_tails_and_directed_near_one() -> Test {
    let mut w = Context::new(70)?;
    let mut c = Context::new(42)?;
    let (zero, one) = (Decimal::ZERO, Decimal::ONE);
    let tiny: Decimal = "1e-12000".parse()?;
    let x = w.cauchy_isf(&tiny, &zero, &one);
    assert_eq!(x.adjusted(), 11999);
    assert_eq!(c.cauchy_sf(&x, &zero, &one), tiny);
    assert_eq!(c.cauchy_cdf(&(-&x), &zero, &one), tiny);
    assert_eq!(c.cauchy_inv(&tiny, &zero, &one), c.round(&(-&x)));
    assert_eq!(c.cauchy_cdf(&x, &zero, &one), one);
    assert!(c.cauchy_pdf(&x, &zero, &one) > zero);
    c.rounding = Rounding::Floor;
    assert_eq!(c.cauchy_cdf(&x, &zero, &one), c.next_minus(&one));
    assert_eq!(c.cauchy_sf(&(-x), &zero, &one), c.next_minus(&one));
    Ok(())
}

#[test]
fn cancellation_near_median_and_quartiles() -> Test {
    let mut exact = Context::UNLIMITED;
    let mut c = Context::new(40)?;
    let (z, o) = (Decimal::ZERO, Decimal::ONE);
    let quarter = Decimal::new(25, 2);
    let h: Decimal = "1e-200".parse()?;
    let above = exact.add(&quarter, &h);
    let below = exact.sub(&quarter, &h);
    let tau = c.tau();
    let correction = c.mul(&tau, &h);
    assert_eq!(c.cauchy_inv(&above, &o, &o), correction);
    assert_eq!(c.cauchy_isf(&below, &(-&o), &o), correction);
    let median = Decimal::new(5, 1);
    let almost = exact.add(&median, &h);
    let pi = c.pi();
    assert_eq!(c.cauchy_inv(&almost, &z, &o), c.mul(&pi, &h));
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.cauchy_inv(&almost, &o, &o), c.next_plus(&o));
    Ok(())
}

#[test]
fn quartile_cancellation_in_exact_context() -> Test {
    let mut exact = Context::UNLIMITED;
    let (p, q) = (Decimal::new(25, 2), Decimal::new(75, 2));
    let scale: Decimal = "1e600".parse()?;
    // A shift by one scale places a quartile at the origin. The
    // forward tails must reconstruct it exactly after standardization.
    for (location, p, q) in [(scale.clone(), &p, &q), (-&scale, &q, &p)] {
        assert_eq!(exact.cauchy_inv(p, &location, &scale), Decimal::ZERO);
        assert_eq!(exact.cauchy_isf(q, &location, &scale), Decimal::ZERO);
        assert_eq!(exact.cauchy_cdf(&-Decimal::ZERO, &location, &scale), *p);
        assert_eq!(exact.cauchy_sf(&Decimal::ZERO, &location, &scale), *q);
    }
    assert_eq!(exact.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn domains_precision_and_exponents() -> Test {
    let mut c = Context::new(12)?;
    let (z, o) = (Decimal::ZERO, Decimal::ONE);
    for bad in [-&o, z.clone(), Decimal::INFINITY] {
        assert!(c.cauchy_pdf(&o, &z, &bad).is_nan());
        assert!(c.cauchy_inv(&z, &o, &bad).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    assert!(c.cauchy_sf(&o, &Decimal::INFINITY, &o).is_nan());
    assert!(c.cauchy_inv(&(-&o), &z, &o).is_nan());
    assert!(c.cauchy_isf(&Decimal::from(2), &z, &o).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert_eq!(
        c.cauchy_pdf(&"-NaN6".parse::<Decimal>()?, &o, &o)
            .to_string(),
        "-NaN6"
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(
        c.cauchy_cdf(&o, &o, &"sNaN3".parse::<Decimal>()?)
            .to_string(),
        "NaN3"
    );
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    let mut exact = Context::UNLIMITED;
    assert!(exact.cauchy_pdf(&o, &z, &o).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut wide = Context::new(513)?;
    assert_eq!(wide.cauchy_pdf(&o, &z, &o).precision(), 513);
    let tiny: Decimal = "1e-16385".parse()?;
    assert_eq!(c.cauchy_isf(&tiny, &z, &o).adjusted(), 16384);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    let mut narrow = Context::new(4)?.with_exponents(-2, 2)?;
    let x: Decimal = "1e-100".parse()?;
    assert_eq!(narrow.cauchy_inv(&x, &z, &o), Decimal::NEG_INFINITY);
    assert!(narrow.clear_status().contains(Status::OVERFLOW));
    assert_eq!(narrow.cauchy_pdf(&o, &z, &x), z);
    assert!(narrow.status().contains(Status::UNDERFLOW));
    Ok(())
}

#[test]
fn translation_and_all_density_roundings() -> Test {
    let mut exact = Context::UNLIMITED;
    let mu: Decimal = "1e500".parse()?;
    let x = exact.add(&mu, &Decimal::ONE);
    let scale = Decimal::from(2);
    let mut c = Context::new(32)?;
    assert_eq!(
        c.cauchy_cdf(&x, &mu, &scale),
        c.cauchy_cdf(&Decimal::ONE, &Decimal::ZERO, &scale)
    );
    assert_eq!(
        c.cauchy_pdf(&x, &mu, &scale),
        c.cauchy_pdf(&Decimal::ONE, &Decimal::ZERO, &scale)
    );
    let row = include_str!("cauchy_distribution.txt")
        .lines()
        .next()
        .unwrap();
    let reference: Decimal = row.split_whitespace().nth(3).unwrap().parse()?;
    for mode in [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::HalfCeiling,
        Rounding::HalfFloor,
        Rounding::Up,
        Rounding::Down,
        Rounding::Ceiling,
        Rounding::Floor,
        Rounding::ZeroFiveUp,
    ] {
        let mut c = Context::new(80)?.with_rounding(mode);
        let mut expected = c;
        assert_eq!(
            c.cauchy_pdf(&Decimal::ZERO, &Decimal::ZERO, &Decimal::ONE),
            expected.round(&reference)
        );
        assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
    }
    Ok(())
}

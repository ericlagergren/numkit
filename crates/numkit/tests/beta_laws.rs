//! Direct probability tails and inverse probabilities for beta-derived laws.
#![cfg(feature = "special")]

use numkit::{Context, Decimal as D, Rounding, Status};
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn high_precision_reference_values() -> Test {
    for row in include_str!("beta_laws.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let law = fields.next().unwrap();
        let [x, d, e, pdf, p, q] = [(); 6].map(|_| fields.next().unwrap().parse::<D>().unwrap());
        let mut cx = Context::new(22)?;
        let mut rounded = cx;
        let results = match law {
            "beta" => [
                cx.beta_pdf(&x, &d, &e),
                cx.beta_cdf(&x, &d, &e),
                cx.beta_sf(&x, &d, &e),
                cx.beta_inv(&p, &d, &e),
                cx.beta_isf(&q, &d, &e),
            ],
            "t" => [
                cx.student_t_pdf(&x, &d),
                cx.student_t_cdf(&x, &d),
                cx.student_t_sf(&x, &d),
                cx.student_t_inv(&p, &d),
                cx.student_t_isf(&q, &d),
            ],
            "f" => [
                cx.f_pdf(&x, &d, &e),
                cx.f_cdf(&x, &d, &e),
                cx.f_sf(&x, &d, &e),
                cx.f_inv(&p, &d, &e),
                cx.f_isf(&q, &d, &e),
            ],
            _ => return Err("malformed row".into()),
        };
        for (i, (actual, reference)) in results.into_iter().zip([&pdf, &p, &q, &x, &x]).enumerate()
        {
            assert_eq!(
                actual,
                rounded.round(reference),
                "{law} #{i} {x} {d} {e} {:?}",
                cx.status()
            );
        }
    }
    Ok(())
}

#[test]
fn outside_support_and_density_limits() -> Test {
    let mut c = Context::new(30)?;
    let h = D::new(5, 1);
    let t = D::from(2);
    assert_eq!(c.beta_pdf(&D::ONE, &t, &D::ONE), t);
    assert_eq!(c.beta_pdf(&D::ZERO, &D::ONE, &t), t);
    assert_eq!(c.beta_pdf(&D::ZERO, &t, &t), D::ZERO);
    assert_eq!(c.beta_sf(&-D::ONE, &h, &h), D::ONE);
    assert_eq!(c.beta_cdf(&t, &h, &h), D::ONE);
    assert_eq!(c.f_pdf(&D::ZERO, &t, &h), D::ONE);
    assert_eq!(c.f_pdf(&-D::ONE, &h, &h), D::ZERO);
    assert_eq!(c.f_cdf(&D::INFINITY, &h, &h), D::ONE);
    assert_eq!(c.student_t_pdf(&-D::INFINITY, &h), D::ZERO);
    assert_eq!(c.student_t_sf(&-D::INFINITY, &h), D::ONE);
    assert_eq!(c.student_t_inv(&h, &h), D::ZERO);
    assert_eq!(c.student_t_isf(&h, &h), D::ZERO);
    assert_eq!(c.f_inv(&D::ZERO, &t, &h), D::ZERO);
    assert_eq!(c.f_isf(&D::ONE, &t, &h), D::ZERO);
    assert!(c.status().is_empty());
    assert_eq!(c.beta_pdf(&D::ONE, &t, &h), D::INFINITY);
    assert_eq!(c.f_pdf(&D::ZERO, &h, &t), D::INFINITY);
    assert_eq!(c.student_t_inv(&D::ZERO, &t), -D::INFINITY);
    assert_eq!(c.student_t_isf(&D::ZERO, &t), D::INFINITY);
    assert_eq!(c.f_isf(&D::ZERO, &h, &h), D::INFINITY);
    assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
    Ok(())
}

#[test]
fn exact_medians_and_support_before_probability_work() {
    let mut c = Context::UNLIMITED;
    let half = D::new(5, 1);
    let degrees = D::new(15, 1);
    assert_eq!(c.f_cdf(&D::ONE, &degrees, &degrees), half);
    assert_eq!(c.f_sf(&D::ONE, &degrees, &degrees), half);
    assert_eq!(c.f_inv(&half, &degrees, &degrees), D::ONE);
    assert_eq!(c.f_isf(&half, &degrees, &degrees), D::ONE);
    assert_eq!(c.student_t_cdf(&-D::ZERO, &degrees), half);
    assert_eq!(c.student_t_sf(&D::ZERO, &degrees), half);
    assert_eq!(c.student_t_inv(&half, &degrees), D::ZERO);
    assert_eq!(c.student_t_isf(&half, &degrees), D::ZERO);
    for (x, p, q) in [
        (D::NEG_INFINITY, D::ZERO, D::ONE),
        (D::INFINITY, D::ONE, D::ZERO),
    ] {
        assert_eq!(c.student_t_cdf(&x, &degrees), p);
        assert_eq!(c.student_t_sf(&x, &degrees), q);
        assert_eq!(c.beta_cdf(&x, &degrees, &degrees), p);
        assert_eq!(c.beta_sf(&x, &degrees, &degrees), q);
    }
    let quarter = D::new(25, 2);
    assert_eq!(c.beta_pdf(&quarter, &D::ONE, &D::ONE), D::ONE);
    assert_eq!(c.beta_cdf(&quarter, &D::ONE, &D::ONE), quarter);
    assert_eq!(c.beta_sf(&quarter, &D::ONE, &D::ONE), D::new(75, 2));
    assert_eq!(c.status(), Status::EMPTY);

    // These general values need finite working precision. An exhausted
    // call adds the limit flag without disturbing an existing condition.
    c.raise(Status::CLAMPED);
    assert!(c.student_t_cdf(&D::ONE, &degrees).is_nan());
    assert_eq!(
        c.clear_status(),
        Status::CLAMPED | Status::INSUFFICIENT_STORAGE
    );
}

#[test]
fn cancellation_in_terminating_densities() -> Test {
    let (half, two, six) = (D::new(5, 1), D::from(2), D::from(6));
    let (left, right) = (D::new(9, 2), D::new(91, 2));
    for p in [3, 6] {
        for mode in [
            Rounding::Ceiling,
            Rounding::Floor,
            Rounding::Down,
            Rounding::Up,
            Rounding::ZeroFiveUp,
            Rounding::HalfEven,
            Rounding::HalfDown,
            Rounding::HalfUp,
            Rounding::HalfFloor,
            Rounding::HalfCeiling,
        ] {
            let mut cx = Context::new(p)?.with_rounding(mode);
            let mut reference = cx;
            // B(1/2,2) = 4/3. The factor sqrt(.09) = .3 cancels in the quotient.
            let beta = reference.round(&D::new(2275, 3));
            assert_eq!(cx.beta_pdf(&left, &half, &two), beta, "{p} {mode:?}");
            assert_eq!(cx.clear_status(), reference.status());
            assert_eq!(cx.beta_pdf(&right, &two, &half), beta, "{p} {mode:?}");
            assert_eq!(cx.clear_status(), reference.clear_status());
            // With d=6 and x=1/2, sqrt(d+x²)=2.5 is exact.
            let student = reference.round(&D::new(331776, 6));
            assert_eq!(cx.student_t_pdf(&half, &six), student, "{p} {mode:?}");
            assert_eq!(cx.status(), reference.status());
        }
    }
    Ok(())
}

#[test]
fn terminating_density_with_one_large_shape() -> Test {
    // B(n,1) = 1/n. At 0.1 the density n*x^(n-1) fits exactly even
    // though a product with n factors would be unsuitable here.
    let n = D::from(100_001);
    let expected = D::new(100_001, 100_000);
    let mut cx = Context::new(8)?.with_rounding(Rounding::Floor);
    assert_eq!(cx.beta_pdf(&D::new(1, 1), &n, &D::ONE), expected);
    assert_eq!(cx.beta_pdf(&D::new(9, 1), &D::ONE, &n), expected);
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn direct_small_tails_and_near_median_inverse() -> Test {
    let mut c = Context::new(18)?;
    let t = D::from(2);
    let z: D = "1e-80".parse()?;
    let x: D = "1e80".parse()?;
    assert_eq!(c.f_cdf(&x, &t, &t), D::ONE);
    assert_eq!(c.f_sf(&x, &t, &t), z);
    assert_eq!(c.f_isf(&z, &t, &t), x);
    let near: D = "0.500000000000000000000000000000000000000000000000000000000001".parse()?;
    let pos = c.student_t_inv(&near, &t);
    assert!(pos > D::ZERO);
    assert_eq!(pos, -c.student_t_isf(&near, &t));
    let mut floor = Context::new(10)?.with_rounding(Rounding::Floor);
    assert_eq!(floor.f_cdf(&x, &t, &t), D::new(9999999999, 10));
    Ok(())
}

#[test]
fn bad_inputs_and_work_limits() -> Test {
    let mut c = Context::new(20)?;
    assert!(c.beta_cdf(&D::ZERO, &D::ZERO, &D::ONE).is_nan());
    assert!(c.f_isf(&D::ONE, &D::INFINITY, &D::ONE).is_nan());
    assert!(c.student_t_inv(&-D::ONE, &D::ONE).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.student_t_cdf(&D::NAN, &D::ONE).is_nan());
    assert!(c.status().is_empty());
    let mut wide = Context::new(97)?;
    // At one the F(1,1) density is 1/(2π).
    let mut reference = Context::new(120)?;
    let pi = reference.pi();
    let value = reference.div(&D::new(5, 1), &pi);
    assert_eq!(
        wide.f_pdf(&D::ONE, &D::ONE, &D::ONE),
        Context::new(97)?.round(&value)
    );
    assert_eq!(wide.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn nearest_inverse_at_a_representable_grid_point() -> Test {
    // This 100-digit tail encodes a root extremely close to 0.825.
    // A nearest decision needs separation from a midpoint only.
    let row = include_str!("beta_laws.txt").lines().nth(1).unwrap();
    let mut fields = row.split_ascii_whitespace().skip(1);
    let [x, a, b, _, p, q] = [(); 6].map(|_| fields.next().unwrap().parse::<D>().unwrap());
    for mode in [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::HalfFloor,
        Rounding::HalfCeiling,
    ] {
        let mut cx = Context::new(22)?.with_rounding(mode);
        assert_eq!(cx.regularized_beta_inv(&p, &a, &b), x);
        assert_eq!(cx.regularized_beta_complement_inv(&q, &a, &b), x);
    }
    Ok(())
}

#[test]
fn terminating_probabilities() -> Test {
    // sqrt(4 + 1.5^2) = 2.5, so the tail is exactly 0.104. The F upper
    // tail is a polynomial in 0.6 because 27/(8*6 + 27) = 0.6^2.
    let d = |s: &str| s.parse::<D>();
    let (t, four) = (d("1.5")?, D::from(4));
    let (x, m, n) = (D::from(6), D::from(8), D::from(27));
    let tail = d("0.000186574663138630802579688259584")?;
    for p in [3, 10, 16, 34] {
        for mode in [Rounding::HalfEven, Rounding::HalfUp, Rounding::HalfDown] {
            let mut cx = Context::new(p)?.with_rounding(mode);
            assert_eq!(cx.student_t_sf(&t, &four), D::new(104, 3));
            assert_eq!(cx.student_t_cdf(&t, &four), D::new(896, 3));
            assert_eq!(cx.student_t_sf(&-&t, &four), D::new(896, 3));
            let mut rounded = Context::new(p)?.with_rounding(mode);
            assert_eq!(cx.f_sf(&x, &m, &n), rounded.round(&tail), "{p} {mode:?}");
            assert_eq!(cx.f_cdf(&x, &m, &n), rounded.sub(&D::ONE, &tail));
        }
    }
    Ok(())
}

#[test]
fn directed_fisher_two_tails() -> Test {
    let two = D::from(2);
    let mut cx = Context::new(8)?;
    for k in [80, 400_000] {
        let x = D::new(1, k);
        let reciprocal = D::new(1, -k);
        cx.rounding = Rounding::Floor;
        assert_eq!(cx.f_cdf(&x, &two, &two), cx.next_minus(&x));
        assert_eq!(cx.f_sf(&reciprocal, &two, &two), cx.next_minus(&x));
        assert_eq!(cx.f_pdf(&x, &two, &two), cx.next_minus(&D::ONE));
        assert_eq!(cx.f_isf(&x, &two, &two), cx.next_minus(&reciprocal));
        cx.rounding = Rounding::Ceiling;
        assert_eq!(cx.f_inv(&x, &two, &two), cx.next_plus(&x));
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    Ok(())
}

#[test]
fn beta_integer_shape_boundary() -> Test {
    // Integrating 63*64*x^62*(1-x) gives x^63*(64-63*x).
    // At x = 1/2 the lower tail is 65/2^64. Reflection swaps the tails.
    let (a, b) = (D::from(63), D::from(2));
    let half = D::new(5, 1);
    let mut exact = Context::UNLIMITED;
    let p = exact.div(&D::from(65), &D::from(1u128 << 64));
    let q = exact.sub(&D::ONE, &p);
    assert_eq!(exact.beta_cdf(&half, &a, &b), p);
    assert_eq!(exact.beta_sf(&half, &a, &b), q);
    assert_eq!(exact.beta_cdf(&half, &b, &a), q);
    assert_eq!(exact.beta_sf(&half, &b, &a), p);
    assert!(exact.status().is_empty());

    // Degree 65 gives (65+1)/2^65 on both reflected tails.
    let next = D::from(64);
    let expected = exact.div(&D::from(66), &D::from(1u128 << 65));
    assert_eq!(exact.beta_cdf(&half, &next, &b), expected);
    assert_eq!(exact.beta_sf(&half, &b, &next), expected);
    assert!(exact.status().is_empty());

    let mut cx = Context::new(16)?;
    assert_eq!(cx.beta_inv(&p, &a, &b), half);
    assert_eq!(cx.beta_isf(&q, &a, &b), half);
    assert_eq!(cx.beta_inv(&q, &b, &a), half);
    assert_eq!(cx.beta_isf(&p, &b, &a), half);
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn reciprocal_fisher_quantiles_with_a_tail_rounded_to_one() -> Test {
    // F(128, 2) has CDF (64*x/(1+64*x))^64. At x = 1/64 it is
    // exactly 2^-64, also the survival probability of F(2, 128) at 64.
    let (d, e) = (D::from(128), D::from(2));
    let (x, y) = (D::new(15625, 6), D::from(64));
    let mut exact = Context::UNLIMITED;
    let p = exact.div(&D::ONE, &D::from(1u128 << 64));
    let q = exact.sub(&D::ONE, &p);
    let mut wide = Context::new(96)?;
    assert_eq!(wide.f_cdf(&x, &d, &e), p);
    assert_eq!(wide.f_sf(&x, &d, &e), q);
    assert_eq!(wide.f_cdf(&y, &e, &d), q);
    assert_eq!(wide.f_sf(&y, &e, &d), p);

    // Use the exact probabilities for inversion, even when q rounds to one.
    let mut cx = Context::new(16)?;
    let small = D::new(5421010862427522, 35);
    assert_eq!(cx.f_cdf(&x, &d, &e), small);
    assert_eq!(cx.f_sf(&x, &d, &e), D::ONE);
    assert_eq!(cx.f_cdf(&y, &e, &d), D::ONE);
    assert_eq!(cx.f_sf(&y, &e, &d), small);
    assert_eq!(cx.f_inv(&p, &d, &e), x);
    assert_eq!(cx.f_isf(&q, &d, &e), x);
    assert_eq!(cx.f_inv(&q, &e, &d), y);
    assert_eq!(cx.f_isf(&p, &e, &d), y);
    Ok(())
}

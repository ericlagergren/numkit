//! Compare derivative recurrences with two exact logarithmic expansions.
use numkit::Context;

use super::{Ball, D, P, RealError, Test, Z, check, check_value, corners, g, point, power, rect};

fn rotate(c: &Z) -> Z {
    Z::new(c.im.clone(), -c.re.clone())
}

#[test]
fn independent_log_prefixes_and_mobius_endpoints() -> Test {
    // W = c + az² with c = (1+2i)/5 and a = (1−i)/5.
    // (1+W)/(1−W) equals 1+i at zero and 2+i at one.
    let data = include_str!("../complex_log.txt");
    let c = g(1, 2).checked_div(&g(5, 0))?;
    let a = g(1, -1).checked_div(&g(5, 0))?;
    let plus = a.checked_div(&(g(1, 0) + &c))?;
    let minus = a.checked_div(&(g(1, 0) - &c))?;
    let coefficients = [
        rect("0.205", "0.005", "-0.195", "0.005")?,
        point(0, 0)?,
        rect("0.195", "0.005", "0.405", "0.005")?,
    ];
    let domain = rect("0.75", "0.25", "0", "0.1")?;
    let point = point(1, 0)?;
    for circular in [false, true] {
        let (p, rotation) = if circular {
            (P::new(&coefficients.each_ref().map(rotate))?, g(0, -1))
        } else {
            (P::new(&coefficients)?, g(1, 0))
        };
        for (n, digits) in [(0, 1), (1, 18), (5, 1), (12, 24)] {
            let (prefix, bound) = if circular {
                p.truncated_atan_on(n, &domain, digits)?
            } else {
                p.truncated_atanh_on(n, &domain, digits)?
            };
            let formal = if circular {
                p.atan_series_at(n, digits)?
            } else {
                p.atanh_series_at(n, digits)?
            };
            assert_eq!(prefix, formal);
            let squared = bound.to_rational()?.checked_powi(2)?;
            let pad = Ball::new(D::ZERO, bound)?;
            let error = Z::new(pad.clone(), pad);
            let image = prefix
                .evaluate_at(&point, digits)?
                .add_with(&error, &mut Context::new(digits)?)?;
            let mut sum = g(0, 0);
            for i in 1..=n {
                let term = if i % 2 == 0 {
                    let k = i / 2;
                    let sign = if k % 2 == 0 { -1 } else { 1 };
                    let diff = power(&plus, k) * g(sign, 0) + power(&minus, k);
                    (&rotation * diff).checked_div(&g(i as i128, 0))?
                } else {
                    g(0, 0)
                };
                check(&prefix, i, &term)?;
                sum += term;
            }
            for origin in corners(data, (1, 1), 0)? {
                let initial = (&rotation * origin).checked_div(&g(2, 0))?;
                check(&prefix, 0, &initial)?;
                for endpoint in corners(data, (2, 1), 0)? {
                    let target = (&rotation * endpoint).checked_div(&g(2, 0))?;
                    check_value(&image, &target)?;
                    assert!((target - &initial - &sum).norm_sqr() <= squared);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn tiny_components_and_quadratic_terms_survive_shift_cancellation() -> Test {
    let c = rect("1e-500", "0", "0", "0")?;
    let one = point(1, 0)?;
    let w = P::new(&[one.clone(), c.clone()])?;
    let z = P::new(&[rotate(&one), rotate(&c)])?;
    let t = w.atanh_series_at(2, 16)?;
    let u = z.atan_series_at(2, 16)?;
    // The exact quadratic term of atanh(x+z) is x/(1−x²)².
    for n in [0, 2] {
        let real = &t.coefficients().iter().nth_back(n).unwrap().re;
        let imag = &u.coefficients().iter().nth_back(n).unwrap().im;
        assert!(real.contains(&D::new(1, 500)) && imag.contains(&D::new(-1, 500)));
        assert!(*real.radius() < D::new(1, 514) && *imag.radius() < D::new(1, 514));
    }
    // Directly subtracting shifted log prefixes loses the entire scale
    // of both these terms, even with the same 24 guard digits.
    let one = P::new(&[one])?;
    let plus = one.add_at(&w, 40)?.ln_series_at(2, 40)?;
    let minus = one.sub_at(&w, 40)?.ln_series_at(2, 40)?;
    let difference = plus.sub_at(&minus, 40)?;
    for n in [0, 2] {
        let raw = &difference.coefficients().iter().nth_back(n).unwrap().re;
        assert!(*raw.radius() > D::new(1, 100));
    }
    Ok(())
}

#[test]
fn each_shift_excludes_zero_when_a_squared_box_cannot() -> Test {
    let one = point(1, 0)?;
    let c = rect("0", "2", "1", "0")?;
    let mut cx = Context::new(32)?;
    assert!(
        one.sub_with(&c.mul_with(&c, &mut cx)?, &mut cx)?
            .contains_zero()
    );
    let w = P::new(&[one, c])?;
    let t = w.atanh_series_at(3, 20)?;
    // At W₀ = i, the derivative equals 1/2.
    check(&t, 1, &g(1, 0).checked_div(&g(2, 0))?)?;
    Ok(())
}

#[test]
fn both_closed_cuts_and_rounding_contacts() -> Test {
    let zero = point(0, 0)?;
    for c in [
        point(1, 0)?,
        point(-1, 0)?,
        point(2, 0)?,
        point(-2, 0)?,
        rect("1.5", "0.5", "0", "0")?,
    ] {
        let w = P::new(core::slice::from_ref(&c))?;
        let z = P::new(&[rotate(&c)])?;
        assert_eq!(w.atanh_series_at(0, 16), Err(RealError::Domain));
        assert_eq!(z.atan_series_at(0, 16), Err(RealError::Domain));
        assert_eq!(w.truncated_atanh_on(3, &zero, 16), Err(RealError::Domain));
        assert_eq!(z.truncated_atan_on(3, &zero, 16), Err(RealError::Domain));
    }
    // This nonsingleton stops 10^−80 short of one. Rounding the
    // shifted center at low precision makes it touch its own radius.
    let near = format!("0.4{}", "9".repeat(79));
    let safe = rect(&near, "0.5", "0", "0")?;
    for c in [
        rect("1", "0.1", "0", "0")?,
        rect("-2", "0", "-0.1", "0.1")?,
        safe.clone(),
    ] {
        let w = P::new(core::slice::from_ref(&c))?;
        let z = P::new(&[rotate(&c)])?;
        assert_eq!(w.atanh_series_at(1, 1), Err(RealError::Unresolved));
        assert_eq!(z.atan_series_at(1, 1), Err(RealError::Unresolved));
    }
    let w = P::new(&[safe])?;
    assert_eq!(w.truncated_atanh_on(1, &zero, 90)?.1, D::ZERO);
    Ok(())
}

#[test]
fn close_singleton_is_shifted_before_rounding() -> Test {
    let near = format!("-0.{}", "9".repeat(70));
    let p = P::new(&[rect("1e-70", "0", "0", "0")?, rect("0", "0", &near, "0")?])?;
    let domain = rect("0.03125", "0.125", "-0.125", "0.0625")?;
    for digits in [8, 16, 32] {
        let (t, b) = p.truncated_atan_on(2, &domain, digits)?;
        assert!(b > D::ZERO && b < D::new(1, 2));
        // d/dz atan(P(z)) at 0 is 1/(2−10^−70).
        let slope = &t.coefficients().iter().nth_back(1).unwrap().re;
        assert!(slope.contains(&D::new(5, 1)));
        assert!(*slope.radius() < D::new(1, 7));
    }
    Ok(())
}

#[test]
fn high_terms_and_disk_guards() -> Test {
    let one = point(1, 0)?;
    let zero = point(0, 0)?;
    let linear = P::new(&[one.clone(), zero.clone()])?;
    let mut terms = vec![zero.clone(); 65];
    terms[0] = rect("0.125", "0", "0", "0")?;
    let p = P::new(&terms)?;
    for model in [P::truncated_atan_on, P::truncated_atanh_on] {
        let (a, low) = model(&p, 63, &one, 20)?;
        let (b, high) = model(&p, 64, &one, 20)?;
        assert!(a.coefficients().is_empty());
        assert_eq!(b, p);
        // For z^64/8 the two log tails each give 1/7 and 1/112.
        assert!(low > D::new(142, 3) && low < D::new(143, 3));
        assert!(high > D::new(89, 4) && high < D::new(9, 3));
        assert_eq!(model(&linear, 4, &one, 16), Err(RealError::Unresolved));
        assert_eq!(
            model(&linear, 4, &point(0, -2)?, 16),
            Err(RealError::Unresolved)
        );
        assert_eq!(model(&linear, 4, &zero, 16)?.1, D::ZERO);
        let empty = P::new(&[])?;
        assert_eq!(model(&empty, 64, &zero, 4096)?, (empty, D::ZERO));
        for (n, digits) in [
            (65, 20),
            (usize::MAX, 1),
            (2, 0),
            (1, usize::MAX),
            (0, usize::MAX),
        ] {
            assert_eq!(model(&linear, n, &zero, digits), Err(RealError::Limit));
            assert_eq!(linear.atan_series_at(n, digits), Err(RealError::Limit));
            assert_eq!(linear.atanh_series_at(n, digits), Err(RealError::Limit));
        }
    }
    Ok(())
}

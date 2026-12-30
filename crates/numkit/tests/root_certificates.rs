//! Check exact disk components independently of simultaneous stopping rules.
#![cfg(feature = "alloc")]

use numkit::{
    Complex, ConversionError, Decimal as D, Polynomial, Rational as Q, RationalPolynomial as P,
    complex_roots::{Method, Report, RootCover, Stop},
};

type Test = Result<(), ConversionError>;
const METHODS: [Method; 2] = [Method::DurandKerner, Method::AberthEhrlich];

fn point(x: i128, y: i128) -> Complex<Q> {
    Complex::new(Q::from_integer(x), Q::from_integer(y))
}

fn poly<const N: usize>(coefficients: [i128; N]) -> P {
    P::new(coefficients.map(Q::from_integer))
}

fn report(roots: Vec<Complex<D>>) -> Report {
    Report {
        roots,
        residuals: vec![],
        sweeps: 0,
        last_step: None,
        stop: Stop::Limit,
    }
}

// Check that each known root occurs in a single component, and that
// every component has its predicted count including repeated roots.
fn verify(cover: &RootCover, roots: &[Complex<Q>]) {
    let mut indices = vec![false; roots.len()];
    let mut hits = vec![0; roots.len()];
    let mut previous = None;
    for group in cover.components() {
        assert!(previous.is_none_or(|i| i < group[0]));
        previous = Some(group[0]);
        assert!(group.windows(2).all(|pair| pair[0] < pair[1]));
        for &i in group {
            assert!(!indices[i]);
            indices[i] = true;
        }
        let mut count = 0;
        for (hit, z) in hits.iter_mut().zip(roots) {
            if group.iter().any(|&i| cover.disks()[i].contains(z)) {
                *hit += 1;
                count += 1;
            }
        }
        assert_eq!(count, group.len());
    }
    assert_eq!(cover.disks().len(), roots.len());
    assert!(indices.iter().all(|x| *x));
    assert!(hits.iter().all(|&n| n == 1));
}

#[test]
fn constants_linear_and_zero_corrections() -> Test {
    let empty = poly([3]).certify_root_estimates(&[])?;
    verify(&empty, &[]);
    assert_eq!(report(vec![]).certify(&Polynomial::new(&[D::ONE]))?, empty);
    // A single estimate may be arbitrarily poor. The radius is still zero.
    let linear = poly([-3, 1]).certify_root_estimates(&[point(8, -7)])?;
    let root = Complex::new(Q::new(1, 3)?, Q::ZERO);
    verify(&linear, core::slice::from_ref(&root));
    assert_eq!(linear.disks()[0].center(), &root);
    assert_eq!(linear.disks()[0].radius_sqr(), &Q::ZERO);

    let p = poly([1, -3, 2]);
    let roots = [point(1, 0), point(2, 0)];
    let exact = p.certify_root_estimates(&roots)?;
    verify(&exact, &roots);
    assert_eq!(exact.components(), &[vec![0], vec![1]]);
    assert!(exact.disks().iter().all(|d| *d.radius_sqr() == Q::ZERO));
    // Root 1 gives a zero correction but lies strictly inside disk 1.
    let nested = p.certify_root_estimates(&[point(1, 0), point(4, 0)])?;
    verify(&nested, &roots);
    assert_eq!(nested.components(), &[vec![0, 1]]);
    assert_eq!(nested.disks()[0].radius_sqr(), &Q::ZERO);
    assert_eq!(nested.disks()[1].center(), &roots[1]);
    assert_eq!(nested.disks()[1].radius_sqr(), &Q::from_integer(4));
    Ok(())
}

#[test]
fn individual_disk_can_be_empty_of_roots() -> Test {
    let roots = [point(0, 1), point(0, -1)];
    let estimates = [point(1, 0), point(2, 0)];
    let cover = poly([-7, 0, -7]).certify_root_estimates(&estimates)?;
    verify(&cover, &roots);
    assert_eq!(cover.components(), &[vec![0, 1]]);
    for z in roots {
        assert!(!cover.disks()[0].contains(&z));
        assert!(cover.disks()[1].contains(&z));
    }
    Ok(())
}

#[test]
fn exact_tangency_and_connectivity() -> Test {
    let zero = point(0, 0);
    let p = poly([1, 0, 0]);
    // Radii √2, centers ±(1+i). The closed disks touch only at zero.
    let cover = p.certify_root_estimates(&[point(-2, -2), point(2, 2)])?;
    assert_eq!(cover.components(), &[vec![0, 1]]);
    for d in cover.disks() {
        assert_eq!(d.radius_sqr(), &Q::from_integer(2));
        assert!(d.contains(&zero));
    }
    verify(&cover, &[zero.clone(), zero]);

    // For q=(x−1)(x−5)(x−9), P=q+q′ gives w=1 at each guess.
    // Disk 2 connects 0 and 1. A gap on either side breaks the chain.
    let estimates = [point(1, 0), point(9, 0), point(5, 0)];
    let p = poly([1, -12, 29, 14]);
    let chain = p.certify_root_estimates(&estimates)?;
    assert_eq!(chain.components(), &[vec![0, 1, 2]]);
    for (d, center) in chain.disks().iter().zip([0, 8, 4]) {
        assert_eq!(d.center(), &point(center, 0));
        assert_eq!(d.radius_sqr(), &Q::from_integer(4));
    }
    let q = poly([1, -15, 59, -45]);
    let eps = Q::from_integer(10).checked_powi(-80)?;
    for (scale, count) in [(Q::ONE - &eps, 3), (Q::ONE + eps, 1)] {
        let adjusted = &q + P::new([scale]) * q.derivative();
        assert_eq!(
            adjusted
                .certify_root_estimates(&estimates)?
                .components()
                .len(),
            count
        );
    }
    Ok(())
}

#[test]
fn reported_data_cannot_hide_the_actual_residual() -> Test {
    let c = [0, 1, -2, 1].map(D::from);
    let p = Polynomial::new(&c);
    let roots = [point(1, 0), point(1, 0)];
    let seeds = [D::new(999, 3), D::new(1001, 3)].map(|x| Complex::new(x, D::ZERO));
    for method in METHODS {
        let mut r = p.complex_roots(method, 4, &D::ZERO, 0, Some(&seeds))?;
        assert_eq!(r.stop, Stop::Zero);
        let cover = r.certify(&p)?;
        verify(&cover, &roots);
        for d in cover.disks() {
            assert_eq!(d.radius_sqr(), &Q::new(1, 4_000_000)?);
            assert!(d.contains(&roots[0]));
        }
        r.residuals = vec![Complex::new(D::NAN, D::INFINITY)];
        r.stop = Stop::Collision;
        assert_eq!(r.certify(&p)?, cover);
        // Supply a different polynomial with the estimates as exact roots.
        let other = [D::ONE, D::from(-2), D::new(999999, 6)];
        let changed = r.certify(&Polynomial::new(&other))?;
        assert_eq!(changed.components(), &[vec![0], vec![1]]);
        assert!(changed.disks().iter().all(|d| *d.radius_sqr() == Q::ZERO));
    }
    Ok(())
}

#[test]
fn simultaneous_cluster_progress() -> Test {
    for digits in [0, 4, 8, 12] {
        let b = if digits == 0 {
            D::ONE
        } else {
            D::ONE + D::new(1, digits)
        };
        let b2 = &b * &b;
        let c = [D::ONE, D::ZERO, D::ONE + &b2, D::ZERO, b2];
        let p = Polynomial::new(&c);
        let q = b.to_rational()?;
        let roots = [Q::ONE, -Q::ONE, -&q, q].map(|im| Complex::new(Q::ZERO, im));
        for method in METHODS {
            for limit in [0, 8, 16, 24, 32, 40, 52, 80] {
                let r = p.complex_roots(method, 64, &D::new(1, 45), limit, None)?;
                let cover = r.certify(&p)?;
                verify(&cover, &roots);
                let mut sizes = cover.components().iter().map(Vec::len).collect::<Vec<_>>();
                sizes.sort_unstable();
                eprintln!(
                    "{digits} {method:?} {limit} {} {:?} {sizes:?}",
                    r.sweeps, r.stop
                );
                if limit == 80 && digits == 0 {
                    assert_eq!(sizes, [2, 2]);
                } else if limit == 80 {
                    assert_eq!(sizes, [1, 1, 1, 1]);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn rational_budgets_and_validation() -> Test {
    use ConversionError::Invalid;
    let a = point(1, 0);
    assert_eq!(P::ZERO.certify_root_estimates(&[]), Err(Invalid));
    assert_eq!(
        poly([1]).certify_root_estimates(core::slice::from_ref(&a)),
        Err(Invalid)
    );
    assert_eq!(poly([1, 0]).certify_root_estimates(&[]), Err(Invalid));
    assert_eq!(
        poly([1, 0, 1]).certify_root_estimates(&[a.clone(), a]),
        Err(Invalid)
    );
    // Degree above 16 now validates count match rather than rejecting on degree.
    assert_eq!(
        P::new(vec![Q::ONE; 18]).certify_root_estimates(&[]),
        Err(Invalid)
    );
    // Combined LCD well above 1,024 bits now certifies cleanly.
    let lead = Q::from_integer(2).checked_powi(-600)?;
    let b = Q::from_integer(3).checked_powi(-320)?;
    let p = P::new([lead.clone(), Q::ONE]);
    let expected = [Complex::new(
        -Q::from_integer(2).checked_powi(600)?,
        Q::ZERO,
    )];
    verify(
        &p.certify_root_estimates(&[Complex::new(b, Q::ZERO)])?,
        &expected,
    );
    verify(
        &p.certify_root_estimates(&[Complex::new(lead, Q::ZERO)])?,
        &expected,
    );
    // Individual rational components above 1,024 bits now certify cleanly.
    let p = poly([1, 0]);
    for n in [-1024, 1024, -1500, 1500] {
        let value = Q::from_integer(2).checked_powi(n)?;
        verify(
            &p.certify_root_estimates(&[Complex::new(Q::ZERO, value)])?,
            &[point(0, 0)],
        );
    }
    let limit = Q::from_integer(2).checked_powi(1023)?;
    verify(
        &p.certify_root_estimates(&[Complex::new(limit, Q::ZERO)])?,
        &[point(0, 0)],
    );
    Ok(())
}

#[test]
fn decimal_preflight_and_signed_zero() -> Test {
    use ConversionError::{Invalid, NonFinite, Range};
    let c = [D::ONE, D::ZERO];
    let p = Polynomial::new(&c);
    assert_eq!(report(vec![]).certify(&p), Err(Invalid));
    assert_eq!(
        report(vec![]).certify(&Polynomial::new(&[D::ZERO])),
        Err(Invalid)
    );
    let solve = |x| report(vec![Complex::new(x, D::ZERO)]).certify(&p);
    let z = D::from_parts(true, 0u8.into(), -100_000_000)?;
    assert_eq!(solve(z.clone())?, solve(D::ZERO)?);
    let both = report(vec![
        Complex::new(z, D::ZERO),
        Complex::new(D::ZERO, D::ZERO),
    ]);
    assert_eq!(
        both.certify(&Polynomial::new(&[D::ONE, D::ZERO, D::ZERO])),
        Err(Invalid)
    );
    for bad in [D::NAN, D::INFINITY] {
        assert_eq!(solve(bad.clone()), Err(NonFinite));
        assert_eq!(
            report(vec![Complex::new(D::ONE, D::ZERO)]).certify(&Polynomial::new(&[bad, D::ZERO])),
            Err(NonFinite)
        );
    }
    let trailing = D::from_parts(false, numkit::BigUint::from(10u8).pow(308), -308)?;
    for value in [
        D::new(1, 308),
        D::new(1, -307),
        D::new(1, 309),
        D::new(1, -308),
        trailing,
    ] {
        verify(&solve(value)?, &[point(0, 0)]);
    }
    let huge = D::from_parts(false, 1u8.into(), 900_000_000_000_000_000)?;
    assert_eq!(solve(huge), Err(Range));
    Ok(())
}

#[test]
fn degree_above_16_and_wide_decimal_certificates() -> Test {
    // Degree 20 polynomial P(z) = (z - 1)(z - 2)...(z - 20).
    let mut p = poly([1]);
    let mut roots = Vec::with_capacity(20);
    for k in 1..=20 {
        p = &p * &poly([1, -k]);
        roots.push(point(k, 0));
    }
    let exact_cover = p.certify_root_estimates(&roots)?;
    verify(&exact_cover, &roots);
    assert_eq!(exact_cover.components().len(), 20);
    assert!(
        exact_cover
            .disks()
            .iter()
            .all(|d| *d.radius_sqr() == Q::ZERO)
    );

    // Certify perturbed estimates isolating all 20 simple roots.
    let eps = Q::from_integer(10).checked_powi(-20)?;
    let perturbed: Vec<_> = roots
        .iter()
        .map(|z| Complex::new(&z.re + &eps, Q::ZERO))
        .collect();
    let perturbed_cover = p.certify_root_estimates(&perturbed)?;
    verify(&perturbed_cover, &roots);
    assert_eq!(perturbed_cover.components().len(), 20);

    // Same degree 20 polynomial certified via Report::certify on decimals.
    let dec_coeffs: Vec<D> = p
        .coefficients()
        .iter()
        .map(|q| q.to_decimal_exact().map_err(|_| ConversionError::Range))
        .collect::<Result<Vec<_>, _>>()?;
    let dec_roots: Vec<Complex<D>> = (1..=20)
        .map(|k| Complex::new(D::from(k) + D::new(1, 20), D::ZERO))
        .collect();
    let dec_cover = report(dec_roots).certify(&Polynomial::new(&dec_coeffs))?;
    verify(&dec_cover, &roots);
    assert_eq!(dec_cover.components().len(), 20);

    // Decimal inputs with > 308 coefficient digits and |exponent| > 308.
    let long_digits = numkit::BigUint::from(10u8).pow(350) + numkit::BigUint::from(7u8);
    let wide_dec = D::from_parts(false, long_digits, -350)?;
    for value in [wide_dec, D::new(1, 400), D::new(1, -400)] {
        let q = value.to_rational()?;
        let coeffs = [D::ONE, -value.clone()];
        let cover =
            report(vec![Complex::new(value, D::ZERO)]).certify(&Polynomial::new(&coeffs))?;
        verify(&cover, &[Complex::new(q, Q::ZERO)]);
        assert_eq!(*cover.disks()[0].radius_sqr(), Q::ZERO);
    }
    Ok(())
}

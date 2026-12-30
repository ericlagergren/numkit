//! Comparisons for simultaneous complex root estimates.
#![cfg(feature = "alloc")]
use numkit::{
    Complex, Context, ConversionError, Decimal as D, Polynomial,
    complex_roots::{Method, Report, Stop},
};

type Z = Complex<D>;
type Test = Result<(), Box<dyn std::error::Error>>;
const METHODS: [Method; 2] = [Method::DurandKerner, Method::AberthEhrlich];

fn real(x: i32) -> Z {
    Z::new(D::from(x), D::ZERO)
}

fn compare(report: &Report, expected: &[Z], tol: &D) {
    assert!(
        matches!(report.stop, Stop::Zero | Stop::Tolerance),
        "{report:?}"
    );
    assert_eq!(report.roots.len(), expected.len());
    assert_eq!(report.residuals.len(), expected.len());
    for target in expected {
        let count = report
            .roots
            .iter()
            .filter(|z| (&z.re - &target.re).abs() < *tol && (&z.im - &target.im).abs() < *tol)
            .count();
        assert_eq!(count, 1, "{target:?} {report:?}");
    }
}

#[test]
fn scaled_cubic() -> Test {
    let u: D = "0.8660254037844386467637231707529361834714026269051903140279034897".parse()?;
    let expected = [
        real(1),
        Z::new(D::new(-5, 1), u.clone()),
        Z::new(D::new(-5, 1), -u),
    ];
    let c = [0, -3, 0, 0, 3].map(D::from);
    let p = Polynomial::new(&c);
    for method in METHODS {
        let result = p.complex_roots(method, 60, &D::new(1, 45), 80, None)?;
        compare(&result, &expected, &D::new(1, 48));
        let mut cx = Context::new(90)?;
        for z in &result.roots {
            let cube = z.mul_with(z, &mut cx)?.mul_with(z, &mut cx)?;
            assert!(cube.sub_with(&real(1), &mut cx)?.abs_with(&mut cx)? < D::new(1, 48));
        }
    }
    Ok(())
}

#[test]
fn clustered_pairs() -> Test {
    // (z²+1)(z²+b²) with a gap of 10^-8 inside each conjugate pair.
    let b = D::new(100000001, 8);
    let b2 = &b * &b;
    let c = [D::ONE, D::ZERO, D::ONE + &b2, D::ZERO, b2];
    let expected = [D::ONE, -D::ONE, b.clone(), -b].map(|im| Z::new(D::ZERO, im));
    for method in METHODS {
        let r = Polynomial::new(&c).complex_roots(method, 64, &D::new(1, 45), 150, None)?;
        eprintln!(
            "{method:?} stopped with {:?} after {} sweeps",
            r.stop, r.sweeps
        );
        compare(&r, &expected, &D::new(1, 50));
        let mut cx = Context::new(96)?;
        for z in &r.roots {
            let z2 = z.mul_with(z, &mut cx)?;
            let v = z2.add_with(&real(1), &mut cx)?.mul_with(
                &z2.add_with(&Z::new(D::new(10000000200000001, 16), D::ZERO), &mut cx)?,
                &mut cx,
            )?;
            assert!(v.abs_with(&mut cx)? < D::new(1, 58));
        }
    }
    Ok(())
}

#[test]
fn budgets_seed_order_and_residuals() -> Test {
    let c = [1, 0, -2].map(D::from);
    let p = Polynomial::new(&c);
    let seeds = [real(2), real(-1)];
    for method in METHODS {
        let r = p.complex_roots(method, 24, &D::ZERO, 0, Some(&seeds))?;
        assert_eq!(r.stop, Stop::Limit);
        assert_eq!(r.roots, seeds);
        assert_eq!(r.residuals, [real(2), real(-1)]);
        assert_eq!(r.last_step, None);
        let r = p.complex_roots(method, 24, &D::ZERO, 1, Some(&seeds))?;
        assert_eq!(r.sweeps, 1);
        assert_eq!(r.stop, Stop::Limit);
        let mut cx = Context::new(24)?;
        for (z, y) in r.roots.iter().zip(&r.residuals) {
            let v = z.mul_with(z, &mut cx)?.sub_with(&real(2), &mut cx)?;
            assert_eq!(&v, y);
        }
        let reversed = [real(-1), real(2)];
        let back = p.complex_roots(method, 24, &D::ZERO, 1, Some(&reversed))?;
        assert!(back.roots.iter().rev().eq(r.roots.iter()));
        let stop = p.complex_roots(method, 24, &D::ONE, 1, Some(&seeds))?;
        assert_eq!(stop.stop, Stop::Tolerance);
    }
    Ok(())
}

#[test]
fn breakdown_retains_complete_sweep() -> Test {
    // The two Durand–Kerner updates both land on zero.
    let seeds = [real(-1), real(1)];
    let c = [1, 0, 1].map(D::from);
    let r =
        Polynomial::new(&c).complex_roots(Method::DurandKerner, 12, &D::ZERO, 5, Some(&seeds))?;
    assert_eq!(r.stop, Stop::Collision);
    assert_eq!(r.sweeps, 0);
    assert_eq!(r.roots, seeds);
    // The second Aberth denominator is 2 - (-2)/(-1) = 0.
    let c = [1, 0, -3].map(D::from);
    let seeds = [real(2), real(1)];
    let r =
        Polynomial::new(&c).complex_roots(Method::AberthEhrlich, 32, &D::ZERO, 10, Some(&seeds))?;
    assert_eq!(r.stop, Stop::Singular);
    assert_eq!(r.sweeps, 0);
    assert_eq!(r.roots, seeds);
    assert_eq!(r.residuals, [real(1), real(-2)]);
    // Two identical exact zeros fail the distinctness requirement.
    let c = [1, 0, -1].map(D::from);
    let r = Polynomial::new(&c).complex_roots(
        Method::AberthEhrlich,
        8,
        &D::ZERO,
        10,
        Some(&[real(1), real(1)]),
    )?;
    assert_eq!(r.stop, Stop::Collision);
    // At one digit the exact Newton correction 0.01 cannot change 1.
    let c = [D::ONE, D::new(-101, 2)];
    let r = Polynomial::new(&c).complex_roots(
        Method::DurandKerner,
        1,
        &D::ZERO,
        10,
        Some(&[real(1)]),
    )?;
    assert_eq!(r.stop, Stop::Resolution);
    assert_eq!(r.last_step, Some(D::new(1, 2)));
    Ok(())
}

#[test]
fn invalid_and_degenerate() -> Test {
    use ConversionError::{Invalid, NonFinite, Range};
    let method = Method::AberthEhrlich;
    let solve = |c: &[D]| Polynomial::new(c).complex_roots(method, 20, &D::ZERO, 5, None);
    assert_eq!(solve(&[]), Err(Invalid));
    assert_eq!(solve(&[D::ZERO]), Err(Invalid));
    assert_eq!(solve(&[D::NAN]), Err(NonFinite));
    assert!(solve(&[D::ONE])?.roots.is_empty());
    let c = [D::ONE, D::ONE];
    let p = Polynomial::new(&c);
    assert_eq!(
        p.complex_roots(method, 20, &D::ZERO, 5, Some(&[])),
        Err(Invalid)
    );
    assert_eq!(
        p.complex_roots(
            method,
            20,
            &D::ZERO,
            5,
            Some(&[Z::new(D::ZERO, D::INFINITY)])
        ),
        Err(NonFinite)
    );
    assert_eq!(p.complex_roots(method, 0, &D::ZERO, 5, None), Err(Range));
    assert_eq!(
        p.complex_roots(method, Context::MAX_PRECISION + 1, &D::ZERO, 5, None),
        Err(Range)
    );
    assert_eq!(
        p.complex_roots(method, 16, &(-D::ONE), 5, None),
        Err(Invalid)
    );
    assert_eq!(
        p.complex_roots(method, 16, &D::NAN, 5, None),
        Err(NonFinite)
    );
    Ok(())
}

#[test]
fn degree_above_64() -> Test {
    // z^70 - 1 has 70 distinct roots on the unit circle separated by > 0.089.
    let mut c = vec![D::ZERO; 71];
    c[0] = D::ONE;
    c[70] = -D::ONE;
    let p = Polynomial::new(&c);
    let r = p.complex_roots(Method::AberthEhrlich, 40, &D::new(1, 25), 80, None)?;
    assert!(matches!(r.stop, Stop::Tolerance | Stop::Zero), "{r:?}");
    assert_eq!(r.roots.len(), 70);
    let mut cx = Context::new(60)?;
    let min_gap = D::new(5, 2);
    for (i, z) in r.roots.iter().enumerate() {
        let mut power = real(1);
        for _ in 0..70 {
            power = power.mul_with(z, &mut cx)?;
        }
        assert!(power.sub_with(&real(1), &mut cx)?.abs_with(&mut cx)? < D::new(1, 20));
        for other in r.roots.iter().take(i) {
            assert!(z.sub_with(other, &mut cx)?.abs_with(&mut cx)? > min_gap);
        }
    }
    Ok(())
}

#[test]
fn precision_above_4096() -> Test {
    let c = [1, 0, -2].map(D::from);
    let p = Polynomial::new(&c);
    let mut cx = Context::new(4120)?;
    let root2 = cx.sqrt(&D::from(2));
    let expected = [Z::new(root2.clone(), D::ZERO), Z::new(-root2, D::ZERO)];
    let tol = D::new(1, 4085);
    let r = p.complex_roots(Method::AberthEhrlich, 4100, &D::new(1, 4090), 40, None)?;
    compare(&r, &expected, &tol);
    Ok(())
}

#[test]
fn repeated_root_and_rounding_are_not_certificates() -> Test {
    let c = [1, -2, 1].map(D::from);
    let p = Polynomial::new(&c);
    // (z-1)² evaluated at two points very near 1 can round to zero
    // in both places. There are no two distinct exact roots.
    let seeds = [D::new(999, 3), D::new(1001, 3)].map(|x| Z::new(x, D::ZERO));
    for method in METHODS {
        let r = p.complex_roots(method, 4, &D::ZERO, 0, Some(&seeds))?;
        assert_eq!(r.stop, Stop::Zero);
        assert!(r.roots.iter().all(|z| z.re != D::ONE));
        let more = p.complex_roots(method, 16, &D::ZERO, 0, Some(&r.roots))?;
        assert_eq!(more.stop, Stop::Limit);
        assert_eq!(
            more.residuals,
            [Z::new(D::new(1, 6), D::ZERO), Z::new(D::new(1, 6), D::ZERO)]
        );
    }
    Ok(())
}

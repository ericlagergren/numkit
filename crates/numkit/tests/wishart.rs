//! Direct Wishart references and covariance identities.
#![cfg(feature = "special")]

use numkit::{Context, Decimal as D, Rounding, Status};
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn direct_inverse_and_gamma_products() -> Test {
    // Compute S⁻¹ X by direct inversion in mpmath, multiply determinant
    // powers, gamma factors and the exponential at 330 and 450 digits.
    let parse = |s: &str| {
        s.split_whitespace()
            .map(str::parse::<D>)
            .collect::<Result<Vec<_>, _>>()
    };
    let mut count = 0;
    for row in include_str!("wishart.txt").lines() {
        let f: Vec<_> = row.split('|').collect();
        let df = f[0].parse::<D>()?;
        let x = parse(f[1])?;
        let scale = parse(f[2])?;
        let density = f[3].parse::<D>()?;
        let log = f[4].parse::<D>()?;
        for p in [18, 96] {
            let mut c = Context::new(p)?;
            let mut expected = c;
            assert_eq!(
                c.wishart_pdf(&x, &scale, &df),
                expected.round(&density),
                "{row} p={p}"
            );
            assert_eq!(
                c.wishart_log_pdf(&x, &scale, &df),
                expected.round(&log),
                "{row} p={p}"
            );
            assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
        count += 1;
    }
    assert_eq!(count, 9);
    Ok(())
}

#[test]
fn scalar_reduction_and_scaling() -> Test {
    let mut c = Context::new(28)?;
    let unit = [D::ONE];
    let df = D::new(325, 2);
    for x in [D::new(25, 2), D::ONE, D::from(20)] {
        let chi = c.chi_square_pdf(&x, &df);
        assert_eq!(c.wishart_pdf(&[x], &unit, &df), chi);
    }
    let x = [2, 1, 1, 3].map(D::from);
    let s = [4, 1, 1, 2].map(D::from);
    let doubled = x.each_ref().map(|v| v + v);
    let twice = s.each_ref().map(|v| v + v);
    // Three independent upper-triangle coordinates scale by two.
    let mut low = Context::new(19)?;
    let scaled = c.wishart_pdf(&doubled, &twice, &df);
    assert_eq!(low.wishart_pdf(&x, &s, &df), low.mul(&scaled, &D::from(8)));
    Ok(())
}

#[test]
fn exact_entry_moments() -> Test {
    let mut c = Context::UNLIMITED;
    let s = [4, -2, -2, 6].map(D::from);
    let df = D::new(325, 2);
    assert_eq!(c.wishart_mean(&s, &df, 0, 0), D::from(13));
    assert_eq!(c.wishart_mean(&s, &df, 1, 0), D::new(-65, 1));
    assert_eq!(c.wishart_mean(&s, &df, 1, 1), D::new(195, 1));
    for (a, b, value) in [
        ((0, 0), (0, 0), 104),
        ((0, 1), (0, 1), 91),
        ((1, 0), (0, 1), 91),
        ((0, 0), (1, 1), 26),
        ((0, 0), (0, 1), -52),
        ((0, 1), (1, 1), -78),
    ] {
        assert_eq!(c.wishart_covariance(&s, &df, a, b), D::from(value));
        assert_eq!(c.wishart_covariance(&s, &df, b, a), D::from(value));
    }
    assert!(c.status().is_empty());

    // The scalar variance at S=1/4, ν=1 is exactly 1/8.
    for (mode, n) in [
        (Rounding::HalfEven, 12),
        (Rounding::HalfUp, 13),
        (Rounding::Ceiling, 13),
        (Rounding::Down, 12),
    ] {
        let mut c = Context::new(2)?.with_rounding(mode);
        assert_eq!(
            c.wishart_covariance(&[D::new(25, 2)], &D::ONE, (0, 0), (0, 0)),
            D::new(n, 2)
        );
        assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn trace_and_exponent_limits() -> Test {
    let diagonal = |v: D| [v.clone(), D::ZERO, D::ZERO, v];
    let x = diagonal("1e100".parse()?);
    let scale = diagonal("1e-100".parse()?);
    let df = D::from(2);
    let mut c = Context::new(34)?;
    // tr(S⁻¹ X)/2 = 10^200, dwarfing the logarithmic terms.
    assert_eq!(c.wishart_log_pdf(&x, &scale, &df), "-1e200".parse::<D>()?);
    let mut up = Context::new(5)?
        .with_exponents(-10, 10)?
        .with_rounding(Rounding::Ceiling);
    assert_eq!(up.wishart_pdf(&x, &scale, &df), "1e-14".parse::<D>()?);
    assert!(up.clear_status().contains(Status::UNDERFLOW));
    assert_eq!(up.wishart_pdf(&scale, &scale, &df), D::INFINITY);
    assert!(up.clear_status().contains(Status::OVERFLOW));
    assert!(up.wishart_log_pdf(&scale, &scale, &df).is_finite());
    Ok(())
}

#[test]
fn domain_and_size_checks() -> Test {
    let mut c = Context::new(16)?;
    let df = D::from(2);
    let id = [1, 0, 0, 1].map(D::from);
    for matrix in [
        [0, 0, 0, 0],
        [1, 1, 1, 1],
        [1, 2, 2, 1],
        [1, 1, 0, 2],
        [-2, 0, 0, -1],
    ] {
        let matrix = matrix.map(D::from);
        assert!(c.wishart_pdf(&matrix, &id, &df).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        assert!(c.wishart_log_pdf(&id, &matrix, &df).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        assert!(c.wishart_mean(&matrix, &df, 0, 0).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        assert!(c.wishart_covariance(&matrix, &df, (0, 0), (1, 0)).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    for v in [D::ONE, D::ZERO, D::INFINITY, -D::ONE] {
        assert!(c.wishart_pdf(&id, &id, &v).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    assert!(c.wishart_pdf(&[], &[], &df).is_nan());
    assert!(c.wishart_pdf(&id, &id[..3], &df).is_nan());
    assert!(c.wishart_pdf(&id[..1], &id, &df).is_nan());
    assert!(c.wishart_mean(&id, &df, usize::MAX, 0).is_nan());
    assert!(c.wishart_covariance(&id, &df, (0, 1), (1, 2)).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.wishart_mean(&id, &D::NAN, 0, 0).is_nan());
    assert!(c.status().is_empty());
    let q = c.wishart_pdf(&[D::NAN], &[D::ONE], &"sNaN29".parse::<D>()?);
    assert_eq!(q.to_string(), "NaN29");
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);

    let mut largest = vec![D::ZERO; 16 * 16];
    for i in 0..16 {
        largest[i * 17] = D::ONE;
    }
    assert_eq!(c.wishart_mean(&largest, &D::from(16), 15, 15), D::from(16));
    assert!(
        c.wishart_mean(&vec![D::ZERO; 17 * 17], &D::from(17), 0, 0)
            .is_nan()
    );
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    let remote = "1e-999999999999999999".parse::<D>()?;
    assert!(
        c.wishart_pdf(&id, &[remote, D::ZERO, D::ZERO, D::ONE], &df)
            .is_nan()
    );
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut high = Context::new(97)?;
    assert!(high.wishart_log_pdf(&id, &id, &df).is_finite());
    assert_eq!(high.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn directed_log_density_keeps_normalization() -> Test {
    // With two degrees of freedom and unit scale the log is -x/2 - ln(2).
    let mut cx = Context::new(5)?.with_rounding(Rounding::Floor);
    assert_eq!(
        cx.wishart_log_pdf(&[D::new(1, -100)], &[D::ONE], &D::from(2)),
        D::new(-50001, -95)
    );
    let mut cx = Context::new(1)?
        .with_exponents(-99, 99)?
        .with_rounding(Rounding::Floor);
    let log = cx.wishart_log_pdf(&[D::new(18, -99)], &[D::ONE], &D::from(2));
    assert!(log.is_infinite() && log.is_sign_negative());
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn wider_matrices_and_degrees_of_freedom() -> Test {
    let mut id = vec![D::ZERO; 17 * 17];
    for i in 0..17 {
        id[i * 18] = D::ONE;
    }
    let mut c = Context::new(16)?;
    let df = D::from(17);
    assert_eq!(c.wishart_mean(&id, &df, 16, 16), df);
    assert_eq!(c.wishart_covariance(&id, &df, (0, 16), (0, 16)), df);
    assert!(c.status().is_empty());
    // Direct log-gamma products for identity matrices at 70 and 100
    // decimal places with mpmath, including the scalar reductions.
    assert_eq!(
        c.wishart_log_pdf(&id, &id, &df),
        "-243.1512478951523".parse::<D>()?
    );
    for (input, expected) in [
        ("1000001", "-6407757.044494177"),
        ("1e-129", "-298.2266241767918"),
    ] {
        let df = input.parse::<D>()?;
        assert_eq!(
            c.wishart_log_pdf(&[D::ONE], &[D::ONE], &df),
            expected.parse::<D>()?
        );
    }
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    // Scale and observation have different lifts. For two degrees of
    // freedom, log f(1) = -ln(2 S) - 1/(2 S).
    assert_eq!(
        c.wishart_log_pdf(&[D::ONE], &["1e129".parse()?], &D::from(2)),
        "-297.7266241767918".parse::<D>()?
    );
    let mut exact = Context::UNLIMITED;
    let wide: D = "9".repeat(129).parse()?;
    assert_eq!(
        exact.wishart_mean(&[wide], &"1e-129".parse::<D>()?, 0, 0),
        format!("0.{}", "9".repeat(129)).parse::<D>()?
    );
    assert!(exact.status().is_empty());
    Ok(())
}

#[test]
fn extreme_degrees_of_freedom_keep_density_limits_separate_from_moments() -> Test {
    // A scalar Wishart has a finite mean at unit scale even when
    // the exact subtraction in its log density exceeds storage.
    let df: D = "1e999999999999999999".parse()?;
    let unit = [D::ONE];
    let mut c = Context::new(21)?.with_traps(Status::INSUFFICIENT_STORAGE);
    assert_eq!(c.wishart_mean(&unit, &df, 0, 0), df);
    assert_eq!(c.status(), Status::EMPTY);
    for density in [Context::wishart_pdf, Context::wishart_log_pdf] {
        assert!(density(&mut c, &unit, &unit, &df).is_nan());
        assert_eq!(c.check(), Err(Status::INSUFFICIENT_STORAGE));
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

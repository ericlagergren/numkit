//! Independent normal densities and mixed moment references.
#![cfg(feature = "special")]
use numkit::{Context, Decimal as D, Rounding, Status};
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn direct_high_precision_solve() -> Test {
    // Direct LU solves and determinants in mpmath at 360 and 440 digits.
    let parse = |s: &str| {
        s.split_whitespace()
            .map(str::parse::<D>)
            .collect::<Result<Vec<_>, _>>()
    };
    let mut seen = 0;
    for row in include_str!("multivariate_normal.txt").lines() {
        let f: Vec<_> = row.split('|').collect();
        let x = parse(f[0])?;
        let mean = parse(f[1])?;
        let covariance = parse(f[2])?;
        let pdf = f[3].parse::<D>()?;
        let log = f[4].parse::<D>()?;
        for p in [16, 96] {
            let mut c = Context::new(p)?;
            let mut reference = c;
            assert_eq!(
                c.multivariate_normal_pdf(&x, &mean, &covariance),
                reference.round(&pdf),
                "p={p} {row}"
            );
            assert_eq!(
                c.multivariate_normal_log_pdf(&x, &mean, &covariance),
                reference.round(&log),
                "p={p} {row}"
            );
            assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
        }
        seen += 1;
    }
    assert_eq!(seen, 7);
    Ok(())
}

#[test]
fn exact_independent_expansion() {
    // Expand (1+2A, −2+A+3B, 3−A+B+2C) directly as integer
    // polynomials in independent standard normals. Discard odd powers
    // and replace each even power by its double factorial moment.
    let mean = [1, -2, 3].map(D::from);
    let covariance = [4, 2, -2, 2, 10, 2, -2, 2, 6].map(D::from);
    let mut c = Context::UNLIMITED;
    for (orders, expected) in [
        ([0, 0, 0], 1i64),
        ([1, 0, 0], 1i64),
        ([0, 1, 0], -2i64),
        ([0, 0, 1], 3i64),
        ([1, 0, 1], 1i64),
        ([1, 1, 1], 6i64),
        ([3, 3, 1], 2676i64),
        ([2, 4, 5], 6604932i64),
        ([8, 3, 1], -12184i64),
        ([1, 2, 9], -149948010i64),
        ([4, 4, 4], 16729740i64),
        ([0, 12, 0], 44584735936i64),
    ] {
        assert_eq!(
            c.multivariate_normal_moment(&mean, &covariance, &orders),
            D::from(expected)
        );
    }
    assert!(c.status().is_empty());
}

#[test]
fn near_singular_and_signed_tails() -> Test {
    let near: D = format!("0.{}", "9".repeat(125)).parse()?;
    let sigma = [D::ONE, near.clone(), near, D::ONE];
    let origin = [D::ZERO, D::ZERO];
    let point = [D::ONE, -D::ONE];
    // Along this eigenvector q = 2/(1−ρ) = 2·10^125. log density
    // is −10^125 plus a log normalizer of less than 150.
    let mut c = Context::new(48)?;
    assert_eq!(
        c.multivariate_normal_log_pdf(&point, &origin, &sigma),
        "-1e125".parse::<D>()?
    );
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    let mut up = Context::new(5)?
        .with_exponents(-10, 10)?
        .with_rounding(Rounding::Ceiling);
    assert_eq!(
        up.multivariate_normal_pdf(&point, &origin, &sigma),
        "1e-14".parse::<D>()?
    );
    assert!(
        up.clear_status()
            .contains(Status::UNDERFLOW | Status::INEXACT)
    );
    assert_eq!(
        up.multivariate_normal_pdf(&origin, &origin, &sigma),
        D::INFINITY
    );
    assert!(up.clear_status().contains(Status::OVERFLOW));
    // A rounded covariance would lose this mixed moment entirely.
    assert_eq!(
        c.multivariate_normal_moment(&point, &sigma, &[1, 1]),
        "-1e-125".parse::<D>()?
    );
    assert!(c.status().is_empty());
    Ok(())
}

#[test]
fn cancellation_and_single_rounding() -> Test {
    // a rounds (2π)^−3 up at 128 decimal places. b and c are
    // successively truncated square roots of the excess. The determinant
    // a−b²−c² exceeds (2π)^−3 by less than 3·10^−381.
    let a:D="0.00403144180414993614805275658607046107413291701843475959182271527694800772431193619227817685119569000465812196683010581539408057".parse()?;
    let b:D="4.761053065351168686784336191868000031210272574235373688109771548925444855088237547837157310258113323758767860343436167533886351e-65".parse()?;
    let c:D="2.00384614547795948690178062408536517286113841539089855751516701091287196376354059532117140212369317734990752152796979197446637e-128".parse()?;
    let covariance = [
        a,
        b.clone(),
        c.clone(),
        b,
        D::ONE,
        D::ZERO,
        c,
        D::ZERO,
        D::ONE,
    ];
    let origin = [const { D::ZERO }; 3];
    let mut cx = Context::new(16)?;
    assert_eq!(
        cx.multivariate_normal_log_pdf(&origin, &origin, &covariance),
        "-3.371755060646463e-379".parse::<D>()?
    );
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(
        cx.multivariate_normal_pdf(&origin, &origin, &covariance),
        D::ONE
    );
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    // E[X²] = 0.25² + 0.0625 = 0.125, exactly halfway at p=2.
    for (mode, rounded) in [
        (Rounding::HalfEven, 12),
        (Rounding::HalfUp, 13),
        (Rounding::Floor, 12),
        (Rounding::Ceiling, 13),
    ] {
        let mut c = Context::new(2)?.with_rounding(mode);
        assert_eq!(
            c.multivariate_normal_moment(&[D::new(25, 2)], &[D::new(625, 4)], &[2]),
            D::new(rounded, 2)
        );
        assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
    }
    Ok(())
}

#[test]
fn independent_coordinates_and_many_states() -> Test {
    let mean = [const { D::ONE }; 16];
    let mut covariance = vec![D::ZERO; 16 * 16];
    for i in 0..16 {
        covariance[i * 17] = D::ONE;
    }
    let mut orders = [1; 16];
    orders[12..].fill(0);
    let mut c = Context::UNLIMITED;
    assert_eq!(
        c.multivariate_normal_moment(&mean, &covariance, &orders),
        D::ONE
    );
    assert!(c.status().is_empty());
    let mut cx = Context::new(12)?;
    assert_eq!(
        cx.multivariate_normal_pdf(&mean, &mean, &covariance),
        "4.11681217396e-7".parse::<D>()?
    );
    Ok(())
}

#[test]
fn shape_symmetry_and_definiteness() -> Test {
    let mut c = Context::new(1)?;
    let x = [D::ZERO, D::ZERO];
    let invalid = [
        [D::ZERO, D::ZERO, D::ZERO, D::ONE],
        [D::ONE, D::ONE, D::ONE, D::ONE],
        [D::ONE, D::from(2), D::from(2), D::ONE],
        [-D::ONE, D::ZERO, D::ZERO, -D::ONE],
        [D::ONE, "1.0000000000000000001".parse()?, D::ONE, D::from(2)],
        [D::ONE, D::ZERO, D::ZERO, D::INFINITY],
    ];
    for sigma in invalid {
        assert!(c.multivariate_normal_pdf(&x, &x, &sigma).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        assert!(c.multivariate_normal_moment(&x, &sigma, &[0, 0]).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    assert!(c.multivariate_normal_log_pdf(&[], &[], &[]).is_nan());
    assert!(
        c.multivariate_normal_pdf(&[], &x, &[D::ONE, D::ZERO, D::ZERO, D::ONE])
            .is_nan()
    );
    assert!(
        c.multivariate_normal_moment(&x, &[D::ONE], &[1, 1])
            .is_nan()
    );
    assert!(c.multivariate_normal_moment(&x, &[], &[1]).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    let zero: D = "-0e-999999999999".parse()?;
    let sigma = [D::ONE, zero, D::ZERO, D::new(10, 1)];
    assert_eq!(c.multivariate_normal_moment(&x, &sigma, &[0, 2]), D::ONE);
    assert!(c.status().is_empty());
    Ok(())
}

#[test]
fn budget_and_nan_priority() -> Test {
    let sigma = [D::ONE];
    let x = [D::ZERO];
    let mut c = Context::new(22)?;
    assert!(c.multivariate_normal_pdf(&[D::NAN], &x, &sigma).is_nan());
    assert!(c.status().is_empty());
    let result = c.multivariate_normal_pdf(&[D::NAN], &x, &["sNaN987".parse()?]);
    assert_eq!(result.to_string(), "NaN987");
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    let long = [const { D::ZERO }; 17];
    assert!(
        c.multivariate_normal_pdf(&long, &long, &vec![D::ZERO; 17 * 17])
            .is_nan()
    );
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(
        c.multivariate_normal_moment(&x, &sigma, &[u32::MAX])
            .is_nan()
    );
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    for value in ["1e-999999999999999999", "1e999999999999999999"] {
        assert!(
            c.multivariate_normal_log_pdf(&[value.parse()?], &x, &sigma)
                .is_nan()
        );
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    let mut high = Context::new(97)?;
    assert!(high.multivariate_normal_pdf(&x, &x, &sigma).is_finite());
    assert_eq!(high.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(high.multivariate_normal_moment(&x, &sigma, &[0]), D::ONE);
    Ok(())
}

#[test]
fn directed_log_density_keeps_normalization() -> Test {
    // The exact log is -5e99 - ln(2π)/2.
    let mut cx = Context::new(5)?.with_rounding(Rounding::Floor);
    assert_eq!(
        cx.multivariate_normal_log_pdf(&[D::new(1, -50)], &[D::ZERO], &[D::ONE]),
        D::new(-50001, -95)
    );
    let mut cx = Context::new(1)?
        .with_exponents(-99, 99)?
        .with_rounding(Rounding::Floor);
    let log = cx.multivariate_normal_log_pdf(&[D::new(3, -50)], &[D::ZERO], &[D::from(5)]);
    assert!(log.is_infinite() && log.is_sign_negative());
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn wider_models_and_moment_tables() -> Test {
    let mean = [const { D::ZERO }; 17];
    let mut covariance = vec![D::ZERO; 17 * 17];
    for i in 0..17 {
        covariance[i * 18] = D::ONE;
    }
    let mut c = Context::new(16)?;
    // The density at the origin is (2π)^(-17/2).
    assert_eq!(
        c.multivariate_normal_pdf(&mean, &mean, &covariance),
        "1.642370436665816e-7".parse::<D>()?
    );
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    // Fourteenth standard-normal moment is 13!!.
    let mut orders = [0; 17];
    orders[16] = 14;
    assert_eq!(
        c.multivariate_normal_moment(&mean, &covariance, &orders),
        D::from(135135)
    );
    // The mixed-radix state count itself cannot be represented.
    assert!(
        c.multivariate_normal_moment(&mean, &covariance, &[u32::MAX; 17])
            .is_nan()
    );
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn wide_decimal_lifts_keep_cancellation_exact() -> Test {
    let mut c = Context::new(16)?;
    let huge: D = "1e129".parse()?;
    let tiny: D = "1e-129".parse()?;
    // 259-digit point minus its mean is exactly one. For the second
    // coordinate, the product of the two means is exactly one.
    let x: D = format!("1{}1.{}", "0".repeat(128), "0".repeat(129)).parse()?;
    assert_eq!(
        c.multivariate_normal_log_pdf(&[x], core::slice::from_ref(&huge), &[D::ONE]),
        "-1.418938533204673".parse::<D>()?
    );
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(
        c.multivariate_normal_moment(&[huge, tiny], &[D::ONE, D::ZERO, D::ZERO, D::ONE], &[1, 1]),
        D::ONE
    );
    assert!(c.status().is_empty());
    Ok(())
}

#[test]
fn mixed_moment_cancellation_returns_exact_zero() -> Test {
    let mean = [D::new(5, 1), D::new(-5, 1)];
    let covariance = [D::ONE, D::new(25, 2), D::new(25, 2), D::ONE];
    // E[XY] = μₓμᵧ + cov(X,Y) = −1/4 + 1/4.
    for mode in [Rounding::Floor, Rounding::Ceiling] {
        let mut c = Context::new(1)?.with_rounding(mode);
        let moment = c.multivariate_normal_moment(&mean, &covariance, &[1, 1]);
        assert!(moment.total_cmp(&D::ZERO).is_eq());
        assert!(c.status().is_empty());
    }
    Ok(())
}

#[test]
fn mixed_moment_table_size_overflow_reports_storage_limit() -> Test {
    let mean = [D::ZERO, D::ZERO];
    let covariance = [D::ONE, D::ZERO, D::ZERO, D::ONE];
    let mut c = Context::new(21)?.with_traps(Status::INSUFFICIENT_STORAGE);
    // Each dimension needs 2^32 table entries. Their product cannot
    // be represented in the host's usize on 32- or 64-bit targets.
    c.raise(Status::DIVISION_BY_ZERO);
    assert!(
        c.multivariate_normal_moment(&mean, &covariance, &[u32::MAX; 2])
            .is_nan()
    );
    assert_eq!(c.check(), Err(Status::INSUFFICIENT_STORAGE));
    assert_eq!(
        c.clear_status(),
        Status::INSUFFICIENT_STORAGE | Status::DIVISION_BY_ZERO
    );
    assert_eq!(
        c.multivariate_normal_moment(&mean, &covariance, &[2, 2]),
        D::ONE
    );
    assert_eq!(c.status(), Status::EMPTY);

    // On 64-bit targets the state count fits, but the coefficient
    // storage bound for all 8e18 states does not fit in a u64.
    let mean = [D::ZERO, D::ZERO, D::ZERO];
    let covariance = [1, 0, 0, 0, 1, 0, 0, 0, 1].map(D::from);
    assert!(
        c.multivariate_normal_moment(&mean, &covariance, &[2_000_000; 3])
            .is_nan()
    );
    assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

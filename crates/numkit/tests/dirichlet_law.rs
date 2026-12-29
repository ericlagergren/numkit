//! Dirichlet densities, exact simplex checks and raw moment identities.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal as D, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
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
];

#[test]
fn independent_gamma_products() -> Test {
    // Independent mpmath at 200 and 275 digits. Multiply gamma(total)
    // by each x^(a−1)/gamma(a), then take a log of that result.
    let parse = |s: &str| {
        s.split_whitespace()
            .map(str::parse::<D>)
            .collect::<Result<Vec<_>, _>>()
    };
    let mut seen = 0;
    for line in include_str!("dirichlet_law.txt").lines() {
        let fields: Vec<_> = line.split('|').collect();
        let a = parse(fields[0])?;
        let x = parse(fields[1])?;
        let density = fields[2].parse::<D>()?;
        let log = fields[3].parse::<D>()?;
        for p in [24, 96] {
            let mut cx = Context::new(p)?;
            let mut reference = cx;
            assert_eq!(
                cx.dirichlet_pdf(&x, &a),
                reference.round(&density),
                "{line} p={p}"
            );
            assert_eq!(
                cx.dirichlet_log_pdf(&x, &a),
                reference.round(&log),
                "{line} p={p}"
            );
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
            if x.len() == 2 && p == 24 {
                assert_eq!(cx.beta_pdf(&x[0], &a[0], &a[1]), reference.round(&density));
            }
        }
        seen += 1;
    }
    assert_eq!(seen, 6);
    Ok(())
}

#[test]
fn exact_polynomial_and_simplex() -> Test {
    let mut c = Context::UNLIMITED;
    let x = [D::new(2, 1), D::new(3, 1), D::new(5, 1)];
    let a = [2, 3, 4].map(D::from);
    // 8!/(1!2!3!) × 0.2 × 0.3² × 0.5³.
    assert_eq!(c.dirichlet_pdf(&x, &a), D::new(756, 2));
    let mut uniform = vec![D::ONE; 64];
    let coords = vec![D::new(15625, 6); 64];
    let mut factorial = D::ONE;
    for k in 2..=63 {
        factorial = &factorial * D::from(k);
    }
    assert_eq!(c.dirichlet_pdf(&coords, &uniform), factorial);
    uniform.fill(D::from(2));
    let mut exact = D::ONE;
    for k in 2..=127 {
        exact = &exact * D::from(k);
    }
    for v in &coords {
        exact = &exact * v;
    }
    assert_eq!(c.dirichlet_pdf(&coords, &uniform), exact);
    assert!(c.status().is_empty());

    let tiny: D = "1e-256".parse()?;
    let rest: D = format!("0.{}", "9".repeat(256)).parse()?;
    let x = [tiny, rest];
    let a = [D::from(2), D::ONE];
    assert_eq!(c.dirichlet_pdf(&x, &a), "2e-256".parse::<D>()?);
    // At p=1 both invalid sums would round to one.
    let mut short = Context::new(1)?;
    for err in [[D::ONE, x[0].clone()], [x[1].clone(), D::ZERO]] {
        assert!(short.dirichlet_pdf(&err, &a).is_nan());
        assert_eq!(short.clear_status(), Status::INVALID_OPERATION);
    }
    Ok(())
}

#[test]
fn zeros_poles_and_path_dependence() -> Test {
    let mut c = Context::new(12)?;
    let half = D::new(5, 1);
    for zero in [D::ZERO, -D::ZERO, "-0e-999999999".parse()?] {
        let x = [zero.clone(), zero, D::ONE];
        for (a, pole) in [(D::from(2), false), (half.clone(), true)] {
            let shapes = [a, D::ONE, D::from(3)];
            let density = c.dirichlet_pdf(&x, &shapes);
            let log = c.dirichlet_log_pdf(&x, &shapes);
            if pole {
                assert_eq!(density, D::INFINITY);
                assert_eq!(log, D::INFINITY);
                assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
            } else {
                assert_eq!(density, D::ZERO);
                assert_eq!(log, -D::INFINITY);
                assert!(c.status().is_empty());
            }
        }
        let mixed = [D::from(2), half.clone(), D::ONE];
        assert!(c.dirichlet_pdf(&x, &mixed).is_nan());
        assert!(c.dirichlet_log_pdf(&x, &mixed).is_nan());
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        assert_eq!(
            c.dirichlet_pdf(&x, &[D::ONE, D::ONE, half.clone()]),
            D::new(75, 2)
        );
        assert!(c.status().is_empty());
    }
    Ok(())
}

#[test]
fn exact_ratio_moments() -> Test {
    let alpha = [D::new(5, 1), D::new(15, 1), D::from(2)];
    for mode in MODES {
        for p in [1, 2, 8] {
            let mut c = Context::new(p)?.with_rounding(mode);
            let mut expected = c;
            for (value, n, d) in [
                (c.dirichlet_mean(&alpha, 0), 1, 8),
                (c.dirichlet_covariance(&alpha, 0, 0), 7, 320),
                (c.dirichlet_covariance(&alpha, 0, 1), -3, 320),
                (c.dirichlet_covariance(&alpha, 2, 0), -1, 80),
                (c.dirichlet_moment(&alpha, &[2, 1, 0]), 3, 320),
                (c.dirichlet_moment(&[D::ONE, D::ONE], &[64, 0]), 1, 65),
                (c.dirichlet_moment(&alpha, &[0, 0, 0]), 1, 1),
            ] {
                assert_eq!(value, expected.div(&D::from(n), &D::from(d)));
            }
            assert_eq!(c.status(), expected.status());
        }
    }
    Ok(())
}

#[test]
fn log_density_survives_range_clipping() -> Test {
    let mut cx = Context::new(16)?.with_exponents(-4, 4)?;
    let half = D::new(5, 1);
    let x = [half.clone(), half];
    let small = [D::from(120), D::ONE];
    assert_eq!(cx.dirichlet_pdf(&x, &small), D::ZERO);
    assert!(cx.clear_status().contains(Status::UNDERFLOW));
    let log = cx.dirichlet_log_pdf(&x, &small);
    assert!(log < D::from(-77) && log > D::from(-78));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    let shapes = vec![D::ONE; 10];
    let coords = vec![D::new(1, 1); 10];
    assert_eq!(cx.dirichlet_pdf(&coords, &shapes), D::INFINITY);
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    let log = cx.dirichlet_log_pdf(&coords, &shapes);
    assert!(log > D::from(12) && log < D::from(13));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn invalid_parameters_and_nan_priority() -> Test {
    let mut c = Context::new(20)?;
    let a = [D::ONE, D::ONE];
    let x = [D::new(5, 1), D::new(5, 1)];
    assert_eq!(c.dirichlet_log_pdf(&x, &a), D::ZERO);
    assert!(c.status().is_empty());
    for z in [
        c.dirichlet_pdf(&[], &[]),
        c.dirichlet_pdf(&x, &a[..1]),
        c.dirichlet_pdf(&[D::from(2), -D::ONE], &a),
        c.dirichlet_pdf(&x, &[D::ZERO, D::ONE]),
        c.dirichlet_pdf(&x, &[D::ONE, D::INFINITY]),
        c.dirichlet_moment(&a, &[0]),
        c.dirichlet_covariance(&a, 0, 2),
        c.dirichlet_mean(&a, 2),
    ] {
        assert!(z.is_nan());
    }
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    assert!(c.dirichlet_mean(&[D::ONE, D::NAN], 0).is_nan());
    assert!(c.status().is_empty());
    let q = c.dirichlet_pdf(&[D::NAN, D::ONE], &["sNaN789".parse()?, D::ONE]);
    assert_eq!(q.to_string(), "NaN789");
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    let mut high = Context::new(97)?;
    assert_eq!(high.dirichlet_pdf(&x, &a), D::ONE);
    assert!(high.dirichlet_pdf(&x, &x).is_finite());
    assert_eq!(high.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn tiny_log_density_and_exact_unit_density() -> Test {
    let x = [D::new(5, 1), D::new(5, 1)];
    // At shape (1+d,1) and x0=1/2, log f = ln(1+d)−d ln(2).
    let d: D = format!("1.{}2", "0".repeat(81)).parse()?;
    let a = [d, D::ONE];
    let mut c = Context::new(16)?;
    assert_eq!(
        c.dirichlet_log_pdf(&x, &a),
        "6.137056388801094e-83".parse::<D>()?
    );
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.dirichlet_pdf(&x, &a), "1.000000000000001".parse::<D>()?);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    // f = (1/2) / sqrt(1/4) = 1.
    let quarter = [D::new(25, 2), D::new(75, 2)];
    assert_eq!(
        c.dirichlet_log_pdf(&quarter, &[D::new(5, 1), D::ONE]),
        D::ZERO
    );
    assert_eq!(c.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn rational_shape_with_exact_fourth_root() -> Test {
    // (1/4)*(1/16)^(-3/4) = 2. Swapping the coordinates leaves it unchanged.
    let x = D::new(625, 4);
    let rest = D::new(9375, 4);
    let a = D::new(25, 2);
    for mut c in [Context::UNLIMITED, Context::new(8)?] {
        assert_eq!(
            c.dirichlet_pdf(&[x.clone(), rest.clone()], &[a.clone(), D::ONE]),
            D::from(2)
        );
        assert_eq!(
            c.dirichlet_pdf(&[rest.clone(), x.clone()], &[D::ONE, a.clone()]),
            D::from(2)
        );
        assert_eq!(c.status(), Status::EMPTY);
    }
    Ok(())
}

#[test]
fn arbitrary_dimension_and_width() -> Test {
    let mut exact = Context::UNLIMITED;
    let alpha = vec![D::ONE; 200];
    let x = vec![D::new(5, 3); 200];
    let mut factorial = D::ONE;
    for k in 2..200 {
        factorial = &factorial * D::from(k);
    }
    assert_eq!(exact.dirichlet_pdf(&x, &alpha), factorial);
    assert_eq!(exact.dirichlet_mean(&alpha, 1), x[1]);
    let tiny = "1e-300".parse()?;
    let rest = format!("0.{}", "9".repeat(300)).parse()?;
    assert_eq!(
        exact.dirichlet_pdf(&[tiny, rest], &[D::from(2), D::ONE]),
        "2e-300".parse::<D>()?
    );
    assert!(exact.status().is_empty());
    for mode in MODES {
        let mut c = Context::new(16)?.with_rounding(mode);
        let mut reference = c;
        assert_eq!(
            c.dirichlet_covariance(&alpha, 1, 1),
            reference.div(&D::from(199), &D::from(40_000 * 201))
        );
        for a in [
            D::from(1_000_001),
            format!("1.{}", "1".repeat(300)).parse()?,
            "1e-257".parse()?,
        ] {
            let sum = &a + &D::ONE;
            assert_eq!(
                c.dirichlet_mean(&[a.clone(), D::ONE], 0),
                reference.div(&a, &sum)
            );
        }
        let a: D = "7".repeat(300).parse()?;
        let pair = [a.clone(), a.clone()];
        let next = &(&a + &a) + &D::ONE;
        assert_eq!(
            c.dirichlet_covariance(&pair, 0, 0),
            reference.div(&D::ONE, &(&next * D::from(4)))
        );
        assert_eq!(
            c.dirichlet_moment(&pair, &[1, 1]),
            reference.div(&a, &(&next * D::from(2)))
        );
        assert_eq!(c.status(), reference.status());
    }
    Ok(())
}

#[test]
fn remote_scales() -> Test {
    let mut exact = Context::UNLIMITED;
    let half = D::new(5, 1);
    for exp in [-numkit::MAX_EXPONENT, numkit::MAX_EXPONENT] {
        let a: D = format!("1e{exp}").parse()?;
        let pair = [a.clone(), a];
        assert_eq!(exact.dirichlet_mean(&pair, 0), half);
        assert_eq!(exact.dirichlet_moment(&pair, &[0, 1]), half);
    }
    assert!(exact.status().is_empty());
    let a: D = "1e-1000000000000000".parse()?;
    let pair = [a.clone(), D::ONE];
    let mut c = Context::new(10)?.with_rounding(Rounding::Floor);
    assert!(c.dirichlet_pdf(&pair, &[D::ONE, D::ONE]).is_nan());
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    for (i, v) in pair.iter().enumerate() {
        c.rounding = Rounding::Floor;
        let below = c.next_minus(v);
        assert_eq!(c.dirichlet_mean(&pair, i), below);
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        c.rounding = Rounding::Ceiling;
        assert_eq!(c.dirichlet_mean(&pair, i), *v);
        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn high_mixed_moments() -> Test {
    let pair = [D::ONE, D::ONE];
    let mut exact = Context::UNLIMITED;
    let dyadic = exact.div(&D::ONE, &D::from(1u64 << 32));
    assert_eq!(exact.dirichlet_moment(&pair, &[u32::MAX, 0]), dyadic);
    assert!(exact.status().is_empty());
    let factorial = |n: i32| (2..=n).fold(D::ONE, |v, k| &v * D::from(k));
    let f = factorial(65);
    let numerator = &f * &f;
    let denominator = factorial(131);
    // The lower precision uses log-gamma bounds, while the higher
    // precision can form the exact rising product on its first pass.
    for precision in [16, 130] {
        for mode in MODES {
            let mut c = Context::new(precision)?.with_rounding(mode);
            let mut reference = c;
            assert_eq!(
                c.dirichlet_moment(&pair, &[65, 65]),
                reference.div(&numerator, &denominator)
            );
            assert_eq!(c.status(), reference.status());
        }
    }
    // X(1-X) <= 1/4, so the positive moment is below the smallest subnormal.
    let halves = [D::new(5, 1), D::new(5, 1)];
    let mut c = Context::new(10)?
        .with_exponents(-10, 10)?
        .with_rounding(Rounding::Ceiling);
    assert_eq!(
        c.dirichlet_moment(&halves, &[u32::MAX, u32::MAX]),
        D::new(1, 19)
    );
    assert!(c.status().contains(Status::UNDERFLOW | Status::INEXACT));
    Ok(())
}

#[test]
fn variance_with_remote_common_scale() -> Test {
    // Variance = 1 / (4 + 8a) and off-diagonal covariance = -variance.
    // Check both sides of a directed boundary against exact division.
    for exp in [-600, 600] {
        let a: D = format!("1e{exp}").parse()?;
        let denominator = &D::from(4) + &(&a * D::from(8));
        let pair = [a.clone(), a.clone()];
        for mode in MODES {
            let mut c = Context::new(12)?.with_rounding(mode);
            let mut reference = c;
            for (i, n) in [(0, D::ONE), (1, -D::ONE)] {
                assert_eq!(
                    c.dirichlet_covariance(&pair, 0, i),
                    reference.div(&n, &denominator)
                );
                assert_eq!(c.clear_status(), reference.clear_status());
            }
        }
        let mut exact = Context::UNLIMITED;
        assert_eq!(
            exact.dirichlet_pdf(&[D::ONE, D::ZERO], &[a.clone(), D::ONE]),
            a
        );
        assert!(exact.status().is_empty());
    }
    Ok(())
}

#[test]
fn sparse_covariance_preserves_sign_at_underflow() -> Test {
    // For a = 2.5e599, the exact magnitude 1 / (4 + 8a) lies just
    // below half the least subnormal. Both signs matter for ties and
    // directed modes. The larger shape exercises deeper underflow.
    for shape in ["2.5e599", "2.5e900"] {
        let a: D = shape.parse()?;
        let denominator = &D::from(4) + &(&a * D::from(8));
        let pair = [a.clone(), a];
        for mode in MODES {
            let mut c = Context::new(3)?
                .with_exponents(-598, 598)?
                .with_rounding(mode);
            let mut reference = c;
            for (i, numerator) in [(0, D::ONE), (1, -D::ONE)] {
                let value = c.dirichlet_covariance(&pair, 0, i);
                let expected = reference.div(&numerator, &denominator);
                assert!(value.total_cmp(&expected).is_eq(), "{shape} {mode:?} {i}");
                assert_eq!(c.clear_status(), reference.clear_status());
            }
        }
    }
    Ok(())
}

#[test]
fn sparse_means_at_rounding_boundaries() -> Test {
    for mode in MODES {
        for p in [1, 2, 12] {
            for first in [1, 3, 5, 7] {
                let a = D::from(first);
                let alpha = [a.clone(), D::from(8 - first), "1e-3000".parse()?];
                let mut c = Context::new(p)?.with_exponents(-2, 2)?.with_rounding(mode);
                let mut reference = c;
                let denominator = &D::from(8) + &alpha[2];
                for (i, x) in alpha.iter().enumerate() {
                    assert_eq!(c.dirichlet_mean(&alpha, i), reference.div(x, &denominator));
                    assert_eq!(c.clear_status(), reference.clear_status());
                }
            }
        }
    }
    Ok(())
}

#[test]
fn square_coordinate_resolves_long_exact_density_and_tie() -> Test {
    // With a = 3/2 and x = t², the density is 3t/2. Forming t³ first
    // would require more digits than x or the final rounded value.
    let t: D = format!("0.{}3", "1".repeat(119)).parse()?;
    let x = &t * &t;
    let pair = [x.clone(), &D::ONE - &x];
    let alpha = [D::new(15, 1), D::ONE];
    let value = &alpha[0] * t;
    assert_eq!(value.precision(), 121);
    let mut exact = Context::UNLIMITED;
    assert_eq!(exact.dirichlet_pdf(&pair, &alpha), value);
    assert!(exact.status().is_empty());
    for mode in MODES {
        for p in [120, 121] {
            let mut cx = Context::new(p)?.with_rounding(mode);
            let mut reference = cx;
            assert_eq!(cx.dirichlet_pdf(&pair, &alpha), reference.round(&value));
            assert_eq!(cx.status(), reference.status());
        }
    }
    Ok(())
}

#[test]
fn coordinate_power_below_emin_can_give_a_normal_density() -> Test {
    let x = [D::new(1, 1), D::new(9, 1)];
    let k = 1_000_000_000_000_000_000_u64;
    for a in [k, k + 1] {
        // f(1/10) = a × 10^(1−a). The coefficient brings the
        // adjusted exponent back into the normal range.
        let value = D::from_parts(false, a.into(), 1 - a as i64)?;
        for mut cx in [Context::new(19)?, Context::UNLIMITED] {
            assert_eq!(cx.dirichlet_pdf(&x, &[D::from(a), D::ONE]), value);
            assert!(cx.status().is_empty());
        }
    }
    Ok(())
}

#[test]
fn half_shape_keeps_the_exact_divisor_at_a_tie() -> Test {
    // 1/(2 sqrt(0.16)) = 1.25 is a midpoint at two digits.
    let x = [D::new(84, 2), D::new(16, 2)];
    let alpha = [D::ONE, D::new(5, 1)];
    for mode in MODES {
        let mut cx = Context::new(2)?.with_rounding(mode);
        let mut reference = cx;
        assert_eq!(
            cx.dirichlet_pdf(&x, &alpha),
            reference.round(&D::new(125, 2))
        );
        assert_eq!(cx.status(), reference.status());
    }
    Ok(())
}

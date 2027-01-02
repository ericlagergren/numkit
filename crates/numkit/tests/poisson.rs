//! Weighted counts with exposures, log-rate offsets and exact oracles.
#![cfg(feature = "solve")]

use numkit::{
    ConversionError, Decimal as D,
    fitting::poisson::{MAX_ROWS, MAX_SCORE, Observation, fit},
    lbfgs::{Options, Stop},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn row<const N: usize>(x: [i32; N], count: u64, weight: D, exposure: D) -> Observation<N> {
    Observation {
        predictors: x.map(D::from),
        count,
        weight,
        exposure,
    }
}

fn at_start() -> Options {
    Options {
        gradient_tolerance: D::ZERO,
        max_iterations: 0,
        ..Options::default()
    }
}

#[test]
fn independent_means_deviance_and_gradient() -> Test {
    let rows = [
        row([1, 2], 7, D::new(175, 2), D::new(25, 1)),
        row([1, -3], 0, D::new(125, 2), D::new(25, 2)),
        row([1, 0], 13, D::new(45, 1), D::from(10)),
        row([1, 4], 1, D::new(125, 3), D::new(5, 1)),
    ];
    let point = [D::new(-15, 1), D::new(75, 2)];
    let r = fit(
        &rows,
        point.clone(),
        &[D::ZERO, D::new(375, 3)],
        &at_start(),
    )?;
    // Python Decimal with precision 750. Compute μ=exposure·exp(xβ),
    // then sum 2w(μ−y+y ln(y/μ)), with the log term omitted for y=0.
    for (row, expected) in rows.iter().zip([
        "2.5",
        "5.879436464002277059037796275108235e-3",
        "2.231301601484298289332804707640125",
        "2.240844535169032411301027730059638",
    ]) {
        assert_eq!(
            r.mean(&row.predictors, &row.exposure)?,
            expected.parse::<D>()?
        );
    }
    assert_eq!(r.optimizer.point, point);
    assert_eq!(r.optimizer.stop, Stop::Limit);
    assert_eq!(r.optimizer.evaluations, 1);
    assert_eq!(r.active_rows, 4);
    assert_eq!(
        r.deviance,
        "118.8772055970857646930601578134416".parse::<D>()?
    );
    assert_eq!(r.penalty, D::new(2109375, 7));
    assert_eq!(
        r.optimizer.value,
        "119.0881430970857646930601578134416".parse::<D>()?
    );
    assert_eq!(
        r.optimizer.gradient,
        [
            "-112.3433758616890516005319062080362".parse::<D>()?,
            "-29.74075123831098466664175574200367".parse::<D>()?,
        ]
    );
    Ok(())
}

#[test]
fn rate_fit_and_changing_exposure() -> Test {
    // Σ w y / Σ w exposure = (0+16)/(1+3) = 4.
    let rows = [
        row([1], 0, D::ONE, D::ONE),
        row([1], 8, D::from(2), D::new(15, 1)),
        row([100_000], 99, D::ZERO, D::ONE),
    ];
    let o = Options {
        precision: 64,
        gradient_tolerance: D::new(1, 22),
        ..Options::default()
    };
    let r = fit(&rows, [D::ZERO], &[D::ZERO], &o)?;
    assert!(
        matches!(r.optimizer.stop, Stop::Tolerance | Stop::Zero),
        "{r:?}"
    );
    assert_eq!(r.active_rows, 2);
    let mut sparse = vec![rows[2].clone(); MAX_ROWS + 2];
    sparse[0] = rows[0].clone();
    sparse[MAX_ROWS + 1] = rows[1].clone();
    assert_eq!(fit(&sparse, [D::ZERO], &[D::ZERO], &o)?, r);
    let log_rate: D = "1.386294361119890618834464242916353".parse()?;
    assert!((&r.optimizer.point[0] - log_rate).abs() < D::new(1, 22));
    for exposure in [D::new(25, 2), D::ONE, D::from(10_000)] {
        let expected = &exposure * D::from(4);
        let actual = r.mean(&[D::ONE], &exposure)?;
        assert!((actual - expected).abs() < D::new(1, 18));
    }

    let mut scaled = rows.clone();
    for row in &mut scaled {
        row.exposure = &row.exposure * D::from(2);
    }
    let s = fit(&scaled, [D::ZERO], &[D::ZERO], &o)?;
    assert!(matches!(s.optimizer.stop, Stop::Tolerance | Stop::Zero));
    assert!((s.mean(&[D::ONE], &D::ONE)? - D::from(2)).abs() < D::new(1, 22));
    assert!((r.deviance - s.deviance).abs() < D::new(1, 30));
    Ok(())
}

#[test]
fn exact_and_nearly_perfect_fits() -> Test {
    let rows = [row([1], u64::MAX, D::ONE, D::from(u64::MAX))];
    let r = fit(&rows, [D::ZERO], &[D::ONE], &at_start())?;
    assert_eq!(r.optimizer.stop, Stop::Zero);
    assert_eq!(r.deviance, D::ZERO);
    assert_eq!(r.penalty, D::ZERO);
    assert_eq!(r.optimizer.gradient, [D::ZERO]);
    assert_eq!(r.mean(&[D::ONE], &rows[0].exposure)?, D::from(u64::MAX));

    // At count one, scores ±δ with unit exposure give deviance
    // δ² + O(δ³). At zero score and exposure 1±δ the same leading
    // term follows from δ - ln(1+δ). Both predicted means round to 1.
    let rows = [row([1], 1, D::ONE, D::ONE)];
    let delta: D = "1e-300".parse()?;
    let squared: D = "1e-600".parse()?;
    let above: D = format!("1.{}1", "0".repeat(299)).parse()?;
    let below: D = format!("0.{}", "9".repeat(300)).parse()?;
    for (step, t) in [(delta.clone(), above), (-delta, below)] {
        let shifted = fit(&rows, [step.clone()], &[D::ZERO], &at_start())?;
        let offset = [row([1], 1, D::ONE, t.clone())];
        let moved = fit(&offset, [D::ZERO], &[D::ZERO], &at_start())?;
        for r in [shifted, moved] {
            assert_eq!(r.deviance, squared);
            assert_eq!(r.optimizer.value, r.deviance);
            assert_eq!(r.optimizer.gradient[0], &step + &step);
            assert_eq!(r.mean(&[D::ONE], &t)?, D::ONE);
        }
    }
    Ok(())
}

#[test]
fn series_and_direct_evaluation() -> Test {
    let rows = [row([1], 1, D::ONE, D::ONE)];
    for (score, dev, g) in [
        (
            25,
            "6.805083337548296814684113612487292E-2",
            "5.680508333754829681468411361248729E-1",
        ),
        (
            -25,
            "5.760156614280973649034053395664129E-2",
            "-4.423984338571902635096594660433587E-1",
        ),
        (
            50,
            "2.974425414002562936973015756283271E-1",
            "1.297442541400256293697301575628327",
        ),
        (
            -50,
            "2.130613194252668472075990699823609E-1",
            "-7.869386805747331527924009300176391E-1",
        ),
    ] {
        let r = fit(&rows, [D::new(score, 2)], &[D::ZERO], &at_start())?;
        assert_eq!(r.deviance, dev.parse::<D>()?);
        assert_eq!(r.optimizer.gradient, [g.parse::<D>()?]);
    }
    Ok(())
}

#[test]
fn boundary_optimum_and_line_search() -> Test {
    // Every count is zero, so no finite rate minimizes the likelihood.
    let rows = [row([1], 0, D::ONE, D::ONE)];
    let one = Options {
        max_iterations: 1,
        ..at_start()
    };
    let r = fit(&rows, [D::ZERO], &[D::ZERO], &one)?;
    assert_eq!(r.optimizer.iterations, 1);
    assert_eq!(r.optimizer.stop, Stop::Limit);
    assert_eq!(r.optimizer.point, [-D::ONE]);
    assert_eq!(r.optimizer.value, r.deviance);
    assert_eq!(r.optimizer.gradient[0], r.deviance);
    let penalty = fit(&rows, [D::ZERO], &[D::ONE], &Options::default())?;
    assert!(matches!(
        penalty.optimizer.stop,
        Stop::Tolerance | Stop::Zero
    ));
    let mu = penalty.mean(&[D::ONE], &D::ONE)?;
    assert!((&penalty.optimizer.point[0] + mu).abs() < D::new(1, 12));

    let tiny = fit(&rows, [D::from(-MAX_SCORE)], &[D::ZERO], &at_start())?;
    assert!(tiny.deviance > D::ZERO && tiny.deviance.adjusted() < -14_000);
    assert_eq!(tiny.optimizer.gradient[0], tiny.deviance);
    let steep = [row([100_000], 0, D::ONE, D::ONE)];
    let no_step = fit(
        &steep,
        [D::ZERO],
        &[D::ZERO],
        &Options {
            max_line_search: 1,
            ..one.clone()
        },
    )?;
    assert_eq!(no_step.optimizer.stop, Stop::LineSearch);
    assert_eq!(no_step.optimizer.evaluations, 2);
    assert_eq!(no_step.optimizer.point, [D::ZERO]);
    assert_eq!(no_step.deviance, D::from(2));
    assert_eq!(no_step.optimizer.value, no_step.deviance);
    let retried = fit(&steep, [D::ZERO], &[D::ZERO], &one)?;
    assert_eq!(retried.optimizer.iterations, 1);
    assert!(retried.optimizer.evaluations > 2);
    assert!(retried.deviance > D::ZERO && retried.deviance < no_step.deviance);
    Ok(())
}

#[test]
fn validate_exposure_even_at_zero_weight() -> Test {
    use ConversionError::{Invalid, NonFinite, Range};
    let sample = row([1], 1, D::ONE, D::ONE);
    let rows = [sample.clone()];
    let o = at_start();
    let check = |rows: &[Observation<1>]| fit(rows, [D::ZERO], &[D::ZERO], &o);
    let report = check(&rows)?;
    assert_eq!(check(&[]), Err(Invalid));
    let mut late = vec![row([1], 1, D::ZERO, D::ONE); MAX_ROWS + 1];
    late[0] = sample.clone();
    late[MAX_ROWS].exposure = D::ZERO;
    late.push(row([1], 1, D::ZERO, D::NAN));
    assert_eq!(check(&late), Err(Invalid));
    late[MAX_ROWS].exposure = D::ONE;
    assert_eq!(check(&late), Err(NonFinite));
    assert_eq!(check(&[row([1], 1, -D::ONE, D::ONE)]), Err(Invalid));
    assert_eq!(check(&[row([1], 1, D::ZERO, D::ONE)]), Err(Invalid));
    assert_eq!(fit(&rows, [D::ZERO], &[-D::ONE], &o), Err(Invalid));
    assert_eq!(
        fit(
            &rows,
            [D::ZERO],
            &[D::ZERO],
            &Options {
                precision: numkit::Context::MAX_PRECISION - 11,
                ..o.clone()
            }
        ),
        Err(Range)
    );
    #[cfg(target_pointer_width = "64")]
    assert_eq!(
        fit(
            &rows,
            [D::ZERO],
            &[D::ZERO],
            &Options {
                precision: numkit::Context::MAX_PRECISION - 12,
                ..o.clone()
            }
        ),
        Err(Range)
    );
    let past_score = fit(&rows, [D::from(MAX_SCORE + 1)], &[D::ZERO], &o)?;
    assert!(past_score.deviance > D::ZERO);
    assert_eq!(report.mean(&[D::NAN], &D::ONE), Err(NonFinite));
    for (value, error) in [
        (D::ZERO, Invalid),
        (-D::ONE, Invalid),
        (D::NAN, NonFinite),
        (D::INFINITY, NonFinite),
    ] {
        assert_eq!(report.mean(&[D::ONE], &value), Err(error));
        assert_eq!(
            check(&[sample.clone(), row([1], 1, D::ZERO, value)]),
            Err(error)
        );
    }
    for s in ["1e-8200", "1e8200"] {
        let exposure: D = s.parse()?;
        let r = check(&[row([1], 1, D::ONE, exposure.clone())])?;
        assert!(r.deviance > D::ZERO);
        assert_eq!(r.mean(&[D::ONE], &exposure)?, exposure);
    }
    let huge_exposure = D::from_parts(false, 1u8.into(), numkit::MAX_EXPONENT)?;
    assert_eq!(
        fit(
            &[row([1], 1, D::ONE, huge_exposure)],
            [D::from(10)],
            &[D::ZERO],
            &o
        ),
        Err(Range)
    );
    Ok(())
}

#[test]
fn accepts_columns_and_precision_past_former_limits() -> Test {
    // 70 columns (> 64) with count == exposure at β = 0 has exact zero gradient.
    let r = fit(
        &[row([1; 70], 3, D::ONE, D::from(3))],
        [const { D::ZERO }; 70],
        &[const { D::ZERO }; 70],
        &at_start(),
    )?;
    assert_eq!(r.optimizer.stop, Stop::Zero);
    assert_eq!(r.deviance, D::ZERO);
    assert!(r.optimizer.gradient.iter().all(D::is_zero));

    // Precision > 4,096 with exact fit count == exposure.
    let high = Options {
        precision: 4100,
        ..at_start()
    };
    let r = fit(
        &[row([1], 3, D::ONE, D::from(3))],
        [D::ZERO],
        &[D::ZERO],
        &high,
    )?;
    assert_eq!(r.optimizer.stop, Stop::Zero);
    assert_eq!(r.deviance, D::ZERO);
    assert_eq!(r.optimizer.point, [D::ZERO]);
    Ok(())
}

#[test]
fn hourly_event_counts() -> Test {
    // At log rate zero, 8,760 zero counts with exposure 1/8 each
    // contribute exactly 2 * 8760 / 8 to both deviance and gradient.
    let observation = row([1], 0, D::ONE, D::new(125, 3));
    let rows = vec![observation.clone(); 8760];
    let grouped = [Observation {
        weight: D::from(8760),
        ..observation
    }];
    let model = fit(&rows, [D::ZERO], &[D::ZERO], &at_start())?;
    let reference = fit(&grouped, [D::ZERO], &[D::ZERO], &at_start())?;
    assert_eq!(model.active_rows, 8760);
    assert_eq!(reference.active_rows, 1);
    assert_eq!(model.optimizer, reference.optimizer);
    assert_eq!(model.deviance, reference.deviance);
    assert_eq!(model.penalty, reference.penalty);
    assert_eq!(model.deviance, D::from(2190));
    assert_eq!(model.optimizer.gradient, [D::from(2190)]);
    Ok(())
}

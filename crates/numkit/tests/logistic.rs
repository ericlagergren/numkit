//! Weighted Bernoulli regression, analytic fits and high-precision witnesses.
#![cfg(feature = "solve")]

use numkit::{
    ConversionError, Decimal as D,
    fitting::logistic::{MAX_ROWS, MAX_SCORE, Observation, fit},
    lbfgs::{Options, Stop},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn row<const N: usize>(predictors: [i32; N], success: bool, weight: D) -> Observation<N> {
    Observation {
        predictors: predictors.map(D::from),
        success,
        weight,
    }
}

fn at_start() -> Options {
    Options {
        max_iterations: 0,
        gradient_tolerance: D::ZERO,
        ..Options::default()
    }
}

#[test]
fn weighted_intercept_and_repeated_trials() -> Test {
    let rows = [
        row([1], true, D::from(3)),
        row([1], false, D::ONE),
        // Must not evaluate the out-of-range score on a zero-weight row.
        row([100_000], false, D::ZERO),
    ];
    let repeated = [true, true, true, false].map(|y| row([1], y, D::ONE));
    let options = Options {
        precision: 64,
        gradient_tolerance: D::new(1, 24),
        ..Options::default()
    };
    let weighted = fit(&rows, [D::ZERO], &[D::ZERO], &options)?;
    assert_eq!(weighted.active_rows, 2);
    let mut sparse = vec![rows[2].clone(); MAX_ROWS + 2];
    sparse[0] = rows[0].clone();
    sparse[MAX_ROWS + 1] = rows[1].clone();
    assert_eq!(fit(&sparse, [D::ZERO], &[D::ZERO], &options)?, weighted);
    for fit in [weighted, fit(&repeated, [D::ZERO], &[D::ZERO], &options)?] {
        // The optimum is ln(3) and D = -2 (3 ln(3/4) + ln(1/4)).
        let optimum: D = "1.098612288668109691395245236922526".parse()?;
        let deviance: D = "4.498681156950466802304242521795671".parse()?;
        assert!(
            matches!(fit.optimizer.stop, Stop::Zero | Stop::Tolerance),
            "{fit:?}"
        );
        assert!((&fit.optimizer.point[0] - optimum).abs() < D::new(1, 23));
        assert!((&fit.deviance - deviance).abs() < D::new(1, 32));
        assert_eq!(fit.penalty, D::ZERO);
        let (failure, success) = fit.probabilities(&[D::ONE])?;
        assert!((failure - D::new(25, 2)).abs() < D::new(1, 23));
        assert!((success - D::new(75, 2)).abs() < D::new(1, 23));
    }
    Ok(())
}

#[test]
fn objective_and_gradient_at_start() -> Test {
    let rows = [
        row([1, 2], true, D::new(175, 2)),
        row([1, -3], true, D::new(125, 2)),
        row([1, 0], false, D::new(45, 1)),
        row([1, 4], false, D::new(125, 3)),
    ];
    let point = [D::new(-15, 1), D::new(75, 2)];
    let r = fit(
        &rows,
        point.clone(),
        &[D::ZERO, D::new(375, 3)],
        &at_start(),
    )?;
    // Python decimal at 650 places, p=1/(1+exp(-xβ)), evaluating
    // -2Σ w ln(p) for successes and -2Σ w ln(1-p) for failures.
    assert_eq!(r.optimizer.point, point);
    assert_eq!(r.optimizer.stop, Stop::Limit);
    assert_eq!(r.optimizer.evaluations, 1);
    assert_eq!(r.active_rows, rows.len());
    assert_eq!(
        r.deviance,
        "14.09720161423133094132020478956892".parse::<D>()?
    );
    assert_eq!(r.penalty, D::new(2109375, 7));
    assert_eq!(
        r.optimizer.value,
        "14.30813911423133094132020478956892".parse::<D>()?
    );
    assert_eq!(
        r.optimizer.gradient,
        [
            "-2.346333241919317984178390596516776".parse::<D>()?,
            "5.207744201868451547452938028480059".parse::<D>()?,
        ]
    );
    assert_eq!(
        r.probabilities(&rows[3].predictors)?,
        (
            "0.1824255238063563403927828213437518".parse::<D>()?,
            "0.8175744761936436596072171786562482".parse::<D>()?,
        )
    );
    Ok(())
}

#[test]
fn direct_tails_survive_rounded_units() -> Test {
    // Same reference as above, including 200+ spare places for ln(1 + exp(-1000)).
    let small: D = "5.075958897549456765291809479574337e-435".parse()?;
    let loss: D = "1.015191779509891353058361895914867e-434".parse()?;
    for sign in [1, -1] {
        let estimate = |success| {
            fit(
                &[row([sign], success, D::ONE)],
                [D::from(1000)],
                &[D::ZERO],
                &at_start(),
            )
        };
        let r = estimate(sign > 0)?;
        assert_eq!(r.deviance, loss);
        assert_eq!(r.optimizer.gradient[0], -&loss);
        assert_eq!(r.probabilities(&[D::ONE])?, (small.clone(), D::ONE));
        assert_eq!(r.probabilities(&[-D::ONE])?, (D::ONE, small.clone()));
        let wrong = estimate(sign < 0)?;
        assert_eq!(wrong.deviance, D::from(2000));
        assert_eq!(wrong.optimizer.gradient, [D::from(2)]);
    }
    Ok(())
}

#[test]
fn separation_and_rejected_trials() -> Test {
    let separated = [row([1], true, D::ONE)];
    let one = Options {
        max_iterations: 1,
        ..Options::default()
    };
    let r = fit(&separated, [D::ZERO], &[D::ZERO], &one)?;
    assert_eq!(r.optimizer.stop, Stop::Limit);
    assert_eq!(r.optimizer.iterations, 1);
    assert_eq!(r.optimizer.point, [D::ONE]);
    // A quadratic penalty gives a finite optimum satisfying β = 1/(1+exp(β)).
    let r = fit(&separated, [D::ZERO], &[D::ONE], &Options::default())?;
    assert!(matches!(r.optimizer.stop, Stop::Tolerance | Stop::Zero));
    let (failure, _) = r.probabilities(&[D::ONE])?;
    assert!((&r.optimizer.point[0] - failure).abs() < D::new(1, 12));
    let steep = [row([100_000], true, D::ONE)];
    let once = Options {
        max_line_search: 1,
        ..one.clone()
    };
    let no_step = fit(&steep, [D::ZERO], &[D::ZERO], &once)?;
    assert_eq!(no_step.optimizer.stop, Stop::LineSearch);
    assert_eq!(no_step.optimizer.point, [D::ZERO]);
    assert_eq!(no_step.optimizer.evaluations, 2);
    assert_eq!(no_step.optimizer.gradient, [D::from(-100_000)]);
    assert_eq!(no_step.deviance, no_step.optimizer.value);
    let retried = fit(&steep, [D::ZERO], &[D::ZERO], &one)?;
    assert_eq!(retried.optimizer.iterations, 1);
    assert!(retried.optimizer.evaluations > 2);
    assert!(retried.deviance > D::ZERO && retried.deviance < no_step.deviance);
    Ok(())
}

#[test]
fn shape_and_input_guards() -> Test {
    use ConversionError::{Invalid, NonFinite, Range};
    let o = at_start();
    let fit_one = |rows: &[Observation<1>]| fit(rows, [D::ONE], &[D::ZERO], &o);
    assert_eq!(fit_one(&[]), Err(Invalid));
    assert_eq!(fit(&[row([], true, D::ONE)], [], &[], &o), Err(Invalid));
    let data = row([1], true, D::ONE);
    // Even omitted rows beyond the historical boundary must be validated
    // in order, before a later invalid weight or penalty.
    let mut late = vec![row([1], false, D::ZERO); MAX_ROWS + 1];
    late[0] = data.clone();
    late[MAX_ROWS].predictors = [D::NAN];
    late.push(row([1], true, -D::ONE));
    assert_eq!(fit(&late, [D::ZERO], &[-D::ONE], &o), Err(NonFinite));
    assert_eq!(fit_one(&[row([1], true, -D::ONE)]), Err(Invalid));
    assert_eq!(fit_one(&[row([1], false, D::ZERO)]), Err(Invalid));
    assert_eq!(fit_one(&[row([1], false, D::INFINITY)]), Err(NonFinite));
    let rows = [data.clone()];
    assert_eq!(fit(&rows, [D::ONE], &[-D::ONE], &o), Err(Invalid));
    assert_eq!(fit(&rows, [D::ONE], &[D::NAN], &o), Err(NonFinite));
    assert_eq!(fit(&rows, [D::NAN], &[D::ZERO], &o), Err(NonFinite));
    assert_eq!(
        fit(
            &rows,
            [D::ONE],
            &[D::ZERO],
            &Options {
                precision: 0,
                ..o.clone()
            }
        ),
        Err(Range)
    );
    assert_eq!(
        fit(
            &rows,
            [D::ONE],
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
            [D::ONE],
            &[D::ZERO],
            &Options {
                precision: numkit::Context::MAX_PRECISION - 12,
                ..o.clone()
            }
        ),
        Err(Range)
    );
    let mut invalid = data.clone();
    invalid.weight = D::ZERO;
    invalid.predictors = [D::NAN];
    assert_eq!(fit_one(&[data, invalid]), Err(NonFinite));

    let reported = fit_one(&rows)?;
    assert_eq!(reported.probabilities(&[D::NAN]), Err(NonFinite));
    let tiny: D = "1e-8200".parse()?;
    let wide_small: D = format!("0.{}", "1".repeat(4097)).parse()?;
    for x in [tiny.clone(), wide_small] {
        let start = [x];
        let _ = reported.probabilities(&start)?;
        let _ = fit(&rows, start, &[D::ZERO], &o)?;
    }
    let big: D = "1e8200".parse()?;
    let big_weight = fit(
        &[Observation {
            predictors: [D::ONE],
            success: true,
            weight: big.clone(),
        }],
        [D::ZERO],
        &[D::ZERO],
        &o,
    )?;
    assert!(big_weight.deviance > D::ZERO);
    // Large |score| whose exp(-|score|) genuinely underflows still gives Range.
    assert_eq!(
        reported.probabilities(core::array::from_ref(&big)),
        Err(Range)
    );
    assert_eq!(fit(&rows, [big], &[D::ZERO], &o), Err(Range));
    for sign in [1, -1] {
        let past = sign * (MAX_SCORE + 1);
        let inside = fit_one(&[row([past], sign > 0, D::ONE)])?;
        assert!(inside.deviance > D::ZERO && inside.deviance.adjusted() < -14_000);
        let (fail, succ) = reported.probabilities(&[D::from(past)])?;
        assert!(fail > D::ZERO && succ > D::ZERO);
    }
    // Truly underflowing exponential still reports Range.
    let huge = D::from(3_000_000_000_000_000_000i64);
    assert_eq!(
        fit(
            &[Observation {
                predictors: [huge.clone()],
                success: true,
                weight: D::ONE,
            }],
            [D::ONE],
            &[D::ZERO],
            &o
        ),
        Err(Range)
    );
    assert_eq!(reported.probabilities(&[huge]), Err(Range));
    Ok(())
}

#[test]
fn maximum_columns_and_zero_gradient() -> Test {
    let mut rows = vec![row([1; 64], false, D::ZERO); MAX_ROWS];
    rows[0].weight = D::ONE;
    rows[MAX_ROWS - 1].weight = D::ONE;
    rows[MAX_ROWS - 1].success = true;
    let r = fit(
        &rows,
        [const { D::ZERO }; 64],
        &[const { D::ZERO }; 64],
        &at_start(),
    )?;
    assert_eq!(r.active_rows, 2);
    assert_eq!(r.optimizer.stop, Stop::Zero);
    assert_eq!(r.optimizer.iterations, 0);
    assert_eq!(r.optimizer.evaluations, 1);
    assert!(r.optimizer.gradient.iter().all(D::is_zero));
    Ok(())
}

#[test]
fn accepts_columns_and_precision_past_former_limits() -> Test {
    // 70 columns (> 64) with balanced outcomes have exact zero gradient at 0.
    let rows = [row([1; 70], false, D::ONE), row([1; 70], true, D::ONE)];
    let r = fit(
        &rows,
        [const { D::ZERO }; 70],
        &[const { D::ZERO }; 70],
        &at_start(),
    )?;
    assert_eq!(r.optimizer.stop, Stop::Zero);
    assert_eq!(r.optimizer.iterations, 0);
    assert!(r.optimizer.gradient.iter().all(D::is_zero));

    // Precision > 4,096 with balanced outcomes has exact optimum 0.
    let high = Options {
        precision: 4100,
        ..at_start()
    };
    let r = fit(
        &[row([1], false, D::ONE), row([1], true, D::ONE)],
        [D::ZERO],
        &[D::ZERO],
        &high,
    )?;
    assert_eq!(r.optimizer.stop, Stop::Zero);
    assert_eq!(r.optimizer.point, [D::ZERO]);
    Ok(())
}

#[test]
fn hourly_balanced_binary_outcomes() -> Test {
    // An intercept-only model with 4,380 successes and as many failures
    // has log odds zero and deviance 17,520 ln(2).
    let rows: Vec<_> = (0..8760).map(|i| row([1], i % 2 == 0, D::ONE)).collect();
    let grouped = [true, false].map(|y| row([1], y, D::from(4380)));
    let options = Options {
        precision: 12,
        ..Options::default()
    };
    let model = fit(&rows, [D::ZERO], &[D::ZERO], &options)?;
    let reference = fit(&grouped, [D::ZERO], &[D::ZERO], &options)?;
    assert_eq!(model.active_rows, 8760);
    assert_eq!(reference.active_rows, 2);
    assert_eq!(model.optimizer, reference.optimizer);
    assert_eq!(model.deviance, reference.deviance);
    assert_eq!(model.penalty, reference.penalty);
    assert_eq!(model.optimizer.point, [D::ZERO]);
    assert_eq!(model.optimizer.gradient, [D::ZERO]);
    assert_eq!(model.optimizer.stop, Stop::Zero);
    assert_eq!(model.deviance, "12143.9386034".parse::<D>()?);
    Ok(())
}

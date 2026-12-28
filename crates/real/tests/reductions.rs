//! Caller-controlled reduction, work accounting and independent Arb bounds.
use numkit::{ConversionError, Decimal as D, MAX_EXPONENT};
use numkit_real::{
    Accuracy, Bounds, DecimalReal as Real, Limits, RealError, ReductionLimits, Stop,
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn single_pass(p: usize) -> Limits {
    Limits {
        initial_precision: p,
        ..Limits::new(p)
    }
}

fn tolerance() -> Accuracy {
    Accuracy::relative(D::new(1, 35))
}

#[test]
fn outward_arb_references() -> Test {
    let mut rows = 0;
    for line in include_str!("reductions.txt")
        .lines()
        .filter(|s| !s.starts_with('#'))
    {
        let mut fields = line.split_whitespace();
        let name = fields.next().ok_or("operation")?;
        let mut decimal = || -> Test<D> { Ok(fields.next().ok_or("missing value")?.parse()?) };
        let x = decimal()?;
        let reference = Bounds::new(decimal()?, decimal()?)?;
        assert!(fields.next().is_none());
        let input = Real::try_from(x.clone())?;
        let expr = match name {
            "exp" => input.exp(),
            "sinh" => input.sinh(),
            "cosh" => input.cosh(),
            "sin" => input.sin(),
            "cos" => input.cos(),
            "tan" => input.tan(),
            "ln" => input.ln(),
            _ => return Err("unknown operation".into()),
        };
        let limits = single_pass(128);
        let policy = ReductionLimits {
            max_halvings: 134,
            max_square_roots: 80,
            max_steps: 134,
        };
        let report = expr.evaluate_with_reductions(tolerance(), limits, policy);
        let (h, r) = (report.halvings, report.square_roots);
        println!(
            "{name}({x:e}) {h} halvings {r} roots {} terms",
            report.evaluation.work.terms
        );
        let default = expr.evaluate(tolerance(), limits);
        if name == "ln" {
            assert_eq!(default, report.evaluation);
            let required = if x.adjusted() == MAX_EXPONENT { 63 } else { 62 };
            assert_eq!((h, r), (0, required));
            let short = ReductionLimits {
                max_square_roots: required as u32 - 1,
                ..policy
            };
            let early = expr.evaluate_with_reductions(tolerance(), limits, short);
            assert_eq!(early.evaluation.stop, Stop::Error(RealError::Limit));
            assert_eq!(early.square_roots, required - 1);
        } else {
            assert_eq!(default.stop, Stop::Error(RealError::Limit));
            let required = match x.adjusted() {
                9 => 33,   // 2^32
                18 => 61,  // 2^60
                40 => 134, // 10^40
                _ => return Err("unexpected argument".into()),
            };
            assert_eq!((h, r), (required, 0));
        }
        if name == "sin" && x.adjusted() == 40 {
            let adaptive = ReductionLimits {
                max_steps: 4 * 134,
                ..policy
            };
            let run = expr.evaluate_with_reductions(tolerance(), Limits::new(128), adaptive);
            assert_eq!(run.evaluation.stop, Stop::Satisfied);
            assert_eq!(run.evaluation.passes, 4);
            assert_eq!(run.halvings, 4 * 134);
            assert!(run.evaluation.result()?.encloses(reference.clone()));
        }
        assert!(report.evaluation.result()?.encloses(reference), "{line}");
        rows += 1;
    }
    assert_eq!(rows, 22);
    Ok(())
}

#[test]
fn zero_steps_and_ambiguous_boundaries() -> Test {
    let reduced = ReductionLimits {
        max_halvings: 0,
        max_square_roots: 0,
        max_steps: 0,
    };
    let half = Real::try_from(D::new(5, 1))?;
    for expr in [
        half.clone().sin(),
        (-&half).exp(),
        half.ln(),
        Real::try_from(D::new(15, 1))?.ln(),
        Real::from(2).sqrt(),
    ] {
        let run = expr.evaluate_with_reductions(tolerance(), Limits::new(64), reduced);
        assert_eq!(run.evaluation.stop, Stop::Satisfied);
        assert_eq!((run.halvings, run.square_roots), (0, 0));
    }
    let limits = Limits {
        initial_precision: 1,
        ..Limits::new(64)
    };
    // At p=1 the first input rounds to [1, 2]. The second expression
    // loses the low digits to cancellation. Both exact arguments fit.
    let x = Real::try_from(D::new(14, 1))?.ln();
    let y = (Real::try_from(D::new(104, 1))? - Real::from(10)).cos();
    for expr in [x, y] {
        let run = expr.evaluate_with_reductions(tolerance(), limits, reduced);
        assert!(run.evaluation.passes > 1);
        assert_eq!(run.evaluation.stop, Stop::Satisfied);
        assert_eq!((run.halvings, run.square_roots), (0, 0));
    }
    for expr in [Real::from(1).exp(), Real::from(2).ln()] {
        let run = expr.evaluate_with_reductions(tolerance(), single_pass(16), reduced);
        assert_eq!(run.evaluation.stop, Stop::Error(RealError::Limit));
        let blocked = ReductionLimits {
            max_steps: 0,
            ..ReductionLimits::default()
        };
        let run = expr.evaluate_with_reductions(tolerance(), single_pass(16), blocked);
        assert_eq!(run.evaluation.stop, Stop::Work);
        assert_eq!((run.halvings, run.square_roots), (0, 0));
    }
    Ok(())
}

#[test]
fn aggregate_includes_both_kernels_and_retries_but_excludes_cache_hits() {
    let x = Real::from(4).exp();
    let expr = &x + &x + Real::from(2).ln();
    let policy = ReductionLimits {
        max_halvings: 3,
        max_square_roots: 1,
        max_steps: 4,
    };
    let first = expr.evaluate_with_reductions(tolerance(), single_pass(16), policy);
    assert_eq!(first.evaluation.stop, Stop::Precision);
    assert_eq!((first.halvings, first.square_roots), (3, 1));
    let mut short = policy;
    short.max_steps = 7;
    let interrupted = expr.evaluate_with_reductions(tolerance(), Limits::new(64), short);
    assert_eq!((interrupted.halvings, interrupted.square_roots), (6, 1));
    assert_eq!(interrupted.evaluation.stop, Stop::Work);
    assert_eq!(interrupted.evaluation.passes, 2);
    assert!(first.evaluation.bounds.is_some());
    assert_eq!(interrupted.evaluation.bounds, first.evaluation.bounds);
    assert_eq!(interrupted.evaluation.result(), Err(RealError::Limit));
    let full = ReductionLimits {
        max_steps: 12,
        ..policy
    };
    let run = expr.evaluate_with_reductions(tolerance(), Limits::new(64), full);
    assert_eq!((run.halvings, run.square_roots), (9, 3));
    assert_eq!(run.evaluation.stop, Stop::Satisfied);
    assert_eq!(run.evaluation, expr.evaluate(tolerance(), Limits::new(64)));
}

#[test]
fn default_log_limit_retries_wide_positive_inputs() -> Test {
    let tiny = Real::try_from(D::from_parts(false, 1u8.into(), -MAX_EXPONENT)?)?;
    let expr = (tiny + (Real::try_from(D::new(11, 1))? - Real::from(1)) * Real::from(20)).ln();
    let goal = Accuracy::absolute(D::new(1, 10));
    // The first pass encloses the input from tiny to above one. After
    // 64 square roots the lower endpoint still moves, from 0.7 to 0.8,
    // but the upper endpoint stays at 2. This used to stop with Limit.
    let first =
        expr.evaluate_with_reductions(goal.clone(), Limits::new(1), ReductionLimits::default());
    assert_eq!(first.square_roots, 64);
    assert_eq!(first.evaluation.stop, Stop::Precision);
    assert_eq!(first.evaluation.result(), Err(RealError::Unresolved));
    let limits = Limits {
        initial_precision: 1,
        ..Limits::new(32)
    };
    let run = expr.evaluate(goal, limits);
    assert_eq!(run.precision, 16);
    // ln(2 + tiny) differs from ln(2) by less than tiny/2.
    assert!(run.result()?.encloses(Bounds::new(
        "0.69314718055994530".parse()?,
        "0.69314718055994532".parse()?,
    )?));
    Ok(())
}

#[test]
fn stalls_retries_and_errors_are_accounted_for() -> Test {
    let expr = Real::from(2).ln();
    let policy = ReductionLimits {
        max_square_roots: u32::MAX,
        ..ReductionLimits::default()
    };
    let coarse = expr.evaluate_with_reductions(tolerance(), Limits::new(1), policy);
    assert_eq!(coarse.evaluation.stop, Stop::Precision);
    assert_eq!(coarse.square_roots, 2);
    let limits = Limits {
        initial_precision: 1,
        ..Limits::new(64)
    };
    let run = expr.evaluate_with_reductions(tolerance(), limits, policy);
    assert_eq!(run.evaluation.stop, Stop::Satisfied);
    assert_eq!(run.square_roots, run.evaluation.passes + 1);
    assert_eq!(run.evaluation, expr.evaluate(tolerance(), limits));
    let invalid = expr.evaluate_with_reductions(Accuracy::absolute(D::NAN), limits, policy);
    assert_eq!(
        invalid.evaluation.stop,
        Stop::Error(RealError::Arithmetic(ConversionError::Invalid))
    );
    assert_eq!((invalid.halvings, invalid.square_roots), (0, 0));
    let huge = Real::try_from(D::from_parts(false, 1u8.into(), MAX_EXPONENT)?)?.sin();
    let tiny = ReductionLimits {
        max_halvings: u32::MAX,
        max_steps: 2,
        ..policy
    };
    let run = huge.evaluate_with_reductions(tolerance(), limits, tiny);
    assert_eq!(run.evaluation.stop, Stop::Work);
    assert_eq!((run.halvings, run.square_roots), (2, 0));
    assert_eq!(run.evaluation.work.terms, 0);
    Ok(())
}

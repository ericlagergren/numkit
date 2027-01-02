//! Cooperative work slices preserve the position and result of a finite pass.

use std::fmt::Debug;

use numkit::{
    ConversionError, Decimal, FloatContext, Rational, Rounding, Status, binary,
    real::{Evaluator, Progress, Real, RealEndpoint, RealError},
};

type Test = Result<(), Box<dyn std::error::Error>>;

const fn charged(p: Progress) -> usize {
    p.nodes_evaluated + p.reductions + p.series_terms
}

fn same_result<T: RealEndpoint + Debug>(
    actual: &Evaluator<T>,
    expected: &Evaluator<T>,
    target: T::Context,
) -> Test {
    assert_eq!(actual.bounds(), expected.bounds());
    assert_eq!(actual.try_sign(), expected.try_sign());
    if let (Some(a), Some(b)) = (actual.bounds(), expected.bounds()) {
        let (lo, hi) = a.as_bounds();
        let (blo, bhi) = b.as_bounds();
        assert_eq!(lo.is_sign_negative(), blo.is_sign_negative());
        assert_eq!(hi.is_sign_negative(), bhi.is_sign_negative());
    }
    for mode in [Rounding::Floor, Rounding::Ceiling, Rounding::HalfEven] {
        let mut cx = target.with_rounding(mode);
        cx.raise(Status::ROUNDED);
        let a = actual.try_round_with(&cx);
        let b = expected.try_round_with(&cx);
        assert_eq!(a, b);
        assert_eq!(cx.status(), Status::ROUNDED);
        if let (Ok(Some(a)), Ok(Some(b))) = (a, b) {
            assert_eq!(a.is_sign_negative(), b.is_sign_negative());
        }
    }
    Ok(())
}

fn schedules<T: RealEndpoint + Debug>(
    label: &str,
    expr: Real<T>,
    target: T::Context,
    terminal: Option<RealError>,
) -> Test {
    let mut expected = expr.evaluator();
    assert_eq!(expected.step().err(), terminal, "{label}");
    let cost = charged(expected.progress());
    assert!(cost > 1, "{label}");

    for pattern in [&[1][..], &[3, 0, 7, 2, 1, 0, 5][..]] {
        let mut eval = expr.evaluator();
        let mut consumed = 0;
        for units in pattern.iter().copied().cycle().take(4 * cost) {
            consumed = (consumed + units).min(cost);
            let outcome = eval.step_with_budget(units);
            assert_eq!(charged(eval.progress()), consumed, "{label}");
            if consumed == cost {
                assert_eq!(outcome, terminal.map_or(Ok(true), Err), "{label}");
                break;
            }
            assert_eq!(outcome, Ok(false), "{label}");
            assert!(eval.bounds().is_none(), "{label}");
            assert_eq!(eval.try_sign()?, None, "{label}");
            let snapshot = eval.progress();
            assert_eq!(eval.step_with_budget(0), Ok(false), "{label}");
            assert_eq!(snapshot, eval.progress(), "{label}");
        }
        assert_eq!(eval.progress(), expected.progress(), "{label}");
        same_result(&eval, &expected, target)?;
        if let Some(error) = terminal {
            assert_eq!(eval.step_with_budget(0), Err(error));
            assert_eq!(eval.progress(), expected.progress());
        }
    }
    Ok(())
}

fn both_radices<T: RealEndpoint + Debug>(target: T::Context) -> Test {
    let r = Real::<T>::from;
    let thirds = Real::<T>::from(Rational::new(1, 3)?);
    let angle = r(100) + thirds.clone();
    let shared = angle.clone().sin() + angle.cos();
    let hyperbolic = r(3);
    let power_exponent = |n| Real::from(Rational::from_integer(n));
    let positive = r(3).pow(power_exponent((1 << 33) + 19));
    let negative = -r(3).pow(power_exponent(-((1 << 100) + 19)));
    let mut tiny = negative.evaluator();
    tiny.step()?;
    assert!(
        tiny.try_round_with(&target.with_rounding(Rounding::Ceiling))?
            .is_some_and(|x| x.is_zero() && x.is_sign_negative())
    );
    let inexact_root = r(3).pow(Real::from(Rational::new((1 << 40) + 1, 2)?));
    let ratio = Real::<T>::from(Rational::new(1, 40)?);
    for (label, expr) in [
        ("paired circular with nested pi", &shared * &shared),
        (
            "paired hyperbolic",
            hyperbolic.clone().sinh() + hyperbolic.cosh(),
        ),
        ("exp reductions", r(12).exp()),
        ("ln reductions", r(171).ln()),
        (
            "logarithm of two irrational values",
            r(3).sqrt().log(r(2).sqrt()),
        ),
        ("power via exp and ln", r(3).pow(r(2).sqrt())),
        ("power with wide positive exponent", positive),
        ("power with wide negative exponent", negative),
        ("wide power of a directed irrational root", inexact_root),
        ("inverse circular endpoints and pi", -r(3).atan()),
        (
            "polar rectangle",
            (-thirds.clone()).atan2(-thirds.clone().exp()),
        ),
        (
            "inverse hyperbolic with nested logs",
            thirds.clone().asinh() + r(3).acosh(),
        ),
        ("shifted logarithm", r(3).ln_1p()),
        ("shifted exponential", thirds.clone().exp_m1()),
        ("Gaussian central series", thirds.erf()),
        ("Gaussian tail and continued fraction", r(13).normal_sf()),
        ("nested quantile bracket", ratio.normal_isf()),
        ("signed zero", Real::<T>::from_exact(-T::ZERO)?.atan()),
    ] {
        schedules(label, expr, target, None)?;
    }
    schedules(
        "domain failure after a series",
        r(2).exp().asin(),
        target,
        Some(RealError::Domain),
    )?;
    schedules(
        "range failure inside powering",
        r(3).pow(power_exponent(1 << 100)),
        target,
        Some(RealError::Arithmetic(ConversionError::Range)),
    )
}

fn precision_and_drop<T: RealEndpoint + Debug>() -> Test {
    let point = Real::<T>::from(100).sin();
    let same = T::Context::new(16)?.with_rounding(Rounding::Floor);
    let high = T::Context::new(64)?.with_rounding(Rounding::Ceiling);

    let mut first = point.evaluator();
    first.step()?;
    let mut resumed = point.evaluator();
    assert!(!resumed.step_with_budget(5)?);
    resumed.refine_with(&same)?;
    same_result(&resumed, &first, same)?;
    assert_eq!(resumed.progress(), first.progress());

    let mut replaced = point.evaluator();
    assert!(!replaced.step_with_budget(5)?);
    let low = replaced.progress();
    replaced.refine_with(&high)?;
    let mut fresh = point.evaluator();
    fresh.refine_with(&high)?;
    same_result(&replaced, &fresh, high)?;
    assert_eq!(replaced.progress().passes, 2);
    assert_eq!(replaced.progress().nodes_evaluated, 3);
    assert_eq!(
        replaced.progress().series_terms - low.series_terms,
        fresh.progress().series_terms
    );

    // Interrupt the next pass while the previous certified bounds remain
    // available, including for rounding in independent destination modes.
    assert!(!resumed.step_with_budget(5)?);
    same_result(&resumed, &first, same)?;
    resumed.refine_with(&high)?;
    first.refine_with(&high)?;
    same_result(&resumed, &first, high)?;

    for units in [0, 2, 9] {
        let mut eval = point.evaluator();
        assert!(!eval.step_with_budget(units)?);
        assert!(eval.bounds().is_none());
        drop(eval);
    }
    let mut restarted = point.evaluator();
    restarted.refine_with(&high)?;
    same_result(&restarted, &fresh, high)
}

#[test]
fn resumption_decimal() -> Test {
    both_radices::<Decimal>(numkit::Context::new(5)?.with_exponents(-10, 10)?)?;
    precision_and_drop::<Decimal>()
}

#[test]
fn resumption_binary() -> Test {
    both_radices::<binary::Float>(binary::Context::new(5)?.with_exponents(-10, 10)?)?;
    precision_and_drop::<binary::Float>()
}

#[cfg(all(target_arch = "x86_64", target_os = "linux"))]
#[test]
fn small_thread_stacks() -> Test {
    let check = |stack, expression: fn() -> Result<Real<Decimal>, RealError>| -> Test {
        std::thread::Builder::new()
            .stack_size(stack)
            .spawn(move || -> Result<(), RealError> {
                let x = expression()?;
                let mut whole = x.evaluator();
                whole.step()?;
                let mut paused = x.evaluator();
                assert!(!paused.step_with_budget(4)?);
                paused.step()?;
                assert_eq!(paused.bounds(), whole.bounds());
                assert_eq!(paused.progress(), whole.progress());
                Ok(())
            })?
            .join()
            .map_err(|_| "small-stack evaluator thread panicked")??;
        Ok(())
    };
    // Leave room for the test harness and compiler instrumentation.
    check(56 << 10, || Ok(Real::from(2).exp()))?;
    check(96 << 10, || {
        Ok(Real::from(Rational::new(1, 40)?).normal_isf())
    })
}

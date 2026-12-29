//! Direct hyperbolic bounds across the two real radices and decimal interval kernels.
use numkit::{
    Ball, Context, Decimal as D, Decoration, ExtendedInterval as E, FloatContext, MAX_EXPONENT,
    Rounding, Status,
    binary::{self, Float},
    real::{
        Accuracy, Bounds, DecimalReal, Limits, Real, RealEndpoint, RealError, RealSet,
        ReductionLimits, SetImage, Stop,
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn defined<T>(image: SetImage<T>) -> Result<Bounds<T>, RealError> {
    match image {
        SetImage::Defined(bounds) => Ok(bounds),
        _ => Err(RealError::Domain),
    }
}

fn symmetric<T: RealEndpoint>(x: T, p: usize, op: &str) -> Result<Bounds<T>, RealError> {
    let input = RealSet::from(Ball::new(T::ZERO, x)?);
    defined(match op {
        "sinh" => input.sinh_at(p)?,
        "cosh" => input.cosh_at(p)?,
        "tanh" => input.tanh_at(p)?,
        _ => return Err(RealError::Domain),
    })
}

#[test]
fn directed_mpfr_at_reduction_boundaries() -> Test {
    let mut count = 0;
    for line in include_str!("hyperbolic.txt").lines() {
        let mut fields = line.split_whitespace();
        let [op, arg, lower, upper] = [(); 4].map(|_| fields.next().unwrap_or_default());
        let x = arg.parse::<D>()?;
        let lo = lower.parse::<D>()?;
        let hi = upper.parse::<D>()?;
        let reference = Bounds::new(lo.clone(), hi.clone())?;

        // Both endpoint types represent the original argument exactly.
        let decimal = symmetric(x.clone(), 34, op)?;
        let binary = symmetric(x.to_rational()?.to_binary_exact()?, 112, op)?;
        let (a, b) = binary.into_bounds();
        for y in [
            decimal,
            Bounds::new(a.to_decimal_exact()?, b.to_decimal_exact()?)?,
        ] {
            let (l, h) = y.into_bounds();
            assert!(h >= hi, "{line}");
            if op == "cosh" {
                assert_eq!(l, D::ONE, "{line}");
            } else {
                assert_eq!(l, -h, "{line}");
            }
        }

        // At p = 18, the Real tail certificate starts at 36. Compare
        // both ends with MPFR below, at and above this boundary.
        if op == "tanh" && x >= D::from(35) {
            let binary = x.to_rational()?.to_binary_exact()?;
            let (l, h) =
                defined(RealSet::from(Bounds::singleton(binary)?).tanh_at(18)?)?.into_bounds();
            for y in [
                defined(RealSet::from(Bounds::singleton(x.clone())?).tanh_at(18)?)?,
                Bounds::new(l.to_decimal_exact()?, h.to_decimal_exact()?)?,
            ] {
                assert!(y.encloses(reference.clone()), "{line}");
                assert!(!y.is_singleton());
            }
        }
        let point = DecimalReal::try_from(x.clone())?;
        let input = Bounds::singleton(x.clone())?;
        let ball = Ball::new(x.clone(), D::ZERO)?;
        let ray = E::new(Some(x), None);
        let mut cx = Context::new(16)?;
        let (expr, interval, image, extended) = match op {
            "sinh" => (
                point.sinh(),
                input.sinh_with(&mut cx)?,
                ball.sinh_with(&mut cx)?,
                ray.sinh_with(&mut cx)?,
            ),
            "cosh" => (
                point.cosh(),
                input.cosh_with(&mut cx)?,
                ball.cosh_with(&mut cx)?,
                ray.cosh_with(&mut cx)?,
            ),
            "tanh" => (
                point.tanh(),
                input.tanh_with(&mut cx)?,
                ball.tanh_with(&mut cx)?,
                ray.tanh_with(&mut cx)?,
            ),
            _ => return Err("unknown operation".into()),
        };
        assert!(expr.enclose(16)?.encloses(reference.clone()), "{line}");
        assert!(interval.encloses(reference), "{line}");
        assert!(image.contains(&lo) && image.contains(&hi), "{line}");
        let (left, _) = interval.into_bounds();
        let right = (op == "tanh").then_some(D::ONE);
        assert_eq!(
            extended,
            E::new(Some(left), right).weaken(Decoration::Dac),
            "{line}"
        );
        count += 1;
    }
    assert_eq!(count, 24);
    Ok(())
}

// The two larger magnitudes have the same upward rounding at these
// precisions. The exact half stays distinct in either radix.
fn check_rounded<T: RealEndpoint + core::fmt::Debug>(p: usize, next: T) -> Test {
    let half = T::from(0.5);
    let a = T::from(0.5009765625);
    let b = T::from(0.501953125);
    for (lo, hi, left, right) in [
        (a.clone(), b.clone(), next.clone(), next.clone()),
        (a.clone(), half.clone(), next.clone(), half.clone()),
        (half.clone(), b, half, next.clone()),
    ] {
        let x = RealSet::from(Bounds::new(-lo, hi)?);
        let expected = Bounds::new(-left.clone(), right.clone())?;
        assert_eq!(defined(x.bounds_at(p)?)?, expected);
        let lhs = RealSet::from(Bounds::singleton(left)?);
        let rhs = RealSet::from(Bounds::singleton(right)?);
        for f in [RealSet::sinh_at, RealSet::tanh_at] {
            let (_, lower_magnitude) = defined(f(&lhs, p)?)?.into_bounds();
            let (_, upper) = defined(f(&rhs, p)?)?.into_bounds();
            assert_eq!(defined(f(&x, p)?)?, Bounds::new(-lower_magnitude, upper)?);
        }
        let far = RealSet::from(Bounds::singleton(next.clone())?);
        let (_, upper) = defined(far.cosh_at(p)?)?.into_bounds();
        assert_eq!(defined(x.cosh_at(p)?)?, Bounds::new(T::ONE, upper)?);
    }

    let zero = RealSet::from(Bounds::new(-T::ZERO, T::ZERO)?);
    for image in [zero.sinh_at(p)?, zero.tanh_at(p)?] {
        let (lo, hi) = defined(image)?.into_bounds();
        assert!(lo.is_zero() && lo.is_sign_negative());
        assert!(hi.is_zero() && !hi.is_sign_negative());
    }
    assert_eq!(defined(zero.cosh_at(p)?)?, Bounds::singleton(T::ONE)?);
    Ok(())
}

#[test]
fn symmetry_is_decided_on_outward_bounds() -> Test {
    check_rounded(2, D::new(51, 2))?;
    check_rounded(3, Float::from(0.625))
}

#[test]
fn large_tanh_needs_no_series_or_reduction() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let policy = ReductionLimits {
            max_halvings: 0,
            max_steps: 0,
            ..ReductionLimits::default()
        };
        for p in [1, 8, 18, 64] {
            let limits = Limits {
                initial_precision: p,
                max_terms: 0,
                ..Limits::new(p)
            };
            let tolerance = T::unit(i64::try_from(p)?)?;
            let huge = T::unit(-MAX_EXPONENT)?;
            for magnitude in [T::from(2 * p), huge.clone()] {
                for negative in [true, false] {
                    let input = if negative {
                        -magnitude.clone()
                    } else {
                        magnitude.clone()
                    };
                    let x = Real::from_exact(input)?.tanh();
                    let report = x.evaluate_with_reductions(
                        Accuracy::absolute(tolerance.clone()),
                        limits,
                        policy,
                    );
                    assert_eq!(report.halvings, 0);
                    assert_eq!(report.evaluation.work.terms, 0);
                    let bounds = report.evaluation.result()?;
                    let mut cx = T::Context::new(p)?;
                    assert_eq!(bounds.width_with(&mut cx)?, tolerance);
                    assert!(bounds.contains(if negative { -T::ONE } else { T::ONE }));
                    assert!(!bounds.is_singleton());
                }
            }
            let x = Real::from_exact(huge.clone())?.tanh();
            let mut cx = T::Context::new(p)?;
            assert!(x.enclose(p)?.width_with(&mut cx)? <= tolerance);
            let symmetric = symmetric(huge.clone(), p, "tanh")?;
            assert_eq!(symmetric, Bounds::new(-T::ONE, T::ONE)?);
            let asymmetric = RealSet::from(Bounds::new(T::ZERO, huge)?);
            assert_eq!(
                defined(asymmetric.tanh_at(p)?)?,
                Bounds::new(T::ZERO, T::ONE)?
            );
            let below = Real::<T>::from_exact(T::from(2 * p - 1))?.tanh();
            let failure =
                below.evaluate_with_reductions(Accuracy::absolute(tolerance), limits, policy);
            assert_eq!(failure.evaluation.stop, Stop::Error(RealError::Limit));
        }
        Ok(())
    }
    check::<D>()?;
    check::<Float>()
}

#[test]
fn a_tail_bound_touching_one_does_not_certify_rounding_down() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>(mut cx: T::Context) -> Test {
        cx = cx.with_rounding(Rounding::Down);
        cx.raise(Status::CLAMPED);
        for sign in [-1, 1] {
            let x = Real::<T>::from(sign * 10_000).tanh();
            assert_eq!(x.round_with(&cx, 32), Err(RealError::Unresolved));
            assert_eq!(cx.status(), Status::CLAMPED);
        }
        Ok(())
    }
    check::<D>(Context::new(3)?.with_exponents(-2, 3)?)?;
    check::<Float>(binary::Context::new(3)?.with_exponents(-2, 3)?)
}

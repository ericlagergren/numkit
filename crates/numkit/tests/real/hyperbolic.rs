//! Direct hyperbolic bounds across the two real radices and decimal interval kernels.
use numkit::{
    Ball, Context, Decimal as D, Decoration, ExtendedInterval as E,
    binary::Float,
    real::{Bounds, DecimalReal, RealEndpoint, RealError, RealSet, SetImage},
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

//! Measured gamma probabilities and independent density integrals.

use numkit::{
    Ball, Context, Decimal as D,
    real::{Bounds, DecimalSet as RealSet, PartialRange, RealError, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(x) => Ok(x),
        other => Err(format!("expected defined image, got {other:?}").into()),
    }
}

#[test]
fn integrated_density_references() -> Result {
    let mut count = 0;
    for row in include_str!("gamma.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let n = fields.next().ok_or("missing shape")?.parse()?;
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("incomplete row")?.parse()?) };
        let x = read()?;
        let p = Bounds::new(read()?, read()?)?;
        let q = Bounds::new(read()?, read()?)?;
        assert!(fields.next().is_none());
        let point = RealSet::from(Bounds::singleton(x.clone())?);
        for digits in [7, 34, 68] {
            let mut cx = Context::new(digits)?;
            let lower = defined(point.gamma_p_at(n, digits)?)?;
            let upper = defined(point.gamma_q_at(n, digits)?)?;
            assert!(lower.add_with(&upper, &mut cx)?.contains(D::ONE));
            let tolerance = D::new(4, digits as i32 - 1);
            for (got, target) in [(lower, &p), (upper, &q)] {
                assert!(got.encloses(target.clone()), "n={n}, x={x}, p={digits}");
                let (lo, hi) = got.as_bounds();
                assert!(*lo > D::ZERO && *hi <= D::ONE);
                let width = got.width_with(&mut cx)?;
                assert!(width <= cx.mul(hi, &tolerance));
                count += 1;
            }
        }
    }
    assert_eq!(count, 27 * 2 * 3);
    Ok(())
}

#[test]
fn measured_ranges_straddle_the_series_cutoff() -> Result {
    let x = D::new(639, 1);
    let y = D::new(641, 1);
    let interval = RealSet::from(Bounds::new(x.clone(), y.clone())?);
    let ball = RealSet::from(Ball::new(D::from(64), D::new(1, 1))?);
    let left = RealSet::from(Bounds::singleton(x)?);
    let right = RealSet::from(Bounds::singleton(y)?);
    let p_lo = defined(left.gamma_p_at(64, 16)?)?.into_bounds().0;
    let p_hi = defined(right.gamma_p_at(64, 16)?)?.into_bounds().1;
    let q_lo = defined(right.gamma_q_at(64, 16)?)?.into_bounds().0;
    let q_hi = defined(left.gamma_q_at(64, 16)?)?.into_bounds().1;
    let p = SetImage::Defined(Bounds::new(p_lo, p_hi)?);
    let q = SetImage::Defined(Bounds::new(q_lo, q_hi)?);
    for input in [interval, ball] {
        assert_eq!(input.gamma_p_at(64, 16)?, p);
        assert_eq!(input.gamma_q_at(64, 16)?, q);
    }
    Ok(())
}

#[test]
fn coverage_uses_the_original_measurement() -> Result {
    let zero = Bounds::singleton(D::ZERO)?;
    let one = Bounds::singleton(D::ONE)?;
    let touch = RealSet::from(Ball::new(-D::ONE, D::ONE)?);
    let p = SetImage::Partial(PartialRange::Bounded(zero.clone()));
    let q = SetImage::Partial(PartialRange::Bounded(one.clone()));
    assert_eq!(touch.gamma_p_at(7, 16)?, p);
    assert_eq!(touch.gamma_q_at(7, 16)?, q);
    let origin = RealSet::from(zero.clone());
    assert_eq!(origin.gamma_p_at(1, 16)?, SetImage::Defined(zero));
    assert_eq!(origin.gamma_q_at(1, 16)?, SetImage::Defined(one));

    let half = D::new(5, 1);
    let inside = RealSet::from(Ball::new(half.clone(), half)?);
    let crossing = RealSet::from(Bounds::new(-D::ONE, D::ONE)?);
    let a = defined(inside.gamma_p_at(3, 8)?)?;
    let b = defined(inside.gamma_q_at(3, 8)?)?;
    let partial = |x| SetImage::Partial(PartialRange::Bounded(x));
    assert_eq!(crossing.gamma_p_at(3, 8)?, partial(a));
    assert_eq!(crossing.gamma_q_at(3, 8)?, partial(b));
    let outside = RealSet::from(Ball::new(D::from(-2), D::ONE)?);
    assert_eq!(outside.gamma_q_at(4, 7)?, SetImage::Undefined);
    assert_eq!(RealSet::Empty.gamma_p_at(64, 4096)?, SetImage::Empty);
    Ok(())
}

#[test]
fn extreme_argument_bounds_and_parameter_limits() -> Result {
    let mut cx = Context::new(16)?;
    let low = Bounds::new(cx.next_minus(&D::ONE), D::ONE)?;
    let high = Bounds::new(D::ZERO, cx.next_plus(&D::ZERO))?;
    for argument in [D::new(1, -19), D::new(1, -1_000_000)] {
        let x = RealSet::from(Bounds::singleton(argument)?);
        assert_eq!(defined(x.gamma_p_at(64, 16)?)?, low);
        assert_eq!(defined(x.gamma_q_at(64, 16)?)?, high);
    }
    let x = RealSet::Empty;
    assert_eq!(x.gamma_p_at(0, 16), Err(RealError::Domain));
    for (n, p) in [(1, 0), (1, 4097), (65, 1), (u32::MAX, 1)] {
        assert_eq!(x.gamma_q_at(n, p), Err(RealError::Limit));
    }
    Ok(())
}

#[test]
fn invert_density_reference_intervals() -> Result {
    let mut count = 0;
    for row in include_str!("gamma.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let n: u32 = fields.next().ok_or("shape")?.parse()?;
        let argument = fields.next().ok_or("argument")?;
        if !matches!(
            (n, argument),
            (1, "1e-80" | "1" | "1000")
                | (7, "6.99" | "7" | "7.01")
                | (64, "1" | "64" | "128" | "1000")
        ) {
            continue;
        }
        let x: D = argument.parse()?;
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("probability")?.parse()?) };
        let p = Bounds::new(read()?, read()?)?;
        let q = Bounds::new(read()?, read()?)?;
        for (upper, range) in [(false, p), (true, q)] {
            // At x = 1000 only the Q reference retains the small tail.
            if !upper && range.contains(D::ONE) {
                continue;
            }
            let input = RealSet::from(range);
            let y = if upper {
                input.gamma_q_inv_at(n, 7)?
            } else {
                input.gamma_p_inv_at(n, 7)?
            };
            let value = defined(y)?;
            assert!(value.contains(x.clone()), "n={n}, x={x}, upper={upper}");
            let mut cx = Context::new(16)?;
            let width = value.width_with(&mut cx)?;
            assert!(width <= cx.mul(&x, &D::new(4, 6)));
            count += 1;
        }
    }
    assert_eq!(count, 18);
    Ok(())
}

#[test]
fn inverse_closed_and_open_endpoints() -> Result {
    let zero = Bounds::singleton(D::ZERO)?;
    let at_zero = RealSet::from(zero.clone());
    let at_one = RealSet::from(Bounds::singleton(D::ONE)?);
    assert_eq!(defined(at_zero.gamma_p_inv_at(2, 8)?)?, zero);
    assert_eq!(defined(at_one.gamma_q_inv_at(2, 8)?)?, zero);
    assert_eq!(at_one.gamma_p_inv_at(2, 8)?, SetImage::Undefined);
    assert_eq!(at_zero.gamma_q_inv_at(2, 8)?, SetImage::Undefined);

    let first = RealSet::from(Ball::new(-D::ONE, D::ONE)?);
    let last = RealSet::from(Ball::new(D::from(2), D::ONE)?);
    let only_zero = SetImage::Partial(PartialRange::Bounded(zero));
    assert_eq!(first.gamma_p_inv_at(3, 7)?, only_zero);
    assert_eq!(last.gamma_q_inv_at(3, 7)?, only_zero);
    assert_eq!(first.gamma_q_inv_at(3, 7)?, SetImage::Undefined);
    assert_eq!(last.gamma_p_inv_at(3, 7)?, SetImage::Undefined);

    let half = D::new(5, 1);
    let p = RealSet::from(Bounds::new(half, D::ONE)?);
    let q = RealSet::from(Ball::new(D::new(25, 2), D::new(25, 2))?);
    // For shape one both rays begin at ln(2), rounded down.
    let ray = SetImage::Partial(PartialRange::AtLeast(D::new(6931471, 7)));
    assert_eq!(p.gamma_p_inv_at(1, 7)?, ray);
    assert_eq!(q.gamma_q_inv_at(1, 7)?, ray);
    let full = RealSet::from(Bounds::new(-D::ONE, D::from(2))?);
    let nonnegative = SetImage::Partial(PartialRange::AtLeast(D::ZERO));
    assert_eq!(full.gamma_p_inv_at(1, 7)?, nonnegative);
    assert_eq!(full.gamma_q_inv_at(1, 7)?, nonnegative);
    Ok(())
}

#[test]
fn direct_upper_tail_and_exact_window() -> Result {
    // Q(1, x) = exp(-x). At q = 10^-1000 the quantile is 1000 ln(10).
    let tiny = D::new(1, 1000);
    let input = RealSet::from(Bounds::singleton(tiny.clone())?);
    let upper = defined(input.gamma_q_inv_at(1, 16)?)?;
    let root: D = "2302.5850929940456840179914546843642".parse()?;
    assert!(upper.contains(root.clone()));
    let lower = defined(input.gamma_p_inv_at(1, 16)?)?;
    assert!(lower.contains(tiny.clone()));
    assert!(*lower.as_bounds().1 < D::new(2, 1000));

    let mut exact = Context::UNLIMITED;
    let c = exact.sub(&D::ONE, &D::new(2, 1000));
    let valid = RealSet::from(Ball::new(c, tiny.clone())?);
    let image = defined(valid.gamma_p_inv_at(1, 16)?)?;
    assert!(image.contains(root));
    assert!(*image.as_bounds().0 > D::from(2300));
    assert_eq!(image.as_bounds().1, upper.as_bounds().1);

    // At working precision the smaller tail rounds up to the cutoff.
    // Its downward bound still exposes the unrepresentable request.
    let c = exact.sub(&D::ONE, &tiny);
    let outside = RealSet::from(Ball::new(c, D::new(1, 1100))?);
    assert_eq!(outside.gamma_p_inv_at(1, 16), Err(RealError::Limit));
    let q = RealSet::from(Bounds::singleton(D::new(1, 1001))?);
    assert_eq!(q.gamma_q_inv_at(1, 16), Err(RealError::Limit));
    Ok(())
}

#[test]
fn inverse_precision_and_shape_limits() -> Result {
    let input = RealSet::from(Bounds::singleton(D::new(5, 1))?);
    let value = defined(input.gamma_q_inv_at(1, 34)?)?;
    let expected: D = "0.6931471805599453094172321214581765680755".parse()?;
    assert!(value.contains(expected));
    assert_eq!(input.gamma_p_inv_at(0, 7), Err(RealError::Domain));
    for (n, p) in [(1, 0), (1, 35), (64, 4096), (65, 7)] {
        assert_eq!(input.gamma_q_inv_at(n, p), Err(RealError::Limit));
    }
    assert_eq!(RealSet::Empty.gamma_p_inv_at(64, 34)?, SetImage::Empty);
    Ok(())
}

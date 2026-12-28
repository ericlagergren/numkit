//! Decorated hyperbolic images, including unbounded sides and extrema.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal as D, Decoration, ExtendedInterval, MAX_EXPONENT, Rounding,
    Status,
};

type E = ExtendedInterval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn mpfr_images_and_rays() -> Test {
    let mut count = 0;
    for line in include_str!("interval_inverse.txt").lines() {
        let mut fields = line.split_whitespace();
        let [op, a, b, _, _, lo, hi] = [(); 7].map(|_| fields.next().unwrap_or_default());
        let f = match op {
            "sinh" => E::sinh_with,
            "cosh" => E::cosh_with,
            "tanh" => E::tanh_with,
            _ => continue,
        };
        let (a, b): (D, D) = (a.parse()?, b.parse()?);
        let finite = E::new(Some(a.clone()), Some(b.clone()));
        let left = E::new(None, Some(b.clone()));
        let right = E::new(Some(a.clone()), None).weaken(Decoration::Def);
        let (lo, hi) = (lo.parse()?, hi.parse()?);
        for p in [7, 16, 34, 70] {
            let mut cx = Context::new(p)?.with_rounding(Rounding::Down);
            let lower = cx.with_rounding(Rounding::Floor).round(&lo);
            let upper = cx.with_rounding(Rounding::Ceiling).round(&hi);
            let y = E::new(Some(lower.clone()), Some(upper.clone()));
            assert_eq!(f(&finite, &mut cx)?, y, "{p} {line}");
            let (l, r) = if op == "cosh" {
                // Extending the input to a ray can add zero.
                let l = if b < D::ZERO { lower.clone() } else { D::ONE };
                let r = if a > D::ZERO { lower } else { D::ONE };
                (E::new(Some(l), None), E::new(Some(r), None))
            } else {
                let l = (op == "tanh").then_some(-D::ONE);
                let r = (op == "tanh").then_some(D::ONE);
                (E::new(l, Some(upper)), E::new(Some(lower), r))
            };
            let l = l.weaken(Decoration::Dac);
            let r = r.weaken(Decoration::Def);
            assert_eq!(f(&left, &mut cx)?, l, "left {p} {line}");
            assert_eq!(f(&right, &mut cx)?, r, "right {p} {line}");
            assert_eq!(cx.rounding, Rounding::Down);
            count += 1;
        }
    }
    assert_eq!(count, 20);
    Ok(())
}

#[test]
fn select_only_required_extrema() -> Test {
    let mut exact = Context::UNLIMITED;
    let outside = D::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    let left = E::new(None, Some(outside.clone()));
    let right = E::new(Some(-outside), None);
    let positive = E::new(Some(D::ONE), None);
    for x in [left, right, E::entire()] {
        assert_eq!(x.cosh_with(&mut exact)?, positive);
        let weak = x.weaken(Decoration::Trv);
        let y = positive.clone().weaken(Decoration::Trv);
        assert_eq!(weak.cosh_with(&mut exact)?, y);
    }
    for x in [E::empty(), E::nai()] {
        assert_eq!(x.sinh_with(&mut exact)?, x);
        assert_eq!(x.cosh_with(&mut exact)?, x);
        assert_eq!(x.tanh_with(&mut exact)?, x);
    }
    assert_eq!(E::entire().sinh_with(&mut exact)?, E::entire());
    let unit = E::new(Some(-D::ONE), Some(D::ONE)).weaken(Decoration::Dac);
    assert_eq!(E::entire().tanh_with(&mut exact)?, unit);
    assert!(exact.status().is_empty());

    let far = E::new(Some(D::ONE), Some(D::from(2)));
    let result = far.cosh_with(&mut exact);
    assert_eq!(result, Err(ConversionError::Range));
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn saturation_and_bounded_tangent() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let high = E::new(Some(D::from(10)), None);
    let low = E::new(None, Some(D::from(-10)));
    for f in [E::sinh_with, E::cosh_with] {
        for x in [&high, &low] {
            assert_eq!(f(x, &mut cx), Err(ConversionError::Range));
            assert!(cx.clear_status().contains(Status::OVERFLOW));
        }
    }
    let finite = E::new(Some(D::from(-10)), Some(D::ONE));
    assert_eq!(finite.cosh_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.clear_status().contains(Status::OVERFLOW));

    let y = E::new(Some(D::new(999, 3)), Some(D::ONE));
    let z = E::new(Some(-D::ONE), Some(D::new(-999, 3)));
    assert_eq!(high.tanh_with(&mut cx)?, y.weaken(Decoration::Dac));
    assert_eq!(low.tanh_with(&mut cx)?, z.weaken(Decoration::Dac));
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn tiny_rays_and_crossing_zero() -> Test {
    let mut cx = Context::new(5)?.with_traps(Status::INEXACT);
    cx.raise(Status::OVERFLOW);
    let a = D::new(1, 500);
    let prev = D::new(99999, 505);
    let next = D::new(10001, 504);
    let left = E::new(None, Some(-&a));
    let right = E::new(Some(a.clone()), None);
    assert_eq!(left.sinh_with(&mut cx)?, left);
    assert_eq!(right.sinh_with(&mut cx)?, right);
    let y = E::new(Some(-D::ONE), Some(-&prev)).weaken(Decoration::Dac);
    let z = E::new(Some(prev), Some(D::ONE)).weaken(Decoration::Dac);
    assert_eq!(left.tanh_with(&mut cx)?, y);
    assert_eq!(right.tanh_with(&mut cx)?, z);
    let x = E::new(Some(-&a), Some(a));
    let y = E::new(Some(-&next), Some(next));
    let z = E::new(Some(D::ONE), Some(D::new(10001, 4)));
    assert_eq!(x.sinh_with(&mut cx)?, y);
    assert_eq!(x.cosh_with(&mut cx)?, z);
    assert_eq!(x.tanh_with(&mut cx)?, x);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert!(cx.status().contains(Status::ROUNDED | Status::OVERFLOW));
    Ok(())
}

#[test]
fn signed_zeros_and_clamped_limits() -> Test {
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    let zero = E::new(Some(-D::ZERO), Some(D::ZERO));
    for f in [E::sinh_with, E::tanh_with] {
        let y = f(&zero, &mut cx)?;
        let (lo, hi) = y.as_bounds().ok_or("missing zero bounds")?;
        assert!(lo.is_some_and(|x| x.is_zero() && x.is_sign_negative()));
        assert!(hi.is_some_and(|x| x.is_zero() && !x.is_sign_negative()));
        assert_eq!(cx.clear_status(), Status::CLAMPED);
    }
    let y = E::entire().tanh_with(&mut cx)?;
    let (lo, hi) = y.into_bounds().ok_or("missing limits")?;
    assert_eq!(lo.ok_or("missing lower limit")?.exponent(), -2);
    assert_eq!(hi.ok_or("missing upper limit")?.exponent(), -2);
    assert_eq!(cx.clear_status(), Status::CLAMPED);
    let y = E::entire().cosh_with(&mut cx)?;
    let (lo, hi) = y.into_bounds().ok_or("missing minimum")?;
    assert_eq!(lo.ok_or("missing one")?.exponent(), -2);
    assert!(hi.is_none());
    assert_eq!(cx.status(), Status::CLAMPED);
    Ok(())
}

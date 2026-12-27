//! Decimal rays, domain clipping and agreement with bounded intervals.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal as D, Decoration, ExtendedInterval as E, Fixed32, Interval,
    Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;
type I = E<D>;

fn d(value: i32) -> Option<D> {
    Some(D::from(value))
}

#[test]
fn compare_all_small_set_pairs() {
    let endpoints = [None, Some(-2), Some(-1), Some(0), Some(1), Some(2)];
    let mut pairs = vec![(I::empty(), E::<Fixed32<0>>::empty())];
    for a in endpoints {
        for b in endpoints {
            let x = E::new(a.map(D::from), b.map(D::from));
            let y = E::new(a.map(Fixed32::from_raw), b.map(Fixed32::from_raw));
            assert_eq!(x.is_nai(), y.is_nai());
            assert_eq!(x.decoration(), y.decoration());
            pairs.push((x, y));
        }
    }
    for (x, u) in &pairs {
        for (y, v) in &pairs {
            assert_eq!(x.clone().is_interior(y.clone()), u.is_interior(*v));
            assert_eq!(x.clone().is_subset(y.clone()), u.is_subset(*v));
            assert_eq!(x.clone().is_less(y.clone()), u.is_less(*v));
            assert_eq!(
                x.clone().is_strictly_less(y.clone()),
                u.is_strictly_less(*v)
            );
            assert_eq!(x.clone().precedes(y.clone()), u.precedes(*v));
            assert_eq!(
                x.clone().strictly_precedes(y.clone()),
                u.strictly_precedes(*v)
            );
            assert_eq!(x.clone().is_disjoint(y.clone()), u.is_disjoint(*v));
            let mut cx = Context::UNLIMITED;
            for (a, b) in [
                (x.clone().hull(y.clone()), u.hull(*v)),
                (x.clone().intersection(y.clone()), u.intersection(*v)),
                (x.add_with(y, &mut cx).unwrap(), u.try_add(*v).unwrap()),
                (x.sub_with(y, &mut cx).unwrap(), u.try_sub(*v).unwrap()),
            ] {
                assert_eq!(a.decoration(), b.decoration());
                assert_eq!(
                    a.into_bounds(),
                    b.bounds()
                        .map(|(l, h)| (l.map(|k| D::from(k.raw())), h.map(|k| D::from(k.raw()))))
                );
            }
        }
    }
}

#[test]
fn domain_clipping_and_unbounded_limits() -> Test {
    let mut cx = Context::new(4)?;
    let all = I::entire();
    let x = I::new(None, d(2));
    let ray = I::new(d(0), None);
    let right = I::new(d(1), None);
    assert_eq!(all.exp_with(&mut cx)?, ray);
    assert_eq!(all.sqrt_with(&mut cx)?, ray.clone().weaken(Decoration::Trv));
    assert_eq!(all.ln_with(&mut cx)?, all.clone().weaken(Decoration::Trv));
    assert_eq!(right.ln_with(&mut cx)?, ray);
    assert_eq!(right.sqrt_with(&mut cx)?, right);
    let log = x.ln_with(&mut cx)?;
    assert_eq!(log.decoration(), Decoration::Trv);
    assert_eq!(log.into_bounds(), Some((None, Some(D::new(6932, 4)))));
    let exp = x.exp_with(&mut cx)?;
    assert_eq!(exp.decoration(), Decoration::Dac);
    assert_eq!(exp.into_bounds(), Some((d(0), Some(D::new(7390, 3)))));
    let sqrt = x.sqrt_with(&mut cx)?;
    assert_eq!(sqrt.decoration(), Decoration::Trv);
    assert_eq!(sqrt.into_bounds(), Some((d(0), Some(D::new(1415, 3)))));
    let neg = I::new(None, d(-1));
    assert!(neg.ln_with(&mut cx)?.is_empty());
    assert!(neg.sqrt_with(&mut cx)?.is_empty());
    let left = I::new(None, Some("-0".parse()?));
    assert_eq!(
        left.sqrt_with(&mut cx)?,
        I::new(d(0), d(0)).weaken(Decoration::Trv)
    );
    assert!(left.ln_with(&mut cx)?.is_empty());
    for x in [I::empty(), I::nai()] {
        assert_eq!(x.sqrt_with(&mut cx)?, x);
        assert_eq!(x.exp_with(&mut cx)?, x);
        assert_eq!(x.ln_with(&mut cx)?, x);
    }
    Ok(())
}

#[test]
fn outward_results_match_finite_context_operations() -> Test {
    let x = Interval::new(
        "0.12345678901234567890123456789012345678901234567890123456789".parse::<D>()?,
        D::from(2),
    )?;
    let y = Interval::new(D::from(-3), D::from(10))?;
    let a = I::from(x.clone());
    let b = I::from(y.clone());
    for p in [1, 7, 64] {
        for mode in [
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
        ] {
            let mut cx = Context::new(p)?.with_rounding(mode);
            assert_eq!(a.add_with(&b, &mut cx)?, I::from(x.add_with(&y, &mut cx)?));
            assert_eq!(a.sub_with(&b, &mut cx)?, I::from(x.sub_with(&y, &mut cx)?));
            assert_eq!(a.sqrt_with(&mut cx)?, I::from(x.sqrt_with(&mut cx)?));
            assert_eq!(a.ln_with(&mut cx)?, I::from(x.ln_with(&mut cx)?));
            assert_eq!(a.exp_with(&mut cx)?, I::from(x.exp_with(&mut cx)?));
            assert!(cx.status().contains(Status::INEXACT));
        }
    }
    Ok(())
}

#[test]
fn special_inputs_and_required_finite_boundaries() -> Test {
    let all = I::entire();
    for x in [D::NAN, D::SNAN, D::INFINITY, -D::INFINITY] {
        assert!(!all.contains(x.clone()));
        assert!(I::new(None, Some(x.clone())).is_nai());
        assert!(I::new(Some(x), None).is_nai());
    }
    let mut cx = Context::new(2)?.with_exponents(-2, 2)?;
    let right = I::new(d(900), None);
    let left = I::new(None, d(900));
    assert_eq!(left.add_with(&right, &mut cx)?, all);
    assert!(cx.status().is_empty());
    assert_eq!(left.add_with(&left, &mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::OVERFLOW));
    let a = I::new(None, d(1)).weaken(Decoration::Def);
    let b = a.add_with(&a, &mut cx)?;
    assert_eq!(b.decoration(), Decoration::Def);
    assert_eq!(b.as_bounds(), Some((None, Some(&D::from(2)))));
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

//! Decimal cancellation with exact widths and independently rounded bounds.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal as D, Decoration, ExtendedInterval, Interval, MAX_EXPONENT,
    Rounding, Status,
};

type I = Interval<D>;
type E = ExtendedInterval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn trivial(x: I) -> E {
    E::from(x).weaken(Decoration::Trv)
}

#[test]
fn exact_tenths_with_mixed_scales() -> Test {
    let interval = |a, b| I::new(D::new(a, 1), D::new(100 * b, 3));
    let mut cx = Context::UNLIMITED;
    let all = E::entire().weaken(Decoration::Trv);
    for a in -3..=3 {
        for b in a..=3 {
            let x = interval(a, b)?;
            let left = E::from(x.clone());
            for c in -3..=3 {
                for d in c..=3 {
                    let y = interval(c, d)?;
                    let right = E::from(y.clone());
                    let sub = x.cancel_sub_with(&y, &mut cx);
                    let add = x.cancel_add_with(&y, &mut cx);
                    let u = left.cancel_sub_with(&right, &mut cx)?;
                    let v = left.cancel_add_with(&right, &mut cx)?;
                    if d - c > b - a {
                        assert_eq!(sub, Err(ConversionError::Invalid));
                        assert_eq!(add, Err(ConversionError::Invalid));
                        assert_eq!(u, all);
                        assert_eq!(v, all);
                    } else {
                        let (sub, add) = (sub?, add?);
                        assert_eq!(sub, interval(a - c, b - d)?);
                        assert_eq!(add, interval(a + d, b + c)?);
                        assert_eq!(sub.add_with(&y, &mut cx)?, x);
                        assert_eq!(add.sub_with(&y, &mut cx)?, x);
                        assert_eq!(u, trivial(sub));
                        assert_eq!(v, trivial(add));
                    }
                }
            }
        }
    }
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn exact_width_comparisons_skip_distant_exponents() -> Test {
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT)?;
    let tiny = D::from_parts(false, 1u8.into(), -MAX_EXPONENT)?;
    let x = I::new(D::ZERO, huge.clone())?;
    let y = I::new(-&tiny, huge.clone())?;
    let mut cx = Context::new(2)?.with_exponents(-2, 2)?;
    let invalid = Err(ConversionError::Invalid);
    assert_eq!(x.cancel_sub_with(&y, &mut cx), invalid);
    assert_eq!(x.cancel_add_with(&y, &mut cx), invalid);
    let all = E::entire().weaken(Decoration::Trv);
    let a = E::from(x.clone());
    let b = E::from(y.clone());
    assert_eq!(a.cancel_sub_with(&b, &mut cx)?, all);
    assert_eq!(a.cancel_add_with(&b, &mut cx)?, all);
    assert!(cx.status().is_empty());

    let mut cx = Context::UNLIMITED;
    let recovered = y.cancel_sub_with(&x, &mut cx)?;
    assert_eq!(recovered, I::new(-&tiny, D::ZERO)?);
    let distant = I::singleton(D::from_parts(false, 0u8.into(), -MAX_EXPONENT)?)?;
    let large = I::singleton(huge)?;
    assert_eq!(large.cancel_sub_with(&distant, &mut cx)?, large);
    assert_eq!(distant.cancel_add_with(&large, &mut cx)?, large);
    assert!(cx.status().is_empty());
    let small = I::singleton(tiny)?;
    let range = Err(ConversionError::Range);
    assert_eq!(large.cancel_add_with(&small, &mut cx), range);
    assert!(cx.status().contains(Status::INSUFFICIENT_STORAGE));
    Ok(())
}

#[test]
fn carry_across_long_coefficients() -> Test {
    let nines: D = format!("0.{}", "9".repeat(512)).parse()?;
    let x = I::new(nines, D::ONE)?;
    let larger = I::new(D::ZERO, D::new(1, 511))?;
    let equal = I::new(D::ZERO, D::new(1, 512))?;
    let smaller = I::new(D::ZERO, D::new(1, 513))?;
    let mut cx = Context::UNLIMITED;
    let invalid = Err(ConversionError::Invalid);
    assert_eq!(x.cancel_add_with(&larger, &mut cx), invalid);
    let exact = I::singleton(D::ONE)?;
    assert_eq!(x.cancel_add_with(&equal, &mut cx)?, exact);
    assert!(!x.cancel_sub_with(&smaller, &mut cx)?.is_singleton());
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn signed_zero_extrema() -> Test {
    let mut cx = Context::UNLIMITED;
    for a in [D::ZERO, -D::ZERO] {
        for b in [D::ZERO, -D::ZERO] {
            let x = I::singleton(a.clone())?;
            let y = I::singleton(b.clone())?;
            let sub = x.cancel_sub_with(&y, &mut cx)?;
            let add = x.cancel_add_with(&y, &mut cx)?;
            for (z, subtract) in [(sub, true), (add, false)] {
                let (lo, hi) = z.as_bounds();
                let left = a.is_sign_negative();
                let right = b.is_sign_negative() != subtract;
                assert!(lo.is_zero() && hi.is_zero());
                assert_eq!(lo.is_sign_negative(), left || right);
                assert_eq!(hi.is_sign_negative(), left && right);
            }
        }
    }
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn directed_rounding_and_flags() -> Test {
    let x = I::new(D::new(1000001, 6), D::new(3000002, 6))?;
    let y = I::new(D::new(1234567, 15), D::new(1, 3))?;
    let mut cx = Context::new(7)?
        .with_rounding(Rounding::Down)
        .with_traps(Status::INEXACT);
    cx.raise(Status::DIVISION_BY_ZERO);
    let sub = I::new(D::ONE, D::new(2999002, 6))?;
    let add = I::new(D::new(1001001, 6), D::new(3000003, 6))?;
    assert_eq!(x.cancel_sub_with(&y, &mut cx)?, sub);
    assert_eq!(x.cancel_add_with(&y, &mut cx)?, add);
    assert_eq!(cx.rounding, Rounding::Down);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert!(
        cx.status()
            .contains(Status::DIVISION_BY_ZERO | Status::ROUNDED)
    );

    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let tiny = I::singleton(D::new(1, 12))?;
    let zero = I::singleton(D::ZERO)?;
    let expected = I::new(D::ZERO, D::new(1, 4))?;
    assert_eq!(tiny.cancel_sub_with(&zero, &mut cx)?, expected);
    assert!(cx.status().contains(Status::UNDERFLOW));
    let huge = E::from(I::singleton(D::new(1, -80))?);
    let range = Err(ConversionError::Range);
    assert_eq!(huge.cancel_add_with(&E::from(zero), &mut cx), range);
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn empty_unbounded_and_nai() -> Test {
    let mut cx = Context::UNLIMITED;
    let finite = E::new(Some(D::ZERO), Some(D::ONE));
    let lower = E::new(None, Some(D::ONE));
    let upper = E::new(Some(D::ZERO), None);
    let entire = E::entire().weaken(Decoration::Trv);
    let (empty, nai) = (E::empty(), E::nai());
    let sets = [&finite, &lower, &upper, &entire, &empty, &nai];
    for f in [E::cancel_add_with, E::cancel_sub_with] {
        for x in sets {
            for y in sets {
                let result = f(x, y, &mut cx)?;
                if x.is_nai() || y.is_nai() {
                    assert!(result.is_nai());
                } else if x.is_empty() && (y == &finite || y.is_empty()) {
                    assert!(result.is_empty());
                } else if x != &finite || y != &finite {
                    assert_eq!(result, entire);
                } else {
                    assert_eq!(result.decoration(), Decoration::Trv);
                }
            }
        }
    }
    assert!(cx.status().is_empty());
    Ok(())
}

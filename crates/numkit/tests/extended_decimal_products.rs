//! Exact corner witnesses independent of the shared sign selection tables.
#![cfg(all(feature = "apd", feature = "apr"))]

use numkit::{
    Context, ConversionError, Decimal as D, Decoration, ExtendedInterval, Interval, Rational as R,
    Rounding, Status,
};

type I = ExtendedInterval<D>;
type Set = (i128, i128);
type Test = Result<(), Box<dyn std::error::Error>>;

// Every finite corner product or ratio in the test grid has magnitude ≤25.
const INF: i128 = 1_000_000;

fn set((a, b): Set) -> I {
    I::new(
        (a != -INF).then(|| D::from(a)),
        (b != INF).then(|| D::from(b)),
    )
}

// Evaluate all four corners in exact fractions and round only the extrema.
// A missing side contributes its one-sided limit.
fn corners(x: Set, y: Set, op: impl Fn(i128, i128) -> R, cx: Context, d: Decoration) -> I {
    let mut values = [(x.0, y.0), (x.0, y.1), (x.1, y.0), (x.1, y.1)].map(|(a, b)| op(a, b));
    values.sort_unstable();
    let [lo, _, _, hi] = values;
    I::new(
        (lo != R::from_integer(-INF))
            .then(|| lo.to_decimal(&mut cx.with_rounding(Rounding::Floor))),
        (hi != R::from_integer(INF))
            .then(|| hi.to_decimal(&mut cx.with_rounding(Rounding::Ceiling))),
    )
    .weaken(d)
}

fn product(a: i128, b: i128) -> R {
    R::from_integer((a * b).clamp(-INF, INF))
}

fn quotient(x: Set, y: Set, cx: Context, d: Decoration) -> (I, Option<I>) {
    let mut parts = Vec::new();
    for (divisor, sign) in [((y.0, y.1.min(0)), -1), ((y.0.max(0), y.1), 1)] {
        if divisor.0 > divisor.1 || divisor == (0, 0) {
            continue;
        }
        let ratio = |a: i128, b: i128| {
            if a == 0 || b.abs() == INF {
                R::ZERO
            } else if b == 0 || a.abs() == INF {
                R::from_integer(a.signum() * sign * INF)
            } else {
                R::from_integer(a) / R::from_integer(b)
            }
        };
        parts.push(corners(x, divisor, ratio, cx, d));
    }
    let mut parts = parts.into_iter();
    let Some(a) = parts.next() else {
        return (I::empty(), None);
    };
    let Some(b) = parts.next() else {
        return (a, None);
    };
    if !a.clone().is_disjoint(b.clone()) {
        (a.hull(b), None)
    } else if a.clone().precedes(b.clone()) {
        (a, Some(b))
    } else {
        (b, Some(a))
    }
}

#[test]
fn all_small_sets_against_four_exact_corners() -> Test {
    let mut sets = Vec::new();
    for a in (-5..=5).chain([-INF]) {
        for b in (a.max(-5)..=5).chain([INF]) {
            sets.push((a, b));
        }
    }
    assert_eq!(sets.len(), 89);
    for p in [1, 7, 24] {
        let mut cx = Context::new(p)?;
        for &x in &sets {
            let a = set(x);
            let d = a.decoration();
            let low = if x.0 <= 0 && x.1 >= 0 {
                0
            } else {
                x.0.abs().min(x.1.abs())
            };
            let high = x.0.abs().max(x.1.abs());
            assert_eq!(
                a.square_with(&mut cx)?,
                corners((low, high), (low, high), product, cx, d)
            );
            assert_eq!(a.recip_with(&mut cx)?, set((1, 1)).div_with(&a, &mut cx)?);
            for &y in &sets {
                let b = set(y);
                let d = d.min(b.decoration());
                assert_eq!(
                    a.mul_with(&b, &mut cx)?,
                    corners(x, y, product, cx, d),
                    "product {x:?} {y:?}"
                );
                let d = if y.0 <= 0 && y.1 >= 0 {
                    Decoration::Trv
                } else {
                    d
                };
                let actual = a.div_split_with(&b, &mut cx)?;
                assert_eq!(actual, quotient(x, y, cx, d), "quotient {x:?} {y:?}");
                let (l, r) = actual;
                let hull = if let Some(r) = r { l.hull(r) } else { l };
                assert_eq!(a.div_with(&b, &mut cx)?, hull);
            }
        }
    }
    Ok(())
}

#[test]
fn arbitrary_precision_context_and_weakening() -> Test {
    let a = Interval::new(
        "-123456789012345678901234567890.000000000000000000000000123456789".parse::<D>()?,
        "0.125".parse()?,
    )?;
    let b = Interval::new(D::from(-13), D::from(-3))?;
    let x = I::from(a.clone()).weaken(Decoration::Def);
    let y = I::from(b.clone());
    for p in [1, 19, 64, 150] {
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
            assert_eq!(
                x.mul_with(&y, &mut cx)?,
                I::from(a.mul_with(&b, &mut cx)?).weaken(Decoration::Def)
            );
            assert_eq!(
                x.square_with(&mut cx)?,
                I::from(a.square_with(&mut cx)?).weaken(Decoration::Def)
            );
            assert_eq!(
                x.div_with(&y, &mut cx)?,
                I::from(a.div_with(&b, &mut cx)?).weaken(Decoration::Def)
            );
            assert!(cx.status().contains(Status::INEXACT));
        }
    }
    Ok(())
}

#[test]
fn zero_signs_closure_and_tiny_gap() -> Test {
    let mut cx = Context::new(2)?.with_exponents(-2, 2)?;
    let zero = I::new(Some("-0".parse()?), Some(D::ZERO));
    let ray = I::new(Some(D::ONE), None);
    assert_eq!(
        zero.mul_with(&I::entire(), &mut cx)?,
        zero.clone().weaken(Decoration::Dac)
    );
    assert_eq!(ray.div_split_with(&zero, &mut cx)?, (I::empty(), None));
    assert_eq!(
        zero.div_with(&I::entire(), &mut cx)?,
        zero.weaken(Decoration::Trv)
    );
    assert_eq!(
        ray.recip_with(&mut cx)?,
        set((0, 1)).weaken(Decoration::Dac)
    );
    assert!(cx.status().is_empty());
    let tiny = I::new(Some(D::new(1, 6)), None);
    let result = tiny.div_split_with(&set((-1, 1)), &mut cx)?;
    assert_eq!(result, (I::entire().weaken(Decoration::Trv), None));
    assert!(cx.status().contains(Status::UNDERFLOW));
    assert!(!cx.status().contains(Status::DIVISION_BY_ZERO));
    Ok(())
}

#[test]
fn hull_ignores_unneeded_edges_and_split_checks_them() -> Test {
    let mut cx = Context::new(2)?.with_exponents(-2, 2)?;
    let small = I::new(Some(D::new(-1, 2)), Some(D::new(1, 2)));
    let huge = set((900, INF));
    assert_eq!(
        huge.div_with(&small, &mut cx)?,
        I::entire().weaken(Decoration::Trv)
    );
    assert_eq!(huge.mul_with(&I::entire(), &mut cx)?, I::entire());
    assert!(cx.status().is_empty());
    assert_eq!(
        huge.div_split_with(&small, &mut cx),
        Err(ConversionError::Range)
    );
    assert!(cx.status().contains(Status::OVERFLOW));
    assert_eq!(huge.mul_with(&huge, &mut cx), Err(ConversionError::Range));
    assert_eq!(huge.square_with(&mut cx), Err(ConversionError::Range));
    assert_eq!(
        set((1, 1)).div_with(&set((3, 3)), &mut cx)?.into_bounds(),
        Some((Some(D::new(33, 2)), Some(D::new(34, 2))))
    );
    assert!(cx.status().contains(Status::OVERFLOW));
    let mut exact = Context::UNLIMITED;
    assert!(set((3, 3)).recip_with(&mut exact).is_err());
    Ok(())
}

#[test]
fn empty_and_ill_formed_operands() -> Test {
    let mut cx = Context::new(7)?;
    for x in [I::empty(), I::nai()] {
        assert_eq!(x.square_with(&mut cx)?, x);
        assert_eq!(x.recip_with(&mut cx)?, x);
        for y in [I::empty(), I::entire(), set((0, 0))] {
            for (a, b) in [(&x, &y), (&y, &x)] {
                assert_eq!(a.mul_with(b, &mut cx)?, x);
                assert_eq!(a.div_with(b, &mut cx)?, x);
                assert_eq!(a.div_split_with(b, &mut cx)?, (x.clone(), None));
            }
        }
    }
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn clamp_zero_bounds() -> Test {
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    let all = I::entire();
    let positive = set((1, INF));
    for image in [
        all.square_with(&mut cx)?,
        all.mul_with(&set((0, 0)), &mut cx)?,
        positive.div_with(&positive, &mut cx)?,
        set((0, 0)).div_with(&positive, &mut cx)?,
    ] {
        let (Some(lo), hi) = image.into_bounds().ok_or("missing bounds")? else {
            return Err("expected a finite lower bound".into());
        };
        assert!(lo.is_zero());
        assert_eq!(lo.exponent(), -2);
        if let Some(hi) = hi {
            assert_eq!(hi.exponent(), -2);
        }
    }
    assert_eq!(cx.status(), Status::CLAMPED);
    Ok(())
}

//! Directed decimal FMA over bounded and unbounded sets.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal as D, Decoration, ExtendedInterval, Interval, Rounding,
    Status,
};

type I = ExtendedInterval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

// Finite inputs on the exhaustive grid are tenths in [-0.2, 0.2]. Even
// after adding a finite endpoint, a missing side stays well outside it.
const INF: i128 = 1000;

fn set((a, b): (i128, i128), scale: i32) -> I {
    I::new(
        (a != -INF).then(|| D::new(a, scale)),
        (b != INF).then(|| D::new(b, scale)),
    )
}

fn point(n: i128) -> I {
    set((n, n), 0)
}

#[test]
fn all_small_triples_against_exact_integer_corners() -> Test {
    let mut sets = Vec::new();
    for a in (-2..=2).chain([-INF]) {
        for b in (a.max(-2)..=2).chain([INF]) {
            sets.push(((a, b), set((a, b), 1)));
        }
    }
    assert_eq!(sets.len(), 26);
    for p in [1, 2] {
        let mut cx = Context::new(p)?;
        // Each finite fused corner has at most two digits in hundredths.
        let down = |n: i128| {
            if n.abs() > 24 {
                n.signum() * INF
            } else if p == 1 && n.abs() >= 10 {
                n.div_euclid(10) * 10
            } else {
                n
            }
        };
        for &((a, b), ref x) in &sets {
            for &((c, d), ref y) in &sets {
                let mut corners = [a * c, a * d, b * c, b * d];
                corners.sort_unstable();
                for &((e, f), ref z) in &sets {
                    let lo = down(corners[0] + 10 * e);
                    let hi = -down(-(corners[3] + 10 * f));
                    let cap = x.decoration().min(y.decoration()).min(z.decoration());
                    let expected = set((lo, hi), 2).weaken(cap);
                    assert_eq!(
                        x.mul_add_with(y, z, &mut cx)?,
                        expected,
                        "{x:?} × {y:?} + {z:?}"
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn single_rounding_and_large_cancellation() -> Test {
    let mut cx = Context::new(3)?;
    let (x, y, z) = (point(999), point(2), point(-1997));
    assert_eq!(x.mul_add_with(&y, &z, &mut cx)?, point(1));
    assert!(cx.status().is_empty());
    assert_eq!(
        x.mul_with(&y, &mut cx)?.add_with(&z, &mut cx)?,
        set((-7, 3), 0)
    );
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    assert_eq!(x.mul_add_with(&y, &z, &mut cx)?, point(1));
    assert!(cx.status().is_empty());
    let x = I::from(Interval::singleton(
        "10000000000000000000000000000000000000000000000000001".parse::<D>()?,
    )?);
    let y = I::from(Interval::singleton(
        "9999999999999999999999999999999999999999999999999999".parse::<D>()?,
    )?);
    let z = I::from(Interval::singleton(D::new(-1, -104))?);
    assert_eq!(x.mul_add_with(&y, &z, &mut cx)?, point(-1));
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn overflow_only_on_a_required_bound() -> Test {
    let mut cx = Context::new(2)?.with_exponents(-2, 2)?;
    let x = set((-100, 1), 0);
    let y = set((-1, 100), 0);
    // The discarded candidates, 1 - 9999 and -1 + 9999, would overflow.
    assert_eq!(
        x.mul_add_with(&x, &set((-INF, -9999), 0), &mut cx)?,
        set((-INF, 1), 0)
    );
    assert_eq!(
        x.mul_add_with(&y, &set((9999, INF), 0), &mut cx)?,
        set((-1, INF), 0)
    );
    assert_eq!(x.mul_add_with(&x, &I::entire(), &mut cx)?, I::entire());
    assert!(cx.status().is_empty());
    for (b, addend) in [(x.clone(), set((-INF, 0), 0)), (y, set((0, INF), 0))] {
        assert_eq!(
            x.mul_add_with(&b, &addend, &mut cx),
            Err(ConversionError::Range)
        );
        assert!(cx.clear_status().contains(Status::OVERFLOW));
    }
    Ok(())
}

#[test]
fn zero_product_rounds_the_addend_and_preserves_context() -> Test {
    let zero = I::new(Some(-D::ZERO), Some(D::ZERO));
    let z = set((-123, 456), 2).weaken(Decoration::Def);
    let mut cx = Context::new(2)?.with_rounding(Rounding::Down);
    cx.traps = Status::INEXACT;
    cx.raise(Status::DIVISION_BY_ZERO);
    let expected = set((-13, 46), 1).weaken(Decoration::Def);
    assert_eq!(zero.mul_add_with(&I::entire(), &z, &mut cx)?, expected);
    assert_eq!(I::entire().mul_add_with(&zero, &z, &mut cx)?, expected);
    assert_eq!(cx.rounding, Rounding::Down);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(
        cx.status(),
        Status::DIVISION_BY_ZERO | Status::INEXACT | Status::ROUNDED
    );
    Ok(())
}

#[test]
fn exact_budget_and_unneeded_additions() -> Test {
    let huge = I::from(Interval::singleton(D::new(1, -100_000_000))?);
    let mut cx = Context::UNLIMITED;
    assert_eq!(
        huge.mul_add_with(&point(1), &I::entire(), &mut cx)?,
        I::entire()
    );
    assert_eq!(
        I::entire().mul_add_with(&point(0), &huge, &mut cx)?,
        huge.weaken(Decoration::Dac)
    );
    assert!(cx.status().is_empty());
    assert_eq!(
        point(1).mul_add_with(
            &point(1),
            &I::new(Some(D::new(1, -100_000_000)), None),
            &mut cx
        ),
        Err(ConversionError::Range)
    );
    assert!(cx.status().contains(Status::INSUFFICIENT_STORAGE));
    Ok(())
}

#[test]
fn empty_ill_and_decorations_in_each_position() -> Test {
    let mut cx = Context::new(2)?;
    for a in [
        I::empty(),
        I::nai(),
        point(2).weaken(Decoration::Def),
        point(2).weaken(Decoration::Trv),
    ] {
        for b in [point(2), I::empty(), I::nai()] {
            let expected = if a.is_ill() || b.is_ill() {
                I::nai()
            } else if a.is_empty() || b.is_empty() {
                I::empty()
            } else {
                point(6).weaken(a.decoration())
            };
            for (x, y, z) in [(&a, &b, &b), (&b, &a, &b), (&b, &b, &a)] {
                assert_eq!(x.mul_add_with(y, z, &mut cx)?, expected);
            }
        }
    }
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn directed_underflow_and_subnormal_cancellation() -> Test {
    let mut cx = Context::new(2)?
        .with_exponents(-2, 2)?
        .with_rounding(Rounding::Up);
    let tiny = set((1, 1), 2);
    // 0.01² is one tenth of the least positive value in this context.
    assert_eq!(
        tiny.mul_add_with(&tiny, &point(0), &mut cx)?,
        set((0, 1), 3)
    );
    assert!(
        cx.clear_status()
            .contains(Status::UNDERFLOW | Status::INEXACT)
    );
    // A small addend cancels the exact product, with no premature underflow.
    assert_eq!(
        tiny.mul_add_with(&tiny, &set((-1, -1), 4), &mut cx)?,
        point(0)
    );
    assert!(!cx.status().intersects(Status::UNDERFLOW | Status::INEXACT));
    Ok(())
}

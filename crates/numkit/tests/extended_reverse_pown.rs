//! Integer-power preimages and exact rational membership witnesses.
#![cfg(feature = "alloc")]

use numkit::{
    BigUint, Context, ConversionError, Decimal as D, Decoration, ExtendedInterval, MAX_EXPONENT,
    Rounding, Status,
};

type E = ExtendedInterval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn point(x: D) -> E {
    E::new(Some(x.clone()), Some(x))
}

fn closed(a: D, b: D) -> E {
    E::new(Some(a), Some(b)).weaken(Decoration::Trv)
}

// Test x = k/2 by forming the exact rational power with integer arithmetic.
// The interval convention includes 0^0 = 1.
fn witness(k: i128, n: i32, a: i128, b: i128) -> bool {
    if n < 0 && k == 0 {
        return false;
    }
    let p = n.unsigned_abs();
    let (mut num, mut den) = (k.pow(p), 2i128.pow(p));
    if n < 0 {
        core::mem::swap(&mut num, &mut den);
    }
    if den < 0 {
        num = -num;
        den = -den;
    }
    a * den <= num && num <= b * den
}

#[test]
fn rational_witness_grid() -> Test {
    let mut cx = Context::UNLIMITED;
    let mut cases = 0;
    for n in -4..=4 {
        for a in -4..=4 {
            for b in a..=4 {
                let c = closed(D::from(a), D::from(b));
                for k in -8..=8 {
                    let x = point(D::new(5 * k, 1));
                    let expected = if witness(k, n, a, b) {
                        x.clone().weaken(Decoration::Trv)
                    } else {
                        E::empty()
                    };
                    let pair = c.pown_rev_to_pair_in_with(n, &x, &mut cx)?;
                    assert_eq!(pair.0, expected, "{a} {b} {n} {k}");
                    assert!(pair.1.is_empty());
                    assert_eq!(c.pown_rev_in_with(n, &x, &mut cx)?, expected);
                    cases += 1;
                }
            }
        }
    }
    assert_eq!(cases, 6885);
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn signed_components_and_hull() -> Test {
    let mut cx = Context::UNLIMITED;
    let c = closed(D::from(4), D::from(16));
    let left = closed(D::new(-5, 1), D::new(-25, 2));
    let right = closed(D::new(25, 2), D::new(5, 1));
    let pair = c.pown_rev_to_pair_with(-2, &mut cx)?;
    assert_eq!(pair, (left.clone(), right.clone()));
    assert_eq!(c.pown_rev_with(-2, &mut cx)?, left.hull(right));
    let d = closed(D::new(-3, 1), D::ONE);
    let (a, b) = c.pown_rev_to_pair_in_with(-2, &d, &mut cx)?;
    assert_eq!(a, closed(D::new(-3, 1), D::new(-25, 2)));
    assert_eq!(b, closed(D::new(25, 2), D::new(5, 1)));
    let c = closed(D::from(-8), D::from(27));
    let expected = closed(D::from(-2), D::from(3));
    assert_eq!(c.pown_rev_to_pair_with(3, &mut cx)?, (expected, E::empty()));
    let c = closed(D::from(-8), -D::ONE);
    let expected = closed(-D::ONE, D::new(-5, 1));
    assert_eq!(c.pown_rev_with(-3, &mut cx)?, expected);
    assert!(c.pown_rev_with(-2, &mut cx)?.is_empty());
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn exclude_zero_before_closing_the_branches() -> Test {
    let mut cx = Context::UNLIMITED;
    let all = E::entire();
    let zero = point(D::ZERO);
    for n in [-1, -2, -3, -4] {
        assert!(zero.pown_rev_with(n, &mut cx)?.is_empty());
        assert!(all.pown_rev_in_with(n, &zero, &mut cx)?.is_empty());
        let (left, right) = all.pown_rev_to_pair_with(n, &mut cx)?;
        let (None, Some(hi)) = left.into_bounds().ok_or(ConversionError::Invalid)? else {
            return Err(ConversionError::Invalid.into());
        };
        let (Some(lo), None) = right.into_bounds().ok_or(ConversionError::Invalid)? else {
            return Err(ConversionError::Invalid.into());
        };
        assert!(hi.is_zero() && hi.is_sign_negative());
        assert!(lo.is_zero() && !lo.is_sign_negative());
    }
    let c = closed(D::ZERO, D::ONE);
    let left = E::new(None, Some(-D::ONE)).weaken(Decoration::Trv);
    let right = E::new(Some(D::ONE), None).weaken(Decoration::Trv);
    assert_eq!(c.pown_rev_to_pair_with(-2, &mut cx)?, (left, right.clone()));
    assert_eq!(c.pown_rev_to_pair_with(-3, &mut cx)?, (right, E::empty()));
    assert_eq!(
        c.pown_rev_in_with(0, &zero, &mut cx)?,
        zero.weaken(Decoration::Trv)
    );
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn clipping_precedes_directed_roots() -> Test {
    let mut cx = Context::new(2)?
        .with_rounding(Rounding::Down)
        .with_traps(Status::INEXACT);
    let c = point(D::from(2));
    for (n, a, b) in [
        (3, D::new(12, 1), D::new(13, 1)),
        (-3, D::new(79, 2), D::new(80, 2)),
    ] {
        for x in [point(a.clone()), point(b.clone())] {
            assert!(c.pown_rev_in_with(n, &x, &mut cx)?.is_empty());
        }
        assert!(cx.status().is_empty());
        assert_eq!(c.pown_rev_with(n, &mut cx)?, closed(a, b));
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert_eq!(cx.rounding, Rounding::Down);
        assert!(
            cx.clear_status()
                .contains(Status::INEXACT | Status::ROUNDED)
        );
    }
    // Rounding the cube root before reciprocating would widen this interval.
    let y = point(D::from(-7)).pown_rev_with(-3, &mut cx)?;
    assert_eq!(y, closed(D::new(-53, 2), D::new(-52, 2)));
    Ok(())
}

#[test]
fn selected_bounds_and_underflow() -> Test {
    let mut exact = Context::UNLIMITED;
    let c = closed(D::from(2), D::from(4));
    let hull = closed(D::from(-2), D::from(2));
    assert_eq!(c.pown_rev_with(2, &mut exact)?, hull);
    let invalid = Err(ConversionError::Invalid);
    assert_eq!(c.pown_rev_to_pair_with(2, &mut exact), invalid);
    assert!(exact.status().contains(Status::INVALID_OPERATION));

    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let c = point(D::new(1, -20));
    let (a, b) = c.pown_rev_to_pair_with(-2, &mut cx)?;
    assert_eq!(a, closed(D::new(-1, 4), -D::ZERO));
    assert_eq!(b, closed(D::ZERO, D::new(1, 4)));
    assert!(cx.clear_status().contains(Status::UNDERFLOW));
    let range = Err(ConversionError::Range);
    assert_eq!(c.pown_rev_with(2, &mut cx), range);
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn degree_and_comparison_budgets() -> Test {
    let mut cx = Context::new(12)?;
    let c = point(D::from(2));
    let range = Err(ConversionError::Range);
    for n in [i32::MIN, -1025, 1025, i32::MAX] {
        assert_eq!(c.pown_rev_with(n, &mut cx), range);
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    let x = point(format!("1.{}1", "0".repeat(98)).parse()?);
    let huge = point(D::from_parts(false, 1u8.into(), MAX_EXPONENT)?);
    for n in [-1024, 1024] {
        assert!(c.pown_rev_in_with(n, &huge, &mut cx)?.is_empty());
        assert!(huge.pown_rev_in_with(n, &x, &mut cx)?.is_empty());
        assert!(cx.status().is_empty());
        let t = if n < 0 {
            point(D::new(5, 1))
        } else {
            c.clone()
        };
        assert_eq!(t.pown_rev_in_with(n, &x, &mut cx), range);
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    let mut cx = Context::new(100)?;
    let hi: D = "1.000677130693066356678172784874647194837821984248737693869604067954757995800310399720395432556967528".parse()?;
    assert_eq!(c.pown_rev_with(1024, &mut cx)?, closed(-&hi, hi));
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn nai_and_empty_precede_degree_checks() -> Test {
    let mut cx = Context::UNLIMITED;
    for (c, x) in [(E::nai(), E::empty()), (E::empty(), E::nai())] {
        let (a, b) = c.pown_rev_to_pair_in_with(i32::MIN, &x, &mut cx)?;
        assert!(a.is_nai() && b.is_nai());
        assert!(c.pown_rev_in_with(0, &x, &mut cx)?.is_nai());
    }
    assert!(E::empty().pown_rev_with(i32::MIN, &mut cx)?.is_empty());
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn sharp_reciprocal_seventh_root_of_the_least_binary64() -> Test {
    // The adjacent binary64 values have significands m and m+1,
    // both scaled by 2^101. Compare their seventh powers exactly.
    let m = 0x0015_88ce_a3f0_93bdu64;
    let rhs = BigUint::from(1u8) << 1074usize;
    assert!((BigUint::from(m) << 101usize).pow(7) < rhs);
    assert!((BigUint::from(m + 1) << 101usize).pow(7) > rhs);
    let tiny = D::from(f64::from_bits(1));
    let mut cx = Context::new(80)?;
    for negative in [false, true] {
        let c = if negative {
            closed(-&tiny, -D::ZERO)
        } else {
            closed(D::ZERO, tiny.clone())
        };
        let z = c.pown_rev_with(-7, &mut cx)?;
        let (a, b) = z.into_bounds().ok_or(ConversionError::Invalid)?;
        let edge = if negative { b } else { a };
        let magnitude = edge.ok_or(ConversionError::Invalid)?.abs();
        let lower = magnitude.to_f64_round(Rounding::Floor).0;
        assert_eq!(lower.to_bits(), 0x4985_88ce_a3f0_93bd);
    }
    Ok(())
}

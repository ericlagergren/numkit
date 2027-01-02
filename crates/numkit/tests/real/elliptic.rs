//! Directed values, opposite monotonicity and the pole at m = 1.

use numkit::{
    Ball, Context, Decimal as D, Rounding,
    real::{Bounds, DecimalSet as RealSet, PartialRange, RealError, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;
type Evaluate = fn(&RealSet, usize) -> core::result::Result<SetImage, RealError>;
const BOTH: [Evaluate; 2] = [RealSet::elliptic_k_at, RealSet::elliptic_e_at];

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

fn ball(c: D, r: D) -> Result<RealSet> {
    Ok(Ball::new(c, r)?.into())
}

fn pair(lo: D, hi: D) -> Result<[RealSet; 2]> {
    let mut exact = Context::UNLIMITED;
    let mid = exact.add(&lo, &hi);
    let span = exact.sub(&hi, &lo);
    let c = exact.div(&mid, &D::from(2));
    let r = exact.div(&span, &D::from(2));
    Ok([Bounds::new(lo, hi)?.into(), ball(c, r)?])
}

#[test]
fn acb_samples_cover_both_directions() -> Result {
    let mut count = 0;
    for line in include_str!("elliptic_ranges.txt").lines() {
        let [lo, hi, kl, kh, el, eh]: [D; 6] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected six columns")?;
        let mut out = Context::new(68)?;
        let k = Bounds::new(kl, kh)?.round_with(&mut out)?;
        let e = Bounds::new(el, eh)?.round_with(&mut out)?;
        for m in pair(lo, hi)? {
            assert_eq!(defined(m.elliptic_k_at(68)?)?, k);
            assert_eq!(defined(m.elliptic_e_at(68)?)?, e);
            count += 2;
        }
    }
    assert_eq!(count, 32);
    Ok(())
}

#[test]
fn mpmath_points_and_signed_zeros() -> Result {
    let mut count = 0;
    for line in include_str!("../elliptic_integrals.txt").lines() {
        let mut fields = line.split_whitespace();
        let x: D = fields.next().ok_or("parameter")?.parse()?;
        let m = ball(x, D::ZERO)?;
        for evaluate in BOTH {
            let y: D = fields.next().ok_or("reference")?.parse()?;
            assert!(defined(evaluate(&m, 40)?)?.contains(y));
            count += 1;
        }
    }
    assert_eq!(count, 34);
    let half_pi = Bounds::new("1.57079632679".parse()?, "1.57079632680".parse()?)?;
    for z in [D::ZERO, -D::ZERO] {
        for m in [ball(z.clone(), D::ZERO)?, Bounds::singleton(z)?.into()] {
            for evaluate in BOTH {
                assert_eq!(defined(evaluate(&m, 12)?)?, half_pi);
            }
        }
    }
    Ok(())
}

#[test]
fn one_is_closed_only_for_the_second_kind() -> Result {
    let ray = SetImage::Partial(PartialRange::AtLeast(D::new(15707, 4)));
    let finite = Bounds::new(D::ONE, D::new(15708, 4))?;
    for m in pair(D::ZERO, D::ONE)? {
        assert_eq!(m.elliptic_k_at(5)?, ray);
        assert_eq!(defined(m.elliptic_e_at(5)?)?, finite);
    }
    let huge: D = "1e1000000000000000001".parse()?;
    for m in [ball(D::ONE, D::ONE)?, ball(huge.clone(), huge)?] {
        assert_eq!(m.elliptic_k_at(5)?, ray);
        assert_eq!(
            m.elliptic_e_at(5)?,
            SetImage::Partial(PartialRange::Bounded(finite.clone()))
        );
    }
    let one = Bounds::singleton(D::ONE)?;
    for m in pair(D::ONE, D::ONE)? {
        assert_eq!(m.elliptic_k_at(24)?, SetImage::Undefined);
        assert_eq!(defined(m.elliptic_e_at(24)?)?, one);
    }
    for m in pair(D::ONE, D::from(2))? {
        assert_eq!(m.elliptic_k_at(24)?, SetImage::Undefined);
        assert_eq!(
            m.elliptic_e_at(24)?,
            SetImage::Partial(PartialRange::Bounded(one.clone()))
        );
    }
    Ok(())
}

#[test]
fn nearly_touching_measurements() -> Result {
    let mut exact = Context::UNLIMITED;
    let inside = exact.sub(&D::ONE, &D::new(1, 5000));
    let outside = exact.add(&D::ONE, &D::new(1, 5000));
    let [i, b] = pair(D::ZERO, inside.clone())?;
    let finite = defined(b.elliptic_k_at(28)?)?;
    assert_eq!(finite, defined(i.elliptic_k_at(28)?)?);
    assert!(finite.as_bounds().1 > &D::from(5700));
    for m in pair(inside, outside.clone())? {
        let SetImage::Partial(PartialRange::AtLeast(k)) = m.elliptic_k_at(28)? else {
            return Err("missing pole".into());
        };
        assert!(k > D::from(5700) && k < *finite.as_bounds().1);
        let SetImage::Partial(PartialRange::Bounded(e)) = m.elliptic_e_at(28)? else {
            return Err("expected a bounded clip".into());
        };
        assert_eq!(e.as_bounds().0, &D::ONE);
        assert_eq!(e.as_bounds().1, &Context::new(28)?.next_plus(&D::ONE));
    }
    for m in pair(outside, D::from(2))? {
        for evaluate in BOTH {
            assert_eq!(evaluate(&m, 1)?, SetImage::Undefined);
        }
    }
    let narrow = exact.sub(&D::ONE, &D::new(1, 8300));
    let b = ball(narrow, D::new(1, 8301))?;
    assert_eq!(b.elliptic_k_at(12), Err(RealError::Unresolved));
    assert_eq!(defined(b.elliptic_e_at(12)?)?.as_bounds().0, &D::ONE);
    Ok(())
}

#[test]
fn legendre_relation_at_maximum_precision() -> Result {
    let m = ball(D::new(375, 3), D::ZERO)?;
    let other = ball(D::new(625, 3), D::ZERO)?;
    let k = defined(m.elliptic_k_at(512)?)?;
    let e = defined(m.elliptic_e_at(512)?)?;
    let kp = defined(other.elliptic_k_at(512)?)?;
    let ep = defined(other.elliptic_e_at(512)?)?;
    let mut cx = Context::new(540)?;
    let a = k.mul_with(&ep, &mut cx)?;
    let b = e.mul_with(&kp, &mut cx)?;
    let c = k.mul_with(&kp, &mut cx)?;
    let relation = a.add_with(&b, &mut cx)?.sub_with(&c, &mut cx)?;
    let half_pi = Bounds::new(
        cx.with_rounding(Rounding::Floor).frac_pi_2(),
        cx.with_rounding(Rounding::Ceiling).frac_pi_2(),
    )?;
    assert!(relation.encloses(half_pi));
    assert!(relation.width_with(&mut cx)? < D::new(1, 508));
    Ok(())
}

#[test]
fn negative_exponent_limit_and_budget() -> Result {
    let x = ball("-1e999999999999999998".parse()?, D::ZERO)?;
    let k = defined(x.elliptic_k_at(26)?)?;
    let e = defined(x.elliptic_e_at(26)?)?;
    assert!(k.as_bounds().0 > &D::ZERO && k.as_bounds().1 < &D::ONE);
    let root: D = "1e499999999999999999".parse()?;
    assert_eq!(e.as_bounds().0, &root);
    assert_eq!(e.as_bounds().1, &Context::new(26)?.next_plus(&root));
    for evaluate in BOTH {
        assert_eq!(evaluate(&RealSet::Empty, 1)?, SetImage::Empty);
        for p in [0, 513, usize::MAX] {
            assert_eq!(evaluate(&x, p), Err(RealError::Limit));
        }
    }
    Ok(())
}

#[test]
fn acb_rectangles_for_the_third_kind() -> Result {
    let mut rows = Vec::new();
    for line in include_str!("../elliptic_third.txt").lines() {
        let [n, m, lo, hi]: [D; 4] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected four columns")?;
        let out = if n == D::new(37, 2) { 512 } else { 40 };
        let x = ball(n.clone(), D::ZERO)?;
        let y = ball(m.clone(), D::ZERO)?;
        let reference = Bounds::new(lo.clone(), hi.clone())?;
        assert_eq!(
            defined(x.elliptic_pi_at(&y, out)?)?,
            reference.round_with(&mut Context::new(out)?)?
        );
        rows.push((n, m, lo, hi));
    }
    let (mut count, mut interior) = (0, 0);
    for (a, b, low, _) in &rows {
        for (c, d, _, high) in &rows {
            if a >= c || b >= d {
                continue;
            }
            let reference =
                Bounds::new(low.clone(), high.clone())?.round_with(&mut Context::new(40)?)?;
            for n in pair(a.clone(), c.clone())? {
                for m in pair(b.clone(), d.clone())? {
                    let value = defined(n.elliptic_pi_at(&m, 40)?)?;
                    assert_eq!(value, reference);
                    count += 1;
                    for (i, j, lo, hi) in &rows {
                        if a < i && i < c && b < j && j < d {
                            assert!(value.contains(lo.clone()) && value.contains(hi.clone()));
                            interior += 1;
                        }
                    }
                }
            }
        }
    }
    assert_eq!((rows.len(), count, interior), (19, 372, 836));
    Ok(())
}

#[test]
fn third_kind_coordinate_order_and_reductions() -> Result {
    for z in [D::ZERO, -D::ZERO] {
        let zero = ball(z, D::ZERO)?;
        let n = ball(D::new(75, 2), D::ZERO)?;
        let pi = defined(n.elliptic_pi_at(&zero, 8)?)?;
        assert_eq!(pi, Bounds::new("3.1415926".parse()?, "3.1415927".parse()?)?);
        for m in [n, ball(D::ZERO, D::ONE)?, ball(D::ONE, D::ZERO)?] {
            assert_eq!(zero.elliptic_pi_at(&m, 8)?, m.elliptic_k_at(8)?);
        }
    }
    // Apply Π(m|m) = E(m)/(1−m) only at individual points.
    for x in [D::from(-8), D::new(375, 3), D::new(99999, 5)] {
        let m = ball(x.clone(), D::ZERO)?;
        let mut cx = Context::new(92)?;
        let divisor = Bounds::singleton(cx.sub(&D::ONE, &x))?;
        let e = defined(m.elliptic_e_at(92)?)?;
        let reference = e.div_with(&divisor, &mut cx)?;
        assert!(defined(m.elliptic_pi_at(&m, 60)?)?.encloses(reference));
    }
    Ok(())
}

#[test]
fn either_true_pole_dominates_a_projected_pole() -> Result {
    let zero = ball(D::ZERO, D::ZERO)?;
    let mut exact = Context::UNLIMITED;
    let inside = exact.sub(&D::ONE, &D::new(1, 8300));
    let [_, near] = pair(D::ZERO, inside)?;
    let ray = SetImage::Partial(PartialRange::AtLeast(D::new(15707, 4)));
    for (n, m) in [(&near, &zero), (&zero, &near)] {
        assert_eq!(n.elliptic_pi_at(m, 5), Err(RealError::Unresolved));
    }
    for pole in [ball(D::ONE, D::ONE)?, ball(D::new(5, 1), D::new(5, 1))?] {
        for x in [&zero, &near, &pole] {
            assert_eq!(pole.elliptic_pi_at(x, 5)?, ray);
            assert_eq!(x.elliptic_pi_at(&pole, 5)?, ray);
        }
    }
    Ok(())
}

#[test]
fn third_kind_empty_and_outside_domains_precede_unsupported_work() -> Result {
    let zero = ball(D::ZERO, D::ZERO)?;
    let invalid = ball(D::from(2), D::ONE)?;
    let huge = ball("-1e1000000000000000001".parse()?, D::ONE)?;
    assert_eq!(zero.elliptic_pi_at(&huge, 5), Err(RealError::Limit));
    for other in [&zero, &invalid, &huge] {
        assert_eq!(other.elliptic_pi_at(&invalid, 5)?, SetImage::Undefined);
        assert_eq!(invalid.elliptic_pi_at(other, 5)?, SetImage::Undefined);
        assert_eq!(other.elliptic_pi_at(&RealSet::Empty, 5)?, SetImage::Empty);
        assert_eq!(RealSet::Empty.elliptic_pi_at(other, 5)?, SetImage::Empty);
    }
    for p in [0, 513, usize::MAX] {
        assert_eq!(zero.elliptic_pi_at(&zero, p), Err(RealError::Limit));
    }
    Ok(())
}

fn incomplete(phi: &RealSet, m: &RealSet, n: &RealSet, p: usize) -> Result<[Bounds; 3]> {
    Ok([
        defined(phi.elliptic_f_at(m, p)?)?,
        defined(phi.elliptic_e_inc_at(m, p)?)?,
        defined(n.elliptic_pi_inc_at(phi, m, p)?)?,
    ])
}

#[test]
fn acb_boxes_include_negative_and_mixed_amplitudes() -> Result {
    let mut count = 0;
    for line in include_str!("elliptic_incomplete_ranges.txt").lines() {
        let [a, b, c, d, e, f, fl, fh, el, eh, pl, ph]: [D; 12] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected twelve columns")?;
        let mut out = Context::new(32)?;
        let first = Bounds::new(fl, fh)?.round_with(&mut out)?;
        let second = Bounds::new(el, eh)?.round_with(&mut out)?;
        let third = Bounds::new(pl, ph)?.round_with(&mut out)?;
        let parameters = pair(c, d)?;
        let characteristics = pair(e, f)?;
        for phi in pair(a, b)? {
            for m in &parameters {
                assert_eq!(defined(phi.elliptic_f_at(m, 32)?)?, first);
                assert_eq!(defined(phi.elliptic_e_inc_at(m, 32)?)?, second);
                for n in &characteristics {
                    assert_eq!(defined(n.elliptic_pi_inc_at(&phi, m, 32)?)?, third);
                }
                count += 4;
            }
        }
    }
    assert_eq!(count, 112);
    Ok(())
}

#[test]
fn acb_incomplete_points_through_96_digits() -> Result {
    let mut count = 0;
    for line in include_str!("../elliptic_incomplete.txt").lines() {
        let [x, y, z, fl, fh, el, eh, pl, ph]: [D; 9] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected nine columns")?;
        let p = if x == D::ONE && y == D::new(5, 1) {
            96
        } else {
            34
        };
        let phi = ball(x, D::ZERO)?;
        let m = ball(y, D::ZERO)?;
        let n = ball(z, D::ZERO)?;
        let mut out = Context::new(p)?;
        for (value, (lo, hi)) in
            incomplete(&phi, &m, &n, p)?
                .into_iter()
                .zip([(fl, fh), (el, eh), (pl, ph)])
        {
            assert_eq!(value, Bounds::new(lo, hi)?.round_with(&mut out)?);
            count += 1;
        }
    }
    assert_eq!(count, 33);
    Ok(())
}

#[test]
fn incomplete_signed_zero_and_true_underflow() -> Result {
    let one = ball(D::ONE, D::ZERO)?;
    let first = Context::new(12)?.next_plus(&D::ZERO);
    for negative in [false, true] {
        let sign = |x: D| if negative { -x } else { x };
        let zero = sign(D::ZERO);
        let single = ball(zero.clone(), D::ZERO)?;
        let half = D::new(5, 1);
        let tangent = ball(sign(half.clone()), half)?;
        let tiny = ball(sign("1e-1000000000000004000".parse()?), D::ZERO)?;
        for phi in [&single, &tangent, &tiny] {
            for range in incomplete(phi, &one, &one, 12)? {
                let (lo, hi) = range.as_bounds();
                let (near, far) = if negative { (hi, lo) } else { (lo, hi) };
                assert!(near.is_zero() && near.is_sign_negative() == negative);
                assert_eq!(far.is_sign_negative(), negative);
                if phi == &tiny {
                    assert_eq!(*far, sign(first.clone()));
                }
            }
        }
    }
    Ok(())
}

#[test]
fn incomplete_tiny_corrections() -> Result {
    let x = D::new(1, 3000);
    let phi = ball(x.clone(), D::ZERO)?;
    let half = ball(D::new(5, 1), D::ZERO)?;
    let neg = ball(D::new(-5, 1), D::ZERO)?;
    let n = ball(D::new(25, 2), D::ZERO)?;
    let mut cx = Context::new(17)?;
    let above = Bounds::new(x.clone(), cx.next_plus(&x))?;
    let below = Bounds::new(cx.next_minus(&x), x)?;
    assert_eq!(defined(phi.elliptic_f_at(&half, 17)?)?, above);
    assert_eq!(defined(phi.elliptic_e_inc_at(&half, 17)?)?, below);
    // The cubic term vanishes for m + 2n = 0.
    assert_eq!(defined(n.elliptic_pi_inc_at(&phi, &neg, 17)?)?, above);
    let almost: D = format!("0.{}e-400", "9".repeat(300)).parse()?;
    let hard = ball(almost, D::ZERO)?;
    // F(φ, 1) = φ + φ³/6 + … lies strictly below 10⁻⁴⁰⁰.
    let mut cx = Context::new(34)?;
    let ceiling = D::new(1, 400);
    let expected = Bounds::new(cx.next_minus(&ceiling), ceiling)?;
    assert_eq!(
        defined(hard.elliptic_f_at(&ball(D::ONE, D::ZERO)?, 34)?)?,
        expected
    );
    Ok(())
}

#[test]
fn incomplete_box_is_a_work_limit() -> Result {
    let zero = ball(D::ZERO, D::ZERO)?;
    let empty = RealSet::Empty;
    for bad in [
        ball(D::from(2), D::ZERO)?,
        ball(D::new(-1, 400), D::ONE)?,
        ball(D::ONE, D::new(1, 400))?,
    ] {
        assert_eq!(bad.elliptic_f_at(&zero, 1), Err(RealError::Limit));
        assert_eq!(zero.elliptic_e_inc_at(&bad, 1), Err(RealError::Limit));
        assert_eq!(
            bad.elliptic_pi_inc_at(&zero, &zero, 1),
            Err(RealError::Limit)
        );
        assert_eq!(
            zero.elliptic_pi_inc_at(&bad, &zero, 1),
            Err(RealError::Limit)
        );
        assert_eq!(
            zero.elliptic_pi_inc_at(&zero, &bad, 1),
            Err(RealError::Limit)
        );
        assert_eq!(empty.elliptic_f_at(&bad, 1)?, SetImage::Empty);
        assert_eq!(bad.elliptic_e_inc_at(&empty, 1)?, SetImage::Empty);
        assert_eq!(bad.elliptic_pi_inc_at(&empty, &bad, 1)?, SetImage::Empty);
    }
    for p in [0, 97, usize::MAX] {
        assert_eq!(zero.elliptic_f_at(&zero, p), Err(RealError::Limit));
        assert_eq!(zero.elliptic_e_inc_at(&zero, p), Err(RealError::Limit));
        assert_eq!(
            zero.elliptic_pi_inc_at(&zero, &zero, p),
            Err(RealError::Limit)
        );
    }
    Ok(())
}

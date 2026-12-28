//! Directed values, opposite monotonicity and the pole at m = 1.

use numkit::{Ball, Context, Decimal as D, Rounding};
use numkit_real::{Bounds, DecimalSet as RealSet, PartialRange, RealError, SetImage};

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
    for line in include_str!("../../numkit/tests/elliptic_integrals.txt").lines() {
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

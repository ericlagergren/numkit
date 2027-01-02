//! Critical points, near-root interpolation and directed Airy limits.

use numkit::{
    Ball, Context, Decimal as D,
    real::{Bounds, DecimalSet as RealSet, RealError, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;
type Evaluate = fn(&RealSet, usize) -> core::result::Result<SetImage, RealError>;
const BOTH: [Evaluate; 2] = [RealSet::airy_ai_at, RealSet::airy_bi_at];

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
fn arb_windows_include_all_stationary_values() -> Result {
    let mut comparisons = 0;
    let mut turns = 0;
    for line in include_str!("airy_ranges.txt").lines() {
        let mut fields = line.split_whitespace();
        let a: D = fields.next().ok_or("lower")?.parse()?;
        let b: D = fields.next().ok_or("upper")?.parse()?;
        let window = pair(a.clone(), b.clone())?;
        for evaluate in BOTH {
            let n: u32 = fields.next().ok_or("turns")?.parse()?;
            turns += n;
            let lo = fields.next().ok_or("minimum")?.parse()?;
            let hi = fields.next().ok_or("maximum")?.parse()?;
            let truth = Bounds::new(lo, hi)?;
            let mut cx = Context::new(34)?;
            for arg in &window {
                let y = defined(evaluate(arg, 34)?)?;
                assert!(y.encloses(truth.clone()), "{arg:?}: {y:?} vs {truth:?}");
                if a >= D::ZERO {
                    assert_eq!(y, truth.round_with(&mut cx)?);
                } else if b == D::from(-16) {
                    assert!(y.width_with(&mut cx)? < D::new(57, 2));
                } else if n == 1 && b < D::ZERO {
                    let left = defined(evaluate(&ball(a.clone(), D::ZERO)?, 34)?)?;
                    let right = defined(evaluate(&ball(b.clone(), D::ZERO)?, 34)?)?;
                    assert!(!left.hull(right).encloses(truth.clone()));
                    assert!(y.width_with(&mut cx)? < D::new(2, 10));
                } else if b < D::ZERO && truth.contains_zero() && n == 0 {
                    assert!(y.width_with(&mut cx)? < D::new(2, 110));
                }
                comparisons += 1;
            }
        }
        assert!(fields.next().is_none());
    }
    assert_eq!((comparisons, turns), (44, 143));
    Ok(())
}

#[test]
fn singleton_arb_brackets_through_maximum_precision() -> Result {
    let mut count = 0;
    for line in include_str!("../airy.txt").lines() {
        let [x, al, ah, bl, bh]: [D; 5] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected five columns")?;
        let p = if x == D::from(32) { 512 } else { 40 };
        let arg = ball(x, D::ZERO)?;
        let mut cx = Context::new(p)?;
        for (evaluate, (lo, hi)) in BOTH.into_iter().zip([(al, ah), (bl, bh)]) {
            assert_eq!(
                defined(evaluate(&arg, p)?)?,
                Bounds::new(lo, hi)?.round_with(&mut cx)?
            );
            count += 1;
        }
    }
    assert_eq!(count, 40);
    Ok(())
}

#[test]
fn limits_of_the_chord_bound_and_split_at_zero() -> Result {
    let mut exact = Context::UNLIMITED;
    let eps = D::new(1, 120);
    for x in [D::new(-2, 0), D::new(-1, 0)] {
        for a in [exact.sub(&x, &eps), x.clone(), exact.add(&x, &eps)] {
            let ends = Bounds::new(a.clone(), D::ZERO)?;
            let full = Bounds::new(a.clone(), D::from(2))?;
            let positive = Bounds::new(D::ZERO, D::from(2))?;
            for evaluate in BOTH {
                let left = defined(evaluate(&ends.clone().into(), 12)?)?;
                let right = defined(evaluate(&positive.clone().into(), 12)?)?;
                let all = defined(evaluate(&full.clone().into(), 12)?)?;
                assert_eq!(all, left.hull(right));
            }
        }
    }
    for evaluate in BOTH {
        let zero = evaluate(&ball(D::ZERO, D::ZERO)?, 12)?;
        assert_eq!(evaluate(&ball(-D::ZERO, D::ZERO)?, 12)?, zero);
        let tiny = ball(D::ZERO, "1e-1000000000000004000".parse()?)?;
        let y = defined(evaluate(&tiny, 12)?)?;
        assert!(y.encloses(defined(zero)?));
    }
    Ok(())
}

#[test]
fn near_root_enclosures() -> Result {
    let hard: D = include_str!("../airy_root.txt").trim().parse()?;
    let x = RealSet::from(Bounds::new(D::from(-4), hard)?);
    let ai = defined(x.airy_ai_at(12)?)?;
    assert!(ai.contains("-3.895484365135843e-1101".parse::<D>()?));
    assert!(ai.contains(D::new(-37, 2)));
    let y = defined(x.airy_bi_at(12)?)?;
    assert!(Bounds::new(-D::ONE, D::ONE)?.encloses(y.clone()));
    assert!(y.contains_zero());
    Ok(())
}

#[test]
fn work_window_is_closed_and_never_clipped() -> Result {
    for evaluate in BOTH {
        assert_eq!(evaluate(&RealSet::Empty, 1)?, SetImage::Empty);
        let full = ball(D::ZERO, D::from(32))?;
        assert!(matches!(evaluate(&full, 1)?, SetImage::Defined(_)));
        for p in [0, usize::MAX] {
            assert_eq!(evaluate(&full, p), Err(RealError::Limit));
        }
        for arg in [
            ball(D::from(-32), D::new(1, 4000))?,
            ball(D::from(32), D::new(1, 4000))?,
            ball(D::ZERO, D::from(33))?,
            Bounds::new(D::from(-33), D::ZERO)?.into(),
        ] {
            assert_eq!(evaluate(&arg, 1), Err(RealError::Limit));
        }
    }
    Ok(())
}

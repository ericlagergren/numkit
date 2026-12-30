//! Independent shift references, zero contacts and Hurwitz identities.

use numkit::{
    Ball, Context, Decimal as D,
    real::{Bounds, DecimalSet as RealSet, PartialRange, RealError, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

fn interval(a: D, b: D) -> Result<RealSet> {
    Ok(Bounds::new(a, b)?.into())
}

fn ball(c: D, r: D) -> Result<RealSet> {
    Ok(Ball::new(c, r)?.into())
}

#[test]
fn independent_arb_points_including_pole_neighbours() -> Result {
    let mut count = 0;
    for line in include_str!("../hurwitz_zeta.txt").lines() {
        let [s, a, lo, hi]: [D; 4] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected four columns")?;
        let precision = if s == D::from(64) || s == D::new(15, 1) {
            96
        } else {
            34
        };
        let y = Bounds::new(lo, hi)?.round_with(&mut Context::new(precision)?)?;
        let input = interval(a.clone(), a)?;
        assert_eq!(defined(input.hurwitz_zeta_at(&s, precision)?)?, y, "{line}");
        count += 1;
    }
    assert_eq!(count, 19);
    Ok(())
}

#[test]
fn recurrence_and_order_reversing_endpoints() -> Result {
    let half = D::new(5, 1);
    let mut cx = Context::new(42)?;
    // ζ(s,a) − ζ(s,a+1) = a^(−s) on both sides of the pole.
    for (s, a, width) in [
        (half.clone(), D::new(25, 2), 2),
        (D::from(2), half.clone(), 4),
        (D::from(3), D::ONE, 1),
    ] {
        let b = cx.add(&a, &D::ONE);
        let center = cx.add(&a, &half);
        let x = interval(a, b)?;
        let y = defined(x.hurwitz_zeta_at(&s, 34)?)?;
        let other = ball(center, half.clone())?;
        assert_eq!(defined(other.hurwitz_zeta_at(&s, 34)?)?, y);
        let gap = y.width_with(&mut cx)?;
        assert!(gap >= D::from(width));
        assert!(gap <= cx.add(&D::from(width), &D::new(1, 31)));
        if s == half {
            assert!(y.contains_zero());
        }
    }
    // ζ(2,1/2) = π²/2 and ζ(2,1) = π²/6.
    let pi = cx.frac_pi_2();
    let square = cx.mul(&pi, &pi);
    let high = cx.mul(&square, &D::from(2));
    let low = cx.div(&high, &D::from(3));
    let target = Bounds::new(low, high)?.round_with(&mut Context::new(25)?)?;
    let x = interval(half, D::ONE)?;
    assert_eq!(defined(x.hurwitz_zeta_at(&D::from(2), 25)?)?, target);
    Ok(())
}

#[test]
fn zero_contact_and_order_zero_limit() -> Result {
    let half = D::new(5, 1);
    let tiny = D::new(1, 220);
    let mut exact = Context::UNLIMITED;
    let under = exact.sub(&D::ONE, &tiny);
    let over = exact.add(&D::ONE, &tiny);
    let s = D::from(2);
    let touching = ball(D::ONE, D::ONE)?;
    let partial = interval(D::ZERO, D::from(2))?.hurwitz_zeta_at(&s, 20)?;
    assert!(matches!(
        partial,
        SetImage::Partial(PartialRange::AtLeast(_))
    ));
    assert_eq!(touching.hurwitz_zeta_at(&s, 20)?, partial);
    assert_eq!(
        ball(D::ONE, over.clone())?.hurwitz_zeta_at(&s, 20)?,
        partial
    );
    let positive = defined(ball(D::ONE, under)?.hurwitz_zeta_at(&s, 20)?)?;
    assert!(positive.as_bounds().1 > &D::new(1, -440));
    let left = ball(-D::ONE, D::ONE)?;
    assert_eq!(left.hurwitz_zeta_at(&s, 20)?, SetImage::Undefined);
    let sliver = ball(-D::ONE, over)?.hurwitz_zeta_at(&s, 20)?;
    assert_eq!(
        sliver,
        SetImage::Partial(PartialRange::AtLeast(D::new(1, -440)))
    );
    let bounded = SetImage::Partial(PartialRange::Bounded(Bounds::new(
        D::new(-15, 1),
        half.clone(),
    )?));
    assert_eq!(touching.hurwitz_zeta_at(&D::ZERO, 4)?, bounded);
    assert_eq!(
        interval(D::ZERO, D::from(2))?.hurwitz_zeta_at(&-D::ZERO, 4)?,
        bounded
    );
    let centered = ball(half, tiny.clone())?;
    let image = defined(centered.hurwitz_zeta_at(&D::ZERO, 3)?)?;
    assert_eq!(image, Bounds::new(-&tiny, tiny)?);
    Ok(())
}

#[test]
fn extreme_shifts_and_limits() -> Result {
    let two = D::from(2);
    for (shift, leading) in [
        ("1e-1000", "1e2000"),
        ("1e1000", "1e-1000"),
        ("1e-1001", "1e2002"),
        ("1e1001", "1e-1001"),
    ] {
        let a = ball(shift.parse()?, D::ZERO)?;
        let y: D = leading.parse()?;
        let next = Context::new(16)?.next_plus(&y);
        let got = defined(a.hurwitz_zeta_at(&two, 16)?)?;
        assert_eq!(got, Bounds::new(y, next)?);
    }
    let huge = interval("-1e1000000000000000001".parse()?, D::ONE)?;
    let clipped = interval(D::ZERO, D::ONE)?;
    assert_eq!(
        huge.hurwitz_zeta_at(&two, 1)?,
        clipped.hurwitz_zeta_at(&two, 1)?
    );
    assert_eq!(RealSet::Empty.hurwitz_zeta_at(&two, 16)?, SetImage::Empty);
    for s in [D::NAN, D::INFINITY, -D::ONE, D::ONE] {
        assert_eq!(clipped.hurwitz_zeta_at(&s, 16), Err(RealError::Domain));
    }
    for (s, y) in [
        (D::new(6401, 2), D::ONE),
        (
            D::new(1, 1001),
            Context::new(16)?.next_minus(&D::new(-5, 1)),
        ),
    ] {
        assert_eq!(
            clipped.hurwitz_zeta_at(&s, 16)?,
            SetImage::Partial(PartialRange::AtLeast(y))
        );
    }
    for p in [0, usize::MAX] {
        assert_eq!(clipped.hurwitz_zeta_at(&D::ZERO, p), Err(RealError::Limit));
    }
    // The displacement of the leading term requires more than 300 places.
    let hard: D = format!("1.{}1e-400", "0".repeat(299)).parse()?;
    let x = interval(hard.clone(), hard)?;
    let top = D::new(1, -800);
    let lo = Context::new(34)?.next_minus(&top);
    assert_eq!(
        defined(x.hurwitz_zeta_at(&two, 34)?)?,
        Bounds::new(lo, top)?
    );
    Ok(())
}

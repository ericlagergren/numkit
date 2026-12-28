//! Half-step gamma and odd chi-square densities.

use numkit::{Ball, Context, Decimal as D, MAX_EXPONENT, Rounding};
use numkit_real::{Bounds, PartialRange, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn pair(a: i32, b: i32) -> Result<[RealSet; 2]> {
    let lo = D::from(a);
    let hi = D::from(b);
    let center = D::new(i128::from(a + b) * 5, 1);
    let radius = D::new(i128::from(b - a) * 5, 1);
    Ok([
        Bounds::new(lo, hi)?.into(),
        Ball::new(center, radius)?.into(),
    ])
}

fn defined(y: SetImage) -> Result<Bounds> {
    match y {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

#[test]
fn all_odd_degrees_against_arb() -> Result {
    let mut count = 0;
    for line in include_str!("half_density.txt").lines() {
        let [df, t, a, b]: [&str; 4] = line
            .split_whitespace()
            .collect::<Vec<_>>()
            .try_into()
            .map_err(|_| "missing density field")?;
        let df: u32 = df.parse()?;
        assert_eq!(df, 2 * count + 1);
        let shape = D::new(5 * i128::from(df), 1);
        let p = if df == 127 { 256 } else { 28 };
        let x = point(D::new(t.parse::<i128>()? * 125, 3))?;
        let reference = Bounds::new(a.parse()?, b.parse()?)?.round_with(&mut Context::new(p)?)?;
        let chi = x.chi_square_pdf_at(df, p)?;
        assert_eq!(chi, x.gamma_pdf_at(&shape, &D::from(2), p)?);
        assert_eq!(defined(chi)?, reference, "df={df}");
        count += 1;
    }
    assert_eq!(count, 64);
    Ok(())
}

#[test]
fn signed_zero_singularity_and_both_contacts() -> Result {
    let zero = Bounds::singleton(D::ZERO)?;
    for x in [D::ZERO, -D::ZERO] {
        assert_eq!(point(x)?.chi_square_pdf_at(1, 7)?, SetImage::Undefined);
    }
    for x in pair(-2, -1)? {
        assert_eq!(defined(x.chi_square_pdf_at(1, 7)?)?, zero);
    }
    for x in pair(-2, 0)? {
        assert_eq!(
            x.chi_square_pdf_at(1, 7)?,
            SetImage::Partial(PartialRange::Bounded(zero.clone()))
        );
        assert_eq!(defined(x.chi_square_pdf_at(3, 7)?)?, zero);
    }
    for x in pair(0, 1)? {
        assert_eq!(
            x.chi_square_pdf_at(1, 7)?,
            SetImage::Partial(PartialRange::AtLeast(D::new(2419707, 7)))
        );
    }
    for x in pair(-2, 1)? {
        assert_eq!(
            x.chi_square_pdf_at(1, 7)?,
            SetImage::Partial(PartialRange::AtLeast(D::ZERO))
        );
        assert_eq!(
            defined(x.chi_square_pdf_at(3, 7)?)?,
            Bounds::new(D::ZERO, D::new(2419708, 7))?
        );
    }
    Ok(())
}

#[test]
fn interior_mode_and_both_slopes() -> Result {
    // df=7 gives a maximum at x=5, which exceeds both endpoint densities.
    for (a, b, lo, hi) in [
        (1, 3, "0.01613138", "0.09250820"),
        (3, 7, "0.09250819", "0.1220416"),
        (5, 7, "0.1041197", "0.1220416"),
    ] {
        let expected = Bounds::new(lo.parse()?, hi.parse()?)?;
        for x in pair(a, b)? {
            assert_eq!(defined(x.chi_square_pdf_at(7, 7)?)?, expected);
        }
    }
    for x in pair(1, 3)? {
        assert_eq!(
            defined(x.chi_square_pdf_at(1, 7)?)?,
            Bounds::new(D::new(5139344, 8), D::new(2419708, 7))?
        );
    }
    Ok(())
}

#[test]
fn tiny_positive_endpoint_survives_projection_and_ratio_underflow() -> Result {
    let tiny = |n: u8, loss| D::from_parts(false, n.into(), -MAX_EXPONENT - loss);
    let ball = Ball::new(tiny(2, 96)?, tiny(1, 96)?)?;
    let mut down = Context::new(52)?.with_rounding(Rounding::Floor);
    assert!(down.sub(ball.center(), ball.radius()).is_zero());
    let interval = RealSet::from(Bounds::new(tiny(1, 96)?, tiny(3, 96)?)?);
    let y = defined(RealSet::from(ball).chi_square_pdf_at(1, 8)?)?;
    assert_eq!(defined(interval.chi_square_pdf_at(1, 8)?)?, y);
    assert!(*y.as_bounds().0 > D::ZERO);
    assert!(y.as_bounds().0.adjusted() > MAX_EXPONENT / 2);
    let lost = RealSet::from(Ball::new(tiny(2, 8300)?, tiny(1, 8300)?)?);
    assert_eq!(lost.chi_square_pdf_at(1, 8), Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn scaling_recovers_far_tail_densities() -> Result {
    // mpmath at 160 and 300 digits. With a = n+1/2 and scale = 10^e
    // evaluate ((a−1) ln u−u−ln Γ(a))/ln(10)−e before exponentiation.
    for (n, u, e, value) in [
        (
            0,
            2_302_585_092_994_046_200u64,
            -400,
            "3.035135935487603826465091104568538545305135954298813557356e-999999999999999834",
        ),
        (
            63,
            4_605_170_185_988_092_400u64,
            -MAX_EXPONENT + 100,
            "7.58354320318862733137053640783068522862812727572237679329e-999999999999999470",
        ),
    ] {
        let x = point(D::from_parts(false, u.into(), e)?)?;
        let shape = D::new(10 * n + 5, 1);
        let scale = D::from_parts(false, 1u8.into(), e)?;
        let target: D = value.parse()?;
        for p in [7, 16, 34] {
            let density = defined(x.gamma_pdf_at(&shape, &scale, p)?)?;
            let mut cx = Context::new(80)?;
            assert!(density.contains(target.clone()), "{p} digits, {density}");
            assert!(*density.as_bounds().0 > D::ZERO);
            let tolerance = cx.mul(&target, &D::new(2, p as i32 - 1));
            assert!(density.width_with(&mut cx)? <= tolerance);
        }
    }
    let scale = D::from_parts(false, 1u8.into(), -MAX_EXPONENT + 10)?;
    let first = Context::new(16)?.next_plus(&D::ZERO);
    let tiny = Bounds::new(D::ZERO, first)?;
    for x in [
        D::from_parts(false, 1u8.into(), -MAX_EXPONENT + 29)?,
        D::from_parts(false, 1u8.into(), MAX_EXPONENT)?,
    ] {
        assert_eq!(
            defined(point(x)?.gamma_pdf_at(&D::new(635, 1), &scale, 16)?)?,
            tiny
        );
    }
    Ok(())
}

#[test]
fn exact_half_steps_and_budgets() -> Result {
    let mut exact = Context::UNLIMITED;
    let near = exact.add(&D::new(5, 1), &D::new(1, 5000));
    assert_eq!(
        RealSet::Empty.gamma_pdf_at(&near, &D::ONE, 16),
        Err(RealError::Limit)
    );
    for p in [0, 257, usize::MAX] {
        assert_eq!(
            RealSet::Empty.chi_square_pdf_at(1, p),
            Err(RealError::Limit)
        );
    }
    assert_eq!(RealSet::Empty.chi_square_pdf_at(127, 256)?, SetImage::Empty);
    let tiny = D::from_parts(false, 1u8.into(), -MAX_EXPONENT - 20)?;
    let x = point(tiny.clone())?;
    assert_eq!(
        x.gamma_pdf_at(&D::new(5, 1), &tiny, 16),
        Err(RealError::Limit)
    );
    Ok(())
}

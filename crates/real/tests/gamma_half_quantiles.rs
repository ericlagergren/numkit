//! Scaled gamma quantiles at nonintegral half steps and odd chi-square laws.

use numkit::{Ball, Context, ConversionError, Decimal as D, MAX_EXPONENT};
use numkit_real::{Bounds, DecimalSet as RealSet, PartialRange, RealError, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;
const HALF: D = D::new(5, 1);
const TWO: D = D::new(2, 0);

fn point(p: D) -> Result<RealSet> {
    Ok(Bounds::singleton(p)?.into())
}

fn defined(y: SetImage) -> Result<Bounds> {
    match y {
        SetImage::Defined(b) => Ok(b),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

#[test]
fn direct_incomplete_gamma_brackets() -> Result {
    let mut count = 0;
    for row in include_str!("gamma_half_quantiles.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let df: u32 = fields.next().ok_or("degrees")?.parse()?;
        let upper = fields.next().ok_or("tail")? == "1";
        let p: D = fields.next().ok_or("p")?.parse()?;
        let a: D = fields.next().ok_or("lower")?.parse()?;
        let b: D = fields.next().ok_or("upper")?.parse()?;
        let reference = Bounds::new(a, b)?;
        let shape = D::new(5 * i128::from(df), 1);
        let x = point(p.clone())?;
        let mut cx = Context::new(34)?;
        let unit = if upper {
            x.gamma_isf_at(&shape, &D::ONE, 34)?
        } else {
            x.gamma_inv_at(&shape, &D::ONE, 34)?
        };
        assert_eq!(defined(unit)?, reference.round_with(&mut cx)?, "{row}");
        let chi = if upper {
            x.chi_square_isf_at(df, 16)?
        } else {
            x.chi_square_inv_at(df, 16)?
        };
        // These two switch witnesses differ from 64 by less than
        // the 16-digit solve's stopping tolerance. The valid working
        // bracket can extend one extra grid value across 128.
        let mut low = Context::new(16)?;
        let doubled = reference.add_with(&reference, &mut low)?;
        let (a, b) = doubled.as_bounds();
        let allowed = Bounds::new(low.next_minus(a), low.next_plus(b))?;
        let actual = defined(chi)?;
        assert!(actual.encloses(doubled), "{row}");
        assert!(allowed.encloses(actual), "{row}");
        count += 1;
    }
    assert_eq!(count, 12);
    Ok(())
}

#[test]
fn transition_and_forward_limit() -> Result {
    // Q(1/2,64) lies strictly between the chosen probabilities.
    // This exercises both erfc and the Mills ratio near the switch.
    let a: D = "1.122429717298292707996788844317e-29".parse()?;
    let b: D = "1.122429717298292707996788844318e-29".parse()?;
    let q = RealSet::from(Bounds::new(a.clone(), b.clone())?);
    let x = defined(q.gamma_isf_at(&HALF, &D::ONE, 34)?)?;
    let boundary = D::from(64);
    let (lo, hi) = x.as_bounds();
    assert!(*lo < boundary && *hi > boundary);
    let direct = defined(point(boundary)?.gamma_q_half_at(0, 48)?)?;
    assert!(*direct.as_bounds().0 > a && *direct.as_bounds().1 < b);
    assert_eq!(
        RealSet::from(x).gamma_q_half_at(0, 34),
        Err(RealError::Limit)
    );
    Ok(())
}

#[test]
fn measured_complements_and_directed_scaling() -> Result {
    let mut cx = Context::UNLIMITED;
    let tiny = D::new(1, 120);
    let center = cx.sub(&D::ONE, &D::new(2, 120));
    let near = RealSet::from(Ball::new(center, tiny.clone())?);
    let tail = RealSet::from(Bounds::new(tiny, D::new(3, 120))?);
    let scale = D::new(3125, 3);
    let shape = D::new(15, 1);
    let x = defined(near.gamma_inv_at(&shape, &scale, 16)?)?;
    assert_eq!(x, defined(tail.gamma_isf_at(&shape, &scale, 16)?)?);
    let unit = defined(tail.gamma_isf_at(&shape, &D::ONE, 34)?)?;
    let scaled = unit.mul_with(&Bounds::singleton(scale)?, &mut Context::new(16)?)?;
    assert_eq!(x, scaled);
    assert_eq!(
        near.chi_square_inv_at(3, 7)?,
        tail.gamma_isf_at(&shape, &TWO, 7)?
    );
    let median = point(HALF)?;
    let small = D::from_parts(false, 1u8.into(), -MAX_EXPONENT - 1000)?;
    let under = defined(median.gamma_inv_at(&HALF, &small, 7)?)?;
    assert_eq!(under.as_bounds().0, &D::ZERO);
    assert!(*under.as_bounds().1 > D::ZERO);
    let huge = D::from_parts(false, 9u8.into(), MAX_EXPONENT)?;
    let error = median.gamma_inv_at(&D::new(635, 1), &huge, 7);
    assert_eq!(error, Err(RealError::Arithmetic(ConversionError::Range)));
    Ok(())
}

#[test]
fn open_and_closed_endpoints() -> Result {
    let zero = point(D::ZERO)?;
    let one = point(D::ONE)?;
    let exact = SetImage::Defined(Bounds::singleton(D::ZERO)?);
    for df in (1..128).step_by(2) {
        assert_eq!(zero.chi_square_inv_at(df, 34)?, exact);
        assert_eq!(one.chi_square_isf_at(df, 34)?, exact);
        assert_eq!(one.chi_square_inv_at(df, 16)?, SetImage::Undefined);
        assert_eq!(zero.chi_square_isf_at(df, 16)?, SetImage::Undefined);
    }
    let all = RealSet::from(Ball::new(HALF, D::ONE)?);
    let ray = SetImage::Partial(PartialRange::AtLeast(D::ZERO));
    assert_eq!(all.chi_square_inv_at(127, 1)?, ray);
    let left = RealSet::from(Bounds::new(D::ZERO, HALF)?);
    let right = RealSet::from(Bounds::new(HALF, D::ONE)?);
    let ray = SetImage::Partial(PartialRange::AtLeast(D::new(4549364, 7)));
    assert_eq!(left.chi_square_isf_at(1, 7)?, ray);
    assert_eq!(right.chi_square_inv_at(1, 7)?, ray);
    let below = RealSet::from(Ball::new(-D::ONE, D::ONE)?);
    let contact = SetImage::Partial(PartialRange::Bounded(Bounds::singleton(D::ZERO)?));
    assert_eq!(below.gamma_inv_at(&HALF, &TWO, 16)?, contact);
    assert_eq!(below.gamma_isf_at(&HALF, &TWO, 16)?, SetImage::Undefined);
    Ok(())
}

#[test]
fn cutoff_and_shape_recognition() -> Result {
    let small = point(D::new(1, 1001))?;
    assert_eq!(small.chi_square_inv_at(1, 16), Err(RealError::Limit));
    assert_eq!(small.gamma_isf_at(&HALF, &TWO, 16), Err(RealError::Limit));
    let x = RealSet::Empty;
    assert_eq!(x.chi_square_inv_at(127, 34)?, SetImage::Empty);
    assert_eq!(x.gamma_p_inv_at(u32::MAX, 7), Err(RealError::Limit));
    assert_eq!(x.gamma_q_inv_at(1 << 31, 7), Err(RealError::Limit));
    let near = Context::UNLIMITED.clone().add(&HALF, &D::new(1, 200));
    for shape in [near, D::new(645, 1)] {
        assert_eq!(x.gamma_inv_at(&shape, &TWO, 16), Err(RealError::Limit));
    }
    Ok(())
}

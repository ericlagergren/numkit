//! Scaled inverse gamma and even-degree chi-square probabilities.

use numkit::{Ball, Context, ConversionError, Decimal as D, MAX_EXPONENT};
use numkit_real::{Bounds, DecimalSet as RealSet, PartialRange, RealError, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(p: D) -> Result<RealSet> {
    Ok(Bounds::singleton(p)?.into())
}

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(x) => Ok(x),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

#[test]
fn invert_scaled_density_integrals() -> Result {
    let mut count = 0;
    let mut exact = Context::UNLIMITED;
    for row in include_str!("gamma.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let n: u32 = fields.next().ok_or("shape")?.parse()?;
        let argument = fields.next().ok_or("argument")?;
        if !matches!(
            (n, argument),
            (1, "1e-80" | "1" | "1000")
                | (7, "6.99" | "7" | "7.01")
                | (64, "1" | "64" | "128" | "1000")
        ) {
            continue;
        }
        let x: D = argument.parse()?;
        let scale = D::new(3125, 3);
        let expected = exact.mul(&x, &scale);
        let shape = D::from(n);
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("probability")?.parse()?) };
        let p = Bounds::new(read()?, read()?)?;
        let q = Bounds::new(read()?, read()?)?;
        for (upper, range) in [(false, p), (true, q)] {
            // At x = 1000 only the Q reference retains the small tail.
            if !upper && range.contains(D::ONE) {
                continue;
            }
            let input = RealSet::from(range);
            let y = if upper {
                input.gamma_isf_at(&shape, &scale, 7)?
            } else {
                input.gamma_inv_at(&shape, &scale, 7)?
            };
            let value = defined(y)?;
            assert!(
                value.contains(expected.clone()),
                "n={n}, x={x}, upper={upper}"
            );
            let mut cx = Context::new(16)?;
            let width = value.width_with(&mut cx)?;
            assert!(width <= cx.mul(&expected, &D::new(4, 6)));
            count += 1;
        }
    }
    assert_eq!(count, 18);
    Ok(())
}

#[test]
fn scale_before_final_rounding_and_open_limits() -> Result {
    let half = D::new(5, 1);
    let p = point(half.clone())?;
    // Shape one has median scale × ln(2). Scaling a quantile already
    // rounded at seven digits widens one end for each of these scales.
    for (s, l, h) in [(6, 4158883, 4158884), (11, 7624618, 7624619)] {
        let scale = D::from(s);
        let expected = Bounds::new(D::new(l, 6), D::new(h, 6))?;
        let lower = defined(p.gamma_inv_at(&D::ONE, &scale, 7)?)?;
        let upper = defined(p.gamma_isf_at(&D::ONE, &scale, 7)?)?;
        assert_eq!(lower, expected);
        assert_eq!(upper, expected);
    }
    let right = RealSet::from(Bounds::new(half, D::ONE)?);
    let quarter = D::new(25, 2);
    let left = RealSet::from(Ball::new(quarter.clone(), quarter)?);
    let scale = D::from(6);
    let ray = SetImage::Partial(PartialRange::AtLeast(D::new(4158883, 6)));
    assert_eq!(right.gamma_inv_at(&D::ONE, &scale, 7)?, ray);
    assert_eq!(left.gamma_isf_at(&D::ONE, &scale, 7)?, ray);
    let chi_ray = SetImage::Partial(PartialRange::AtLeast(D::new(1386294, 6)));
    assert_eq!(right.chi_square_inv_at(2, 7)?, chi_ray);
    assert_eq!(left.chi_square_isf_at(2, 7)?, chi_ray);
    Ok(())
}

#[test]
fn even_degrees_and_closed_endpoint() -> Result {
    let scale = D::from(2);
    let p = point(D::new(25, 2))?;
    for n in [1, 7, 64] {
        let shape = D::from(n);
        let inv = p.gamma_inv_at(&shape, &scale, 7)?;
        let isf = p.gamma_isf_at(&shape, &scale, 7)?;
        assert_eq!(inv, p.chi_square_inv_at(2 * n, 7)?);
        assert_eq!(isf, p.chi_square_isf_at(2 * n, 7)?);
    }
    let zero = point(D::ZERO)?;
    let one = point(D::ONE)?;
    let exact = SetImage::Defined(Bounds::singleton(D::ZERO)?);
    assert_eq!(zero.chi_square_inv_at(128, 34)?, exact);
    assert_eq!(one.chi_square_isf_at(128, 34)?, exact);
    assert_eq!(zero.chi_square_isf_at(128, 34)?, SetImage::Undefined);
    assert_eq!(one.chi_square_inv_at(128, 34)?, SetImage::Undefined);

    let below = RealSet::from(Ball::new(-D::ONE, D::ONE)?);
    let above = RealSet::from(Ball::new(D::from(2), D::ONE)?);
    let bound = Bounds::singleton(D::ZERO)?;
    let partial = SetImage::Partial(PartialRange::Bounded(bound));
    assert_eq!(below.gamma_inv_at(&D::ONE, &scale, 7)?, partial);
    assert_eq!(above.gamma_isf_at(&D::ONE, &scale, 7)?, partial);
    assert_eq!(below.gamma_isf_at(&D::ONE, &scale, 7)?, SetImage::Undefined);
    assert_eq!(above.gamma_inv_at(&D::ONE, &scale, 7)?, SetImage::Undefined);
    Ok(())
}

#[test]
fn probability_and_exponent_limits() -> Result {
    let q = D::new(1, 1000);
    let scale = D::new(3125, 3);
    let mut cx = Context::new(80)?;
    let log = Bounds::singleton(q.clone())?.ln_with(&mut cx)?;
    let expected = log.mul_with(&Bounds::singleton(-&scale)?, &mut cx)?;
    let tail = defined(point(q)?.gamma_isf_at(&D::ONE, &scale, 16)?)?;
    assert!(tail.encloses(expected));
    let tiny = point(D::new(1, 1001))?;
    assert_eq!(tiny.chi_square_isf_at(2, 16), Err(RealError::Limit));

    let scale = D::from_parts(false, 1u8.into(), -MAX_EXPONENT - 1000)?;
    let median = point(D::new(5, 1))?;
    let under = defined(median.gamma_inv_at(&D::ONE, &scale, 7)?)?;
    assert_eq!(under.as_bounds().0, &D::ZERO);
    assert!(under.as_bounds().1 > &D::ZERO);
    let scale = D::from_parts(false, 9u8.into(), MAX_EXPONENT)?;
    let open = RealSet::from(Bounds::new(D::ZERO, D::new(125, 3))?);
    let error = open.gamma_isf_at(&D::ONE, &scale, 7);
    assert_eq!(error, Err(RealError::Arithmetic(ConversionError::Range)));
    Ok(())
}

#[test]
fn empty_and_exact_parameter_checks() -> Result {
    let x = RealSet::Empty;
    let valid = x.gamma_inv_at(&D::from(64), &D::ONE, 34)?;
    assert_eq!(valid, SetImage::Empty);
    assert_eq!(x.chi_square_isf_at(0, 7), Err(RealError::Domain));
    for df in [1, 127, 130, u32::MAX] {
        assert_eq!(x.chi_square_inv_at(df, 7), Err(RealError::Limit));
    }
    for bad in [D::ZERO, -D::ONE, D::NAN, D::INFINITY] {
        let shape = x.gamma_inv_at(&bad, &D::ONE, 7);
        let scale = x.gamma_isf_at(&D::ONE, &bad, 7);
        assert_eq!(shape, Err(RealError::Domain));
        assert_eq!(scale, Err(RealError::Domain));
    }
    let mut exact = Context::UNLIMITED;
    let near = exact.add(&D::ONE, &D::new(1, 120));
    for unsupported in [near, D::new(5, 1), D::from(65)] {
        let image = x.gamma_isf_at(&unsupported, &D::ONE, 16);
        assert_eq!(image, Err(RealError::Limit));
    }
    for p in [0, 35, usize::MAX] {
        let image = x.gamma_inv_at(&D::ONE, &D::ONE, p);
        assert_eq!(image, Err(RealError::Limit));
    }
    Ok(())
}

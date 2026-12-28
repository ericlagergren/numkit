//! Measured chi-square tails at integer and half-integer gamma shapes.

use numkit::{Ball, Context, Decimal as D, MAX_EXPONENT};
use numkit_real::{Bounds, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(bounds) => Ok(bounds),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

#[test]
fn directly_integrated_reference_pairs() -> Result {
    let mut exact = Context::UNLIMITED;
    let mut count = 0;
    let rows = [
        (false, include_str!("gamma.txt")),
        (true, include_str!("gamma_half.txt")),
    ];
    for (odd, table) in rows {
        for row in table.lines() {
            let mut fields = row.split_ascii_whitespace();
            let n: u32 = fields.next().ok_or("index")?.parse()?;
            let mut read = || -> Result<D> { Ok(fields.next().ok_or("missing value")?.parse()?) };
            let x = read()?;
            if x > D::from(64) {
                continue;
            }
            let df = 2 * n + u32::from(odd);
            let input = point(exact.add(&x, &x))?;
            let p = Bounds::new(read()?, read()?)?;
            let q = Bounds::new(read()?, read()?)?;
            for digits in [7, 34, 68] {
                let cdf = defined(input.chi_square_cdf_at(df, digits)?)?;
                let sf = defined(input.chi_square_sf_at(df, digits)?)?;
                assert!(cdf.encloses(p.clone()), "CDF at {df}, {x}, {digits}");
                assert!(sf.encloses(q.clone()), "SF at {df}, {x}, {digits}");
                let mut cx = Context::new(digits)?;
                assert!(cdf.add_with(&sf, &mut cx)?.contains(D::ONE));
                count += 1;
            }
        }
    }
    assert_eq!(count, 46 * 3);
    Ok(())
}

#[test]
fn scale_two_distribution_references() -> Result {
    let mut count = 0;
    for row in include_str!("../../numkit/tests/gamma_distribution.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let shape = fields.next().ok_or("shape")?;
        let scale = fields.next().ok_or("scale")?;
        let df = match (shape, scale) {
            ("0.5", "2") => 1,
            ("4", "2") => 8,
            ("50", "2") => 100,
            _ => continue,
        };
        let x = point(fields.next().ok_or("argument")?.parse()?)?;
        let p = fields.nth(1).ok_or("CDF")?.parse()?;
        let q = fields.next().ok_or("survival")?.parse()?;
        assert!(defined(x.chi_square_cdf_at(df, 48)?)?.contains(p));
        assert!(defined(x.chi_square_sf_at(df, 48)?)?.contains(q));
        count += 1;
    }
    assert_eq!(count, 3);
    Ok(())
}

#[test]
fn nonpositive_arguments_are_in_the_domain() -> Result {
    let zero = Bounds::singleton(D::ZERO)?;
    let one = Bounds::singleton(D::ONE)?;
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    let left = RealSet::from(Bounds::new(-&huge, D::ZERO)?);
    let tangent = RealSet::from(Ball::new(-&huge, huge.clone())?);
    let below = RealSet::from(Ball::new(D::from(-2), D::ONE)?);
    for x in [left, tangent, below, point(-D::ZERO)?, point(-huge)?] {
        assert_eq!(defined(x.chi_square_cdf_at(1, 7)?)?, zero);
        assert_eq!(defined(x.chi_square_sf_at(2, 7)?)?, one);
    }
    let right = RealSet::from(Ball::new(D::ONE, D::ONE)?);
    let crossing = RealSet::from(Bounds::new(-D::ONE, D::from(2))?);
    let mixed = RealSet::from(Ball::new(D::ZERO, D::from(2))?);
    let end = point(D::from(2))?;
    for df in [1, 2, 127, 128] {
        let high = defined(end.chi_square_cdf_at(df, 16)?)?.into_bounds().1;
        let low = defined(end.chi_square_sf_at(df, 16)?)?.into_bounds().0;
        let cdf = Bounds::new(D::ZERO, high)?;
        let sf = Bounds::new(low, D::ONE)?;
        for x in [&right, &crossing, &mixed] {
            assert_eq!(defined(x.chi_square_cdf_at(df, 16)?)?, cdf);
            assert_eq!(defined(x.chi_square_sf_at(df, 16)?)?, sf);
        }
    }
    Ok(())
}

#[test]
fn directed_halving_and_edge_values() -> Result {
    let edge = point(D::from(128))?;
    for df in [1, 2, 127, 128] {
        let cdf = defined(edge.chi_square_cdf_at(df, 34)?)?;
        let sf = defined(edge.chi_square_sf_at(df, 34)?)?;
        assert!(sf.as_bounds().0 > &D::ZERO);
        assert!(cdf.as_bounds().1 < &D::ONE);
    }
    let minus = Bounds::singleton(D::from(-64))?;
    let direct = minus.exp_with(&mut Context::new(90)?)?;
    assert!(defined(edge.chi_square_sf_at(2, 34)?)?.encloses(direct));

    // At p + 16 digits the smallest positive decimal has no
    // representable positive half. Outward division must retain zero
    // and a positive upper bound for the lower probability.
    let mut work = Context::new(32)?;
    let tiny = point(work.next_plus(&D::ZERO))?;
    let p = defined(tiny.chi_square_cdf_at(2, 16)?)?;
    assert_eq!(p.as_bounds().0, &D::ZERO);
    assert!(p.as_bounds().1 > &D::ZERO);
    let x = point(D::new(2, 120))?;
    let p = defined(x.chi_square_cdf_at(128, 16)?)?;
    assert_eq!(p.as_bounds().0.adjusted(), -7770);
    assert!(defined(x.chi_square_sf_at(128, 16)?)?.contains(D::ONE));
    Ok(())
}

#[test]
fn empty_and_limits() -> Result {
    let x = RealSet::Empty;
    assert_eq!(x.chi_square_cdf_at(128, 256)?, SetImage::Empty);
    assert_eq!(x.chi_square_sf_at(1, 1)?, SetImage::Empty);
    assert_eq!(x.chi_square_cdf_at(0, 1), Err(RealError::Domain));
    for (df, p) in [(129, 8), (u32::MAX, 8), (1, 0), (1, 257), (2, usize::MAX)] {
        assert_eq!(x.chi_square_sf_at(df, p), Err(RealError::Limit));
    }
    let mut exact = Context::UNLIMITED;
    let radius = exact.add(&D::ONE, &D::new(1, 90));
    let beyond = RealSet::from(Ball::new(D::from(127), radius)?);
    for df in [1, 2, 127, 128] {
        assert_eq!(beyond.chi_square_cdf_at(df, 1), Err(RealError::Limit));
        assert_eq!(beyond.chi_square_sf_at(df, 1), Err(RealError::Limit));
    }
    Ok(())
}

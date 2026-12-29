//! Independent Arb references and exact witnesses through partial domains.
use numkit::{
    Ball, Context, ConversionError, Decimal as D, MAX_EXPONENT, Rational,
    real::{
        Accuracy, Bounds, DecimalReal as Real, DecimalSet as RealSet, Limits, PartialRange,
        RealError, SetImage, Stop,
    },
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn point(x: &D) -> Test<RealSet> {
    Ok(RealSet::from(Bounds::singleton(x.clone())?))
}

fn interval(a: i32, b: i32) -> Test<RealSet> {
    Ok(RealSet::from(Bounds::new(D::from(a), D::from(b))?))
}

fn defined(image: SetImage) -> Test<Bounds> {
    match image {
        SetImage::Defined(x) => Ok(x),
        _ => Err(format!("unexpected measurement {image:?}").into()),
    }
}

#[test]
fn independent_points_and_measured_images() -> Test {
    let mut n = 0;
    for line in include_str!("powers.txt")
        .lines()
        .filter(|s| !s.starts_with('#'))
    {
        let mut parts = line.split_whitespace();
        let name = parts.next().ok_or("operation")?;
        let mut next = || -> Test<D> { Ok(parts.next().ok_or("missing decimal")?.parse()?) };
        let (a, b) = (next()?, next()?);
        let expected = Bounds::new(next()?, next()?)?;
        assert!(parts.next().is_none());
        let (x, y) = (Real::try_from(a.clone())?, Real::try_from(b.clone())?);
        let expr = match name {
            "exp" => x.exp(),
            "ln" => x.ln(),
            "pow" => x.pow(y),
            "log" => x.log(y),
            _ => return Err("unexpected operation".into()),
        };
        let lazy = expr.enclose(50)?;
        assert!(lazy.encloses(expected.clone()), "{line}: {lazy}");
        assert!(lazy.width_with(&mut Context::new(64)?)? <= D::new(1, 50));
        for p in [8, 40] {
            let (x, y) = (point(&a)?, point(&b)?);
            let output = defined(match name {
                "exp" => x.exp_at(p)?,
                "ln" => x.ln_at(p)?,
                "pow" => x.pow_at(&y, p)?,
                _ => x.log_at(&y, p)?,
            })?;
            assert!(
                output.encloses(expected.clone()),
                "{line} at {p} digits: {output}"
            );
        }
        n += 1;
    }
    assert_eq!(n, 40);
    Ok(())
}

#[test]
fn domain_coverage_empty_inputs_and_rounding_at_a_pole() -> Test {
    let all = interval(-1, 2)?;
    let invalid = interval(-1, 0)?;
    let one = interval(1, 1)?;
    assert_eq!(invalid.ln_at(12)?, SetImage::Undefined);
    assert_eq!(invalid.pow_at(&one, 12)?, SetImage::Undefined);
    assert_eq!(one.log_at(&invalid, 12)?, SetImage::Undefined);
    assert_eq!(all.log_at(&one, 12)?, SetImage::Undefined);
    assert_eq!(invalid.log_at(&all, 12)?, SetImage::Undefined);
    assert_eq!(all.log_at(&RealSet::Empty, 12)?, SetImage::Empty);
    assert_eq!(RealSet::Empty.pow_at(&all, 12)?, SetImage::Empty);
    assert_eq!(RealSet::Empty.exp_at(12)?, SetImage::Empty);
    assert_eq!(RealSet::Empty.ln_at(12)?, SetImage::Empty);
    assert_eq!(all.ln_at(0), Err(RealError::Limit));
    let near = RealSet::from(Ball::new(D::new(1001, 3), D::new(1, 4))?);
    assert_eq!(all.log_at(&near, 2), Err(RealError::Unresolved));
    assert!(matches!(one.log_at(&near, 8)?, SetImage::Defined(_)));
    let tiny = D::from_parts(false, 1u8.into(), -MAX_EXPONENT - 2)?;
    let x = point(&tiny)?;
    assert_eq!(x.ln_at(1), Err(RealError::Unresolved));
    assert_eq!(x.pow_at(&one, 1), Err(RealError::Unresolved));
    assert_eq!(
        point(&D::ONE)?.exp_at(Context::MAX_PRECISION),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    Ok(())
}

#[test]
fn partial_powers_distinguish_exponent_signs() -> Test {
    let partial = SetImage::Partial;
    let span = |a, b| -> Test<SetImage> {
        Ok(partial(PartialRange::Bounded(Bounds::new(
            D::from(a),
            D::from(b),
        )?)))
    };
    for x in [interval(0, 1)?, RealSet::from(Ball::new(D::ZERO, D::ONE)?)] {
        assert_eq!(x.ln_at(16)?, partial(PartialRange::AtMost(D::ZERO)));
        assert_eq!(x.pow_at(&interval(0, 0)?, 16)?, span(1, 1)?);
        assert_eq!(x.pow_at(&interval(0, 2)?, 16)?, span(0, 1)?);
        assert_eq!(x.pow_at(&interval(1, 2)?, 16)?, span(0, 1)?);
        assert_eq!(
            x.pow_at(&interval(-2, 0)?, 16)?,
            partial(PartialRange::AtLeast(D::ONE))
        );
        assert_eq!(
            x.pow_at(&interval(-2, 2)?, 16)?,
            partial(PartialRange::AtLeast(D::ZERO))
        );
    }
    let x = interval(2, 2)?;
    for b in [interval(0, 2)?, RealSet::from(Ball::new(D::ONE, D::ONE)?)] {
        let image = x.log_at(&b, 16)?;
        let SetImage::Partial(PartialRange::Split {
            left_upper,
            right_lower,
        }) = image
        else {
            return Err("expected separated logarithm rays".into());
        };
        assert_eq!(left_upper, D::ZERO);
        assert!(right_lower > D::new(99, 2) && right_lower <= D::ONE);
        assert_eq!(interval(1, 1)?.log_at(&b, 16)?, span(0, 0)?);
    }
    Ok(())
}

fn contains(image: &SetImage, x: &Rational) -> Test<bool> {
    Ok(match image {
        SetImage::Defined(b) | SetImage::Partial(PartialRange::Bounded(b)) => {
            let (lo, hi) = b.as_bounds();
            &lo.to_rational()? <= x && x <= &hi.to_rational()?
        }
        SetImage::Partial(PartialRange::AtMost(b)) => x <= &b.to_rational()?,
        SetImage::Partial(PartialRange::AtLeast(a)) => x >= &a.to_rational()?,
        SetImage::Partial(PartialRange::Entire) => true,
        SetImage::Partial(PartialRange::Split {
            left_upper,
            right_lower,
        }) => x <= &left_upper.to_rational()? || x >= &right_lower.to_rational()?,
        _ => false,
    })
}

#[test]
fn logarithm_and_power_rectangles_have_exact_dyadic_witnesses() -> Test {
    let half = D::new(5, 1);
    let grid = [-D::ONE, D::ZERO, half, D::ONE, D::from(2)];
    let mut sets = Vec::new();
    for (i, lo) in grid.iter().enumerate() {
        for hi in &grid[i..] {
            let bounds = Bounds::new(lo.clone(), hi.clone())?;
            sets.push((RealSet::from(bounds.clone()), bounds));
        }
    }
    let two = Rational::from_integer(2);
    let mut witnesses = Vec::new();
    for i in -4..=1 {
        witnesses.push((
            i,
            two.checked_powi(i)?
                .to_decimal(&mut Context::UNLIMITED.clone()),
        ));
    }
    for (x, xb) in &sets {
        let (xl, xh) = xb.as_bounds();
        for (y, yb) in &sets {
            let (yl, yh) = yb.as_bounds();
            let log = x.log_at(y, 8)?;
            let power = x.pow_at(y, 8)?;
            let valid = *xh > D::ZERO;
            let valid_log = valid && *yh > D::ZERO && !(*yl == D::ONE && *yh == D::ONE);
            assert_eq!(log == SetImage::Undefined, !valid_log);
            assert_eq!(power == SetImage::Undefined, !valid);
            assert_eq!(
                matches!(log, SetImage::Defined(_)),
                *xl > D::ZERO && *yl > D::ZERO && !yb.contains(D::ONE)
            );
            assert_eq!(matches!(power, SetImage::Defined(_)), *xl > D::ZERO);
            for (i, t) in &witnesses {
                if !xb.contains(t.clone()) {
                    continue;
                }
                for (j, b) in &witnesses {
                    if *j != 0 && yb.contains(b.clone()) {
                        let exact = Rational::from_integer(i128::from(*i))
                            / Rational::from_integer(i128::from(*j));
                        assert!(
                            contains(&log, &exact)?,
                            "log({t}, {b}) outside {log:?} at {xb} {yb}"
                        );
                    }
                }
                for e in -1..=2 {
                    if yb.contains(D::from(e)) {
                        let exact = two.checked_powi(*i * e)?;
                        assert!(
                            contains(&power, &exact)?,
                            "{t}^{e} outside {power:?} at {xb} {yb}"
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn lazy_thresholds_domain_and_work_limits() -> Test {
    for expression in [
        Real::from(0).pow(Real::from(0)),
        Real::from(-1).pow(Real::from(2)),
        Real::from(2).log(Real::from(1)),
        Real::from(0).log(Real::from(2)),
    ] {
        assert_eq!(expression.enclose(4), Err(RealError::Domain));
    }
    let base = Real::from(1) + Real::try_from(D::new(1, 25))?;
    let value = Real::from(2).log(base);
    assert_eq!(value.enclose_with_limit(3, 16), Err(RealError::Unresolved));
    assert!(value.enclose_with_limit(3, 128)?.as_bounds().0 > &D::from(1));
    let mut limits = Limits::new(64);
    limits.max_terms = 1;
    for expr in [
        Real::from(2).pow(Real::from(3)),
        Real::from(2).log(Real::from(3)),
    ] {
        let report = expr.evaluate(Accuracy::absolute(D::ONE), limits);
        assert_eq!(report.stop, Stop::Work);
        assert_eq!(report.work.terms, 1);
    }
    Ok(())
}

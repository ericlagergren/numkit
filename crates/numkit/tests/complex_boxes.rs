//! Exact Cartesian witnesses and independent Acb reference intervals.
#![cfg(all(feature = "apd", feature = "apr"))]

use numkit::{Ball, Complex, Context, ConversionError, Decimal, Rational, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;
type B = Ball<Decimal>;
type Z = Complex<B>;
type Q = Complex<Rational>;

fn rect([a, r, b, s]: [&str; 4]) -> Result<Z, Box<dyn std::error::Error>> {
    Ok(Z::new(
        B::new(a.parse()?, r.parse()?)?,
        B::new(b.parse()?, s.parse()?)?,
    ))
}

fn point(a: &str, b: &str) -> Result<Z, Box<dyn std::error::Error>> {
    rect([a, "0", b, "0"])
}

/// Compare actual stored bounds independently of decimal interval rounding.
fn ends(b: &B) -> Result<[Rational; 2], ConversionError> {
    let m = b.center().to_rational()?;
    let r = b.radius().to_rational()?;
    Ok([&m - &r, m + r])
}

fn axis(b: &B) -> Result<Vec<Rational>, ConversionError> {
    let [lo, hi] = ends(b)?;
    let mut values = vec![b.center().to_rational()?];
    if lo < Rational::ZERO && hi > Rational::ZERO {
        values.push(Rational::ZERO);
    }
    values.extend([lo, hi]);
    Ok(values)
}

fn samples(z: &Z) -> Result<Vec<Q>, ConversionError> {
    let mut points = Vec::new();
    for x in axis(&z.re)? {
        for y in axis(&z.im)? {
            points.push(Q::new(x.clone(), y));
        }
    }
    Ok(points)
}

fn check(z: &Z, q: &Q) -> Test {
    for (component, value) in [(&z.re, &q.re), (&z.im, &q.im)] {
        let [lo, hi] = ends(component)?;
        assert!(&lo <= value && value <= &hi, "{value} outside {component}");
    }
    Ok(())
}

#[test]
fn independent_rational_corners_and_axes() -> Test {
    let boxes = [
        rect(["3", "0.125", "-0.01", "0.9"])?,
        rect(["-4", "2", "0", "4"])?,
        rect(["0.625", "1.5", "-2", "0.75"])?,
        rect(["1.5", "1.5", "0.001", "0.00099"])?,
        rect(["-1", "2", "0", "3"])?,
    ];
    for p in [1, 4, 24] {
        let mut cx = Context::new(p)?.with_rounding(Rounding::ZeroFiveUp);
        for x in &boxes {
            let [lo, hi] = ends(&x.abs_with(&mut cx)?)?;
            let [s, t] = ends(&x.norm_sqr_with(&mut cx)?)?;
            assert!(lo >= Rational::ZERO && s >= Rational::ZERO);
            let xs = samples(x)?;
            for a in &xs {
                let norm = a.norm_sqr();
                assert!(&lo * &lo <= norm && norm <= &hi * &hi);
                assert!(s <= norm && norm <= t);
            }
            for y in &boxes {
                let ys = samples(y)?;
                let add = x.add_with(y, &mut cx)?;
                let sub = x.sub_with(y, &mut cx)?;
                let mul = x.mul_with(y, &mut cx)?;
                let div = if y.contains_zero() {
                    assert_eq!(x.div_with(y, &mut cx), Err(ConversionError::DivisionByZero));
                    None
                } else {
                    Some(x.div_with(y, &mut cx)?)
                };
                for a in &xs {
                    for b in &ys {
                        check(&add, &(a + b))?;
                        check(&sub, &(a - b))?;
                        check(&mul, &(a * b))?;
                        if let Some(z) = &div {
                            check(z, &a.checked_div(b)?)?;
                        }
                    }
                }
            }
        }
        assert_eq!(cx.rounding, Rounding::ZeroFiveUp);
    }
    Ok(())
}

#[test]
fn membership_and_conjugation() -> Test {
    let outer = rect(["-3", "1", "0", "2"])?;
    let edge = rect(["-2", "0", "1", "1"])?;
    assert!(outer.contains_box(&edge));
    assert!(!edge.contains_box(&outer));
    assert!(outer.contains(&Complex::new(Decimal::from(-4), Decimal::from(-2))));
    assert!(!outer.contains(&Complex::new(Decimal::from(-3), Decimal::NAN)));
    assert!(!outer.contains(&Complex::new(Decimal::INFINITY, Decimal::ZERO)));
    let touch = rect(["-1", "1", "3", "1"])?;
    assert!(outer.overlaps(&touch) && touch.overlaps(&outer));
    assert!(!outer.overlaps(&point("-1.99999999999999999999999999999", "0")?));
    let below = edge.clone().conj();
    assert!(outer.contains_box(&below));
    assert_eq!(below, rect(["-2", "0", "-1", "1"])?);
    let signed = point("-3", "-0.00")?;
    let reflected = signed.clone().conj();
    assert!(!reflected.im.center().is_sign_negative());
    assert!(reflected.conj().im.center().is_sign_negative());
    assert!(signed.contains(&Complex::new(Decimal::from(-3), Decimal::ZERO)));
    Ok(())
}

#[test]
fn origin_and_lost_lower_bound_are_distinct() -> Test {
    let one = point("1", "0")?;
    let mut cx = Context::new(5)?.with_traps(Status::DIVISION_BY_ZERO);
    for divisor in [
        point("0", "-0")?,
        rect(["1", "1", "-2", "2"])?,
        rect(["-1", "3", "4", "6"])?,
    ] {
        assert!(divisor.contains_zero());
        assert_eq!(
            one.div_with(&divisor, &mut cx),
            Err(ConversionError::DivisionByZero)
        );
        assert_eq!(cx.check(), Err(Status::DIVISION_BY_ZERO));
        assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    }
    let tiny = point("1e-999999999999999999", "0")?;
    assert!(!tiny.contains_zero());
    assert_eq!(tiny.div_with(&tiny, &mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::UNDERFLOW));
    assert_eq!(cx.check(), Ok(()));
    Ok(())
}

#[test]
fn fused_centers_tiny_radii_and_sticky_flags() -> Test {
    let mut cx = Context::new(2)?
        .with_rounding(Rounding::Floor)
        .with_traps(Status::INEXACT);
    cx.raise(Status::OVERFLOW);
    let a = point("1.25", "1")?;
    let b = point("1", "1.24")?;
    let product = a.mul_with(&b, &mut cx)?;
    assert_eq!(product.re, point("0.01", "0")?.re);
    assert!(product.im.contains(&"2.55".parse()?));
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert!(cx.status().contains(Status::OVERFLOW | Status::INEXACT));
    assert_eq!(cx.rounding, Rounding::Floor);
    assert_eq!(cx.traps, Status::INEXACT);
    let z = rect(["1e200", "1e-200", "0", "0"])?;
    assert_eq!(
        z.mul_with(&point("2", "0")?, &mut cx)?,
        rect(["2e200", "2e-200", "0", "0"])?
    );
    Ok(())
}

#[test]
fn temporary_exponents_and_exact_contexts() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let z = point("300", "400")?;
    assert_eq!(z.abs_with(&mut cx)?, point("500", "0")?.re);
    assert_eq!(z.div_with(&z, &mut cx)?, point("1", "0")?);
    let t = point("0.0001", "0")?;
    assert_eq!(t.div_with(&t, &mut cx)?, point("1", "0")?);
    assert_eq!(z.norm_sqr_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::OVERFLOW));
    let mut exact = Context::UNLIMITED;
    let unit = point("1", "0")?;
    assert_eq!(
        unit.div_with(&point("0", "-2")?, &mut exact)?,
        point("0", "0.5")?
    );
    assert!(unit.div_with(&point("3", "0")?, &mut exact).is_err());
    assert!(point("1", "1")?.abs_with(&mut exact).is_err());
    Ok(())
}

#[test]
fn acb_quotients_and_moduli() -> Test {
    let mut count = 0;
    for row in include_str!("complex_boxes.txt").lines() {
        let mut fields = row.split_whitespace();
        let z = point(fields.next().unwrap(), fields.next().unwrap())?;
        let w = point(fields.next().unwrap(), fields.next().unwrap())?;
        let bounds = fields
            .map(str::parse::<Decimal>)
            .collect::<Result<Vec<_>, _>>()?;
        assert_eq!(bounds.len(), 6);
        for p in [3, 16, 34, 52] {
            let mut cx = Context::new(p)?;
            let q = z.div_with(&w, &mut cx)?;
            let m = z.abs_with(&mut cx)?;
            for (ball, pair) in [q.re, q.im, m].iter().zip(bounds.as_chunks::<2>().0) {
                for witness in pair {
                    assert!(ball.contains(witness), "{ball} misses {witness} at p={p}");
                }
                count += 1;
            }
        }
    }
    assert_eq!(count, 84);
    Ok(())
}

#[test]
fn conjugate_symmetry_across_the_negative_real_axis() -> Test {
    let z = rect(["-3", "0.25", "0.125", "1"])?;
    let w = rect(["-2", "1.999999", "0", "0.5"])?;
    let (a, b) = (z.clone().conj(), w.clone().conj());
    for p in [1, 8, 32] {
        let mut cx = Context::new(p)?.with_rounding(Rounding::Ceiling);
        assert_eq!(z.mul_with(&w, &mut cx)?.conj(), a.mul_with(&b, &mut cx)?);
        assert_eq!(z.div_with(&w, &mut cx)?.conj(), a.div_with(&b, &mut cx)?);
        assert_eq!(z.abs_with(&mut cx)?, a.abs_with(&mut cx)?);
        assert_eq!(cx.rounding, Rounding::Ceiling);
    }
    Ok(())
}

//! Independent Acb tangent bounds, box witnesses and pole classification.
use numkit::{
    Ball, Complex, Decimal,
    real::{ComplexBoxTangents, RealError},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;
type Z = Complex<Ball<Decimal>>;

fn rect(x: &str, r: &str, y: &str, s: &str) -> Test<Z> {
    Ok(Complex::new(
        Ball::new(x.parse()?, r.parse()?)?,
        Ball::new(y.parse()?, s.parse()?)?,
    ))
}

fn point(x: &str, y: &str) -> Test<Z> {
    rect(x, "0", y, "0")
}

fn images(z: &Z, p: usize) -> Test<[Z; 2]> {
    Ok([z.tan_at(p)?, z.tanh_at(p)?])
}

#[test]
fn acb_points_and_box_witnesses() -> Test {
    let box_input = rect("1.5", "0.5", "1.25", "0.75")?;
    for p in [1, 16, 96] {
        let ranges = images(&box_input, p)?;
        let mut count = 0;
        for row in include_str!("complex_tangents.txt")
            .lines()
            .filter(|line| !line.starts_with('#'))
        {
            let mut entries = row.split_whitespace();
            let x = entries.next().ok_or("x")?;
            let y = entries.next().ok_or("y")?;
            count += 1;
            // The final six points are within 10⁻²⁹ of a pole of one function.
            if p < 96 && count > 24 {
                continue;
            }
            let outputs = images(&point(x, y)?, p)?;
            for (f, (v, range)) in outputs.iter().zip(&ranges).enumerate() {
                for (b, outer) in [(&v.re, &range.re), (&v.im, &range.im)] {
                    for _ in 0..2 {
                        let endpoint: Decimal = entries.next().ok_or("endpoint")?.parse()?;
                        assert!(
                            b.contains(&endpoint),
                            "{x},{y} f={f} p={p}: {endpoint} outside {b}"
                        );
                        if count <= 12 {
                            assert!(
                                outer.contains(&endpoint),
                                "{x},{y} f={f} p={p}: {endpoint} outside {outer}"
                            );
                        }
                    }
                    if p == 96 {
                        // Squaring the distance to the nearest pole can cost
                        // over 100 absolute digits in the last six rows.
                        let tolerance = if count > 24 { "1e-12" } else { "1e-94" };
                        assert!(b.radius() < &tolerance.parse()?, "{x},{y} f={f}: {b}");
                    }
                }
            }
            assert_eq!(entries.next(), None);
        }
        assert_eq!(count, 30);
    }
    Ok(())
}

#[test]
fn closed_boxes_reject_poles_even_at_an_edge() -> Test {
    for z in [
        rect("1.55", "0.05", "0", "0")?,
        rect("-1.55", "0.05", "0.1", "0.1")?,
        rect("0", "4", "-0.1", "0.3")?,
    ] {
        assert_eq!(z.tan_at(24), Err(RealError::Domain));
        assert_eq!(Z::new(z.im, z.re).tanh_at(24), Err(RealError::Domain));
    }
    // The x-range spans many poles of real tangent but never reaches
    // the real axis. The entire segment has a finite image.
    let segment = rect("0", "10", "1e-30", "0")?;
    let image = segment.tan_at(24)?;
    assert!(image.re.contains(&Decimal::ZERO));
    assert!(image.im.contains(&"1e30".parse()?));
    assert_eq!(
        Z::new(segment.im, segment.re).tanh_at(24)?,
        Z::new(image.im, image.re)
    );
    Ok(())
}

#[test]
fn rounded_pole_can_be_resolved() -> Test {
    let x = "1.57079632679489661923132169163975144209858469968755";
    let z = point(x, "0")?;
    assert_eq!(z.tan_at(8), Err(RealError::Unresolved));
    assert_eq!(point("0", x)?.tanh_at(8), Err(RealError::Unresolved));
    let near_box = rect(x, "1e-55", "0", "1e-37")?;
    assert_eq!(near_box.tan_at(8), Err(RealError::Unresolved));
    let image = z.tan_at(96)?;
    assert!(near_box.tan_at(96)?.contains_box(&image));
    assert!(!image.re.contains(&Decimal::ZERO));
    assert_eq!(image.im, z.im);
    assert_eq!(point("0", x)?.tanh_at(96)?, Z::new(image.im, image.re));
    Ok(())
}

#[test]
fn wide_measurements_use_real_monotonicity() -> Test {
    let vertical = rect("0.1", "0.1", "0", "100")?.tan_at(30)?;
    assert!(vertical.im.contains(&Decimal::ONE));
    assert!(!vertical.im.contains(&"1.05".parse()?));
    let horizontal = rect("1.5", "0.07", "0", "0")?.tan_at(30)?;
    assert!(horizontal.re.contains(&Decimal::from(1000)));
    assert!(!horizontal.re.contains(&Decimal::from(1300)));
    Ok(())
}

#[test]
fn zeros_conjugation_and_limits() -> Test {
    let zero = point("-0", "0")?;
    assert_eq!(images(&zero, 1)?, [zero.clone(), zero.clone()]);
    let z = rect("1.4", "0.1", "0.2", "0.5")?;
    let [tan, tanh] = images(&z, 25)?;
    assert_eq!(images(&z.conj(), 25)?, [tan.conj(), tanh.conj()]);
    for p in [0, 4097, usize::MAX] {
        assert_eq!(zero.tan_at(p), Err(RealError::Limit));
        assert_eq!(zero.tanh_at(p), Err(RealError::Limit));
    }
    for z in [point("-2147483649", "0")?, point("0", "2147483649")?] {
        assert_eq!(z.tan_at(12), Err(RealError::Limit));
        assert_eq!(z.tanh_at(12), Err(RealError::Limit));
    }
    Ok(())
}

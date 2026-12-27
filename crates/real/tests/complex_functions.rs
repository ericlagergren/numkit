//! Independent Acb point bounds, measured ranges and failure paths.
use numkit::{Ball, Complex, Decimal};
use numkit_real::{ComplexBoxFunctions, RealError};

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

fn images(z: &Z, p: usize) -> Test<[Z; 3]> {
    let (sin, cos) = z.sin_cos_at(p)?;
    Ok([z.exp_at(p)?, sin, cos])
}

#[test]
fn acb_points_and_box_witnesses() -> Test {
    for p in [1, 16, 60] {
        let grid = images(&rect("0", "2", "0", "2")?, p)?;
        let mut count = 0;
        for row in include_str!("complex_functions.txt")
            .lines()
            .filter(|line| !line.starts_with('#'))
        {
            let mut entries = row.split_whitespace();
            let x = entries.next().ok_or("x")?;
            let y = entries.next().ok_or("y")?;
            let outputs = images(&point(x, y)?, p)?;
            for (f, (v, range)) in outputs.iter().zip(&grid).enumerate() {
                for (b, outer) in [(&v.re, &range.re), (&v.im, &range.im)] {
                    for _ in 0..2 {
                        let endpoint: Decimal = entries.next().ok_or("endpoint")?.parse()?;
                        assert!(
                            b.contains(&endpoint),
                            "{x},{y} f={f} p={p}: {endpoint} outside {b}"
                        );
                        if count < 25 {
                            assert!(
                                outer.contains(&endpoint),
                                "{x},{y} f={f} p={p}: {endpoint} outside {outer}"
                            );
                        }
                    }
                    // Every reference magnitude is below 10^8.
                    if p == 60 {
                        assert!(b.radius() < &"1e-51".parse()?, "{x},{y} f={f}: {b}");
                    }
                }
            }
            assert_eq!(entries.next(), None);
            count += 1;
        }
        assert_eq!(count, 30);
    }
    Ok(())
}

#[test]
fn zeros_axes_and_interior_extrema() -> Test {
    let zero = point("-0", "0")?;
    let one = point("1", "0")?;
    assert_eq!(images(&zero, 1)?, [one.clone(), zero.clone(), one]);
    // The circular factor reaches its maximum strictly inside [1,2].
    let arc = rect("0", "0", "1.5", "0.5")?.exp_at(18)?;
    assert!(arc.im.contains(&Decimal::ONE));
    assert!(!arc.im.contains(&Decimal::new(84, 2)));
    assert!(arc.re.contains(&Decimal::ZERO));
    let s = rect("1.5", "0.5", "0", "0")?.sin_at(18)?;
    assert_eq!(s.re, arc.im);
    assert_eq!(s.im, zero.im);
    // cos(i y) has a real minimum at y = 0 and identically zero imaginary part.
    let c = rect("0", "0", "0.5", "1.5")?.cos_at(18)?;
    assert!(c.re.contains(&Decimal::ONE));
    assert!(!c.re.contains(&Decimal::new(99, 2)));
    assert_eq!(c.im, zero.im);
    Ok(())
}

#[test]
fn paired_ranges_and_conjugation() -> Test {
    for z in [rect("-2", "0.2", "-1.6", "0.6")?, point("0.1", "-2")?] {
        let [exp, sin, cos] = images(&z, 27)?;
        assert_eq!(sin, z.sin_at(27)?);
        assert_eq!(cos, z.cos_at(27)?);
        assert_eq!(images(&z.conj(), 27)?, [exp.conj(), sin.conj(), cos.conj()]);
    }
    Ok(())
}

#[test]
fn limits_and_full_turn() -> Test {
    let z = point("0", "0")?;
    for p in [0, 4097, usize::MAX] {
        assert_eq!(z.exp_at(p), Err(RealError::Limit));
        assert_eq!(z.sin_cos_at(p), Err(RealError::Limit));
    }
    let far = point("0", "2147483649")?;
    assert_eq!(far.exp_at(20), Err(RealError::Limit));
    assert_eq!(far.sin_at(20), Err(RealError::Limit));
    assert_eq!(point("-2147483649", "0")?.cos_at(20), Err(RealError::Limit));
    assert_eq!(
        rect("0", "0", "2147483649", "4")?.exp_at(20)?,
        rect("0", "1", "0", "1")?
    );
    Ok(())
}

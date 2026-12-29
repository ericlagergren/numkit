//! Formal coefficients checked by ordinary powers, exact fractions and Arb.

use numkit::{
    Ball, Context, ConversionError, Decimal as D, MAX_EXPONENT, Rational,
    real::{BallPolynomial as Poly, RealError},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn point(x: i32) -> Test<Ball<D>> {
    Ok(Ball::new(D::from(x), D::ZERO)?)
}

fn term(p: &Poly, n: usize) -> Test<Ball<D>> {
    Ok(p.coefficients()
        .iter()
        .rev()
        .nth(n)
        .cloned()
        .unwrap_or(point(0)?))
}

#[test]
fn arb_nonzero_constant() -> Test {
    let p = Poly::new(&[
        Ball::new(D::new(-125, 3), D::ZERO)?,
        point(2)?,
        Ball::new(D::new(-125, 2), D::ZERO)?,
        Ball::new(D::new(175, 2), D::ZERO)?,
    ])?;
    for precision in [1, 16, 80] {
        let (sin, cos) = p.sin_cos_series_at(12, precision)?;
        let (sinh, cosh) = p.sinh_cosh_series_at(12, precision)?;
        let recip = p.recip_series_at(12, precision)?;
        let exp = p.exp_series_at(12, precision)?;
        let ln = p.ln_series_at(12, precision)?;
        let mut count = 0;
        for row in include_str!("ball_series.txt")
            .lines()
            .filter(|r| !r.starts_with('#'))
        {
            let mut cells = row.split_whitespace();
            let series = match cells.next() {
                Some("sin") => &sin,
                Some("cos") => &cos,
                Some("sinh") => &sinh,
                Some("cosh") => &cosh,
                Some("exp") => &exp,
                Some("ln") => &ln,
                Some("recip") => &recip,
                _ => return Err("unknown series".into()),
            };
            let n = cells.next().ok_or("degree")?.parse()?;
            let ball = term(series, n)?;
            for _ in 0..2 {
                let x = cells.next().ok_or("endpoint")?.parse()?;
                assert!(
                    ball.contains(&x),
                    "{row} missed by {ball} at {precision} digits"
                );
            }
            // Rule out needlessly wide enclosures for these well-scaled inputs.
            if precision > 1 {
                assert!(
                    ball.relative_accuracy_digits()
                        .is_none_or(|d| d + 2 >= precision as u64)
                );
            }
            assert!(cells.next().is_none());
            count += 1;
        }
        assert_eq!(count, 91);
    }
    Ok(())
}

const ORDER: usize = 12;
const SCALE: i128 = 479_001_600; // 12!

// Independently expand the scalar Taylor coefficients by powers of
// t = ax + bx² + cx³. Multiply every coefficient by 12! to keep it integral.
fn expanded(t: [i128; 3]) -> [[i128; ORDER + 1]; 7] {
    let mut out = [[0; ORDER + 1]; 7];
    let mut power = [0; ORDER + 1];
    power[0] = 1;
    let mut factorial = 1;
    for k in 0..=ORDER {
        if k > 0 {
            factorial *= k as i128;
        }
        let sign = if k % 2 == 0 { 1 } else { -1 };
        let exp = SCALE / factorial;
        let factors = [
            sign * SCALE,
            exp,
            if k == 0 { 0 } else { -sign * SCALE / k as i128 },
            [0, exp, 0, -exp][k % 4],
            [exp, 0, -exp, 0][k % 4],
            [0, exp][k % 2],
            [exp, 0][k % 2],
        ];
        for (row, factor) in out.iter_mut().zip(factors) {
            for (x, p) in row.iter_mut().zip(power) {
                *x += factor * p;
            }
        }
        let previous = power;
        power = [0; ORDER + 1];
        for (i, x) in t.iter().enumerate() {
            for (v, y) in power.iter_mut().skip(i + 1).zip(previous) {
                *v += x * y;
            }
        }
    }
    out
}

#[test]
fn uncertain_cubic_contains_all_power_expansions() -> Test {
    let coefficients = |constant| -> Test<Poly> {
        Ok(Poly::new(&[
            Ball::new(D::from(-2), D::ONE)?,
            Ball::new(D::from(3), D::ONE)?,
            Ball::new(D::ZERO, D::ONE)?,
            point(constant)?,
        ])?)
    };
    let t = coefficients(0)?;
    let u = coefficients(1)?;
    for precision in [1, 7, 28] {
        let (s, c) = t.sin_cos_series_at(ORDER, precision)?;
        let (sh, ch) = t.sinh_cosh_series_at(ORDER, precision)?;
        let images = [
            u.recip_series_at(ORDER, precision)?,
            t.exp_series_at(ORDER, precision)?,
            u.ln_series_at(ORDER, precision)?,
            s,
            c,
            sh,
            ch,
        ];
        for a in -1..=1 {
            for b in 2..=4 {
                for c in -3..=-1 {
                    for (image, expected) in images.iter().zip(expanded([a, b, c])) {
                        for (n, num) in expected.into_iter().enumerate() {
                            let bounds =
                                term(image, n)?.interval_with(&mut { Context::UNLIMITED })?;
                            let (lo, hi) = bounds.into_bounds();
                            let value = Rational::new(num, SCALE as u128)?;
                            assert!(lo.to_rational()? <= value && value <= hi.to_rational()?);
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn truncated_terms_and_normalization() -> Test {
    let zero = Poly::new(&[])?;
    let one = Poly::new(&[point(1)?])?;
    let x = Poly::new(&[point(1)?, point(0)?])?;
    assert_eq!(zero.exp_series_at(64, 4096)?, one);
    assert_eq!(one.ln_series_at(64, 4096)?, zero);
    assert_eq!(x.sin_cos_series_at(0, 16)?, (zero.clone(), one.clone()));
    assert_eq!(
        zero.sinh_cosh_series_at(64, 4096)?,
        (zero.clone(), one.clone())
    );
    assert_eq!(x.exp_series_at(0, 16)?, one);
    let negative = Poly::new(&[point(1)?, point(-1)?])?;
    let q = negative.recip_series_at(64, 8)?;
    assert_eq!(q.coefficients(), vec![point(-1)?; 65]);
    assert_eq!(q.mul_truncated_at(&negative, 64, 8)?, one);
    let mut sparse = vec![point(0)?; 65];
    sparse[0] = point(1)?;
    let sparse = Poly::new(&sparse)?;
    assert_eq!(sparse.exp_series_at(63, 16)?, one);
    let (sin, cos) = sparse.sin_cos_series_at(64, 16)?;
    assert_eq!(sin, sparse);
    assert_eq!(cos, one);
    Ok(())
}

#[test]
fn extrema_in_the_constant_interval() -> Test {
    let p = Poly::new(&[point(1)?, Ball::new(D::ZERO, D::from(4))?])?;
    let (sin, cos) = p.sin_cos_series_at(2, 19)?;
    for image in [sin, cos] {
        assert_eq!(term(&image, 0)?, Ball::new(D::ZERO, D::ONE)?);
        assert_eq!(term(&image, 1)?, Ball::new(D::ZERO, D::ONE)?);
        assert_eq!(term(&image, 2)?, Ball::new(D::ZERO, D::new(5, 1))?);
    }
    let (s, c) = p.sinh_cosh_series_at(2, 19)?;
    // cosh(0) = 1 is strictly below both endpoint values cosh(±4).
    assert!(term(&s, 0)?.contains(&D::ZERO));
    assert!(term(&c, 0)?.contains(&D::ONE));
    assert!(term(&s, 1)?.contains(&D::ONE));
    assert!(term(&c, 2)?.contains(&D::new(5, 1)));
    Ok(())
}

#[test]
fn domain_and_limits() -> Test {
    let zero = Poly::new(&[])?;
    assert_eq!(zero.recip_series_at(0, 8), Err(RealError::Domain));
    assert_eq!(zero.ln_series_at(0, 8), Err(RealError::Domain));
    let negative = Poly::new(&[Ball::new(-D::ONE, D::ONE)?])?;
    assert_eq!(negative.ln_series_at(3, 8), Err(RealError::Domain));
    for center in [D::ZERO, D::ONE] {
        let mixed = Poly::new(&[Ball::new(center, D::ONE)?])?;
        assert_eq!(mixed.recip_series_at(3, 8), Err(RealError::Unresolved));
        assert_eq!(mixed.ln_series_at(3, 8), Err(RealError::Unresolved));
    }
    let one = Poly::new(&[point(1)?])?;
    assert_eq!(one.recip_series_at(65, 4097)?, one);
    for (order, p) in [
        (i32::MAX as usize, 8),
        (0, 0),
        (4, Context::MAX_PRECISION + 1),
        (usize::MAX, usize::MAX),
    ] {
        assert_eq!(zero.recip_series_at(order, p), Err(RealError::Limit));
        assert_eq!(zero.exp_series_at(order, p), Err(RealError::Limit));
        assert_eq!(zero.ln_series_at(order, p), Err(RealError::Limit));
        assert_eq!(zero.sin_cos_series_at(order, p), Err(RealError::Limit));
        assert_eq!(zero.sinh_cosh_series_at(order, p), Err(RealError::Limit));
    }
    let large = Ball::new(D::from_parts(false, 9u8.into(), MAX_EXPONENT)?, D::ZERO)?;
    let p = Poly::new(&[large, point(0)?])?;
    // Degree two would overflow, but it cannot influence the linear truncation.
    assert!(p.exp_series_at(1, 16).is_ok());
    assert_eq!(
        p.exp_series_at(2, 16),
        Err(RealError::Arithmetic(ConversionError::Range))
    );
    Ok(())
}

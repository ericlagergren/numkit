//! Trigonometric and hyperbolic segment integrals against independent primitives.
use super::{
    Complex, D, G, P, RealError, Test, Z, check_value, corners, factorial, g, point, power, rect,
};

type Pair = fn(&P, &Complex<D>, &Complex<D>, usize, usize) -> Result<(Z, Z), RealError>;

const METHODS: [(bool, Pair); 2] = [
    (true, P::integral_sin_cos_between),
    (false, P::integral_sinh_cosh_between),
];
const DATA: &str = include_str!("../complex_functions.txt");

fn endpoint(x: i32, y: i32) -> Complex<D> {
    Complex::new(D::from(x), D::from(y))
}

fn affine(
    pair: &(Z, Z),
    start: (i32, i32),
    end: (i32, i32),
    slope: &G,
    circular: bool,
) -> Test {
    // For the hyperbolic primitives, cosh(z) = cos(iz) and
    // sinh(z) = −i sin(iz). For the circular pair use −cos and sin.
    let argument = |(x, y): (i32, i32)| if circular { (x, y) } else { (-y, x) };
    for (function, value) in [(2, &pair.0), (1, &pair.1)] {
        let left = corners(DATA, argument(start), function)?;
        let right = corners(DATA, argument(end), function)?;
        for a in &left {
            for b in &right {
                let difference = match (circular, function) {
                    (true, 2) => a - b,
                    (false, 1) => g(0, -1) * (b - a),
                    _ => b - a,
                };
                check_value(value, &difference.checked_div(slope)?)?;
            }
        }
    }
    Ok(())
}

#[test]
fn acb_primitives_on_a_diagonal_and_reverse() -> Test {
    let f = P::new(&[point(1, 0)?, point(0, 1)?])?;
    let a = endpoint(-1, 0);
    let b = endpoint(1, 1);
    let slope = g(1, 0);
    for (circular, integrate) in METHODS {
        for order in [0, 5, 16] {
            let forward = integrate(&f, &a, &b, order, 24)?;
            let reverse = integrate(&f, &b, &a, order, 24)?;
            affine(&forward, (-1, 1), (1, 2), &slope, circular)?;
            affine(&reverse, (1, 2), (-1, 1), &slope, circular)?;
        }
    }
    Ok(())
}

#[test]
fn uncertain_complex_slope_including_zero() -> Test {
    let f = P::new(&[rect("0", "1", "0", "1")?, point(0, 0)?])?;
    let a = endpoint(-1, 0);
    let b = endpoint(1, 1);
    for (circular, integrate) in METHODS {
        for order in [0, 8] {
            let pair = integrate(&f, &a, &b, order, 12)?;
            check_value(&pair.0, &g(0, 0))?;
            check_value(&pair.1, &g(2, 1))?;
            for x in -1..=1 {
                for y in -1..=1 {
                    if x != 0 || y != 0 {
                        let slope = g(x.into(), y.into());
                        affine(&pair, (-x, -y), (x - y, x + y), &slope, circular)?;
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn independent_quadratic_integrals_on_both_axes() -> Test {
    for (x, y) in [(1, 0), (0, 1)] {
        let f = P::new(&[point(x, y)?, point(0, 0)?, point(0, 0)?])?;
        for (u, v) in [(1, 0), (0, 1)] {
            let d = g(u.into(), v.into());
            let arg = g(x.into(), y.into()) * &d * &d;
            let a = endpoint(-u, -v);
            let b = endpoint(u, v);
            for (circular, integrate) in METHODS {
                // From −d to d, the kth scalar series term contributes
                // 2 d (a d²)^k / (k! (2k+1)) up to the circular sign.
                let mut odd = g(0, 0);
                let mut even = g(0, 0);
                for k in 0..=24 {
                    let sign = if circular && k % 4 >= 2 { -2 } else { 2 };
                    let divisor = factorial(k) * (2 * k + 1) as i128;
                    let term = g(sign, 0) * &d * power(&arg, k);
                    let acc = if k % 2 == 0 { &mut even } else { &mut odd };
                    *acc += term.checked_div(&g(divisor, 0))?;
                }
                for order in [0, 3, 16] {
                    let pair = integrate(&f, &a, &b, order, 24)?;
                    for (value, target) in [(&pair.0, &odd), (&pair.1, &even)] {
                        // The omitted scalar terms sum to less than 4/(51·25!).
                        for (s, t) in [(-4, -4), (-4, 4), (4, -4), (4, 4)] {
                            let pad = g(s, t).checked_div(&g(51 * factorial(25), 0))?;
                            check_value(value, &(target + pad))?;
                        }
                        if order == 16 {
                            assert!(value.re.radius() < &D::new(2, 5));
                            assert!(value.im.radius() < &D::new(2, 5));
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn cancellation_for_a_tiny_constant() -> Test {
    let f = P::new(&[rect("1e-15", "0", "0", "0")?])?;
    let a = endpoint(0, 0);
    let b = endpoint(1, 0);
    let x = g(1, 0).checked_div(&g(10_i128.pow(15), 0))?;
    let cubic = power(&x, 3).checked_div(&g(6, 0))?;
    let pad = power(&x, 5).checked_div(&g(60, 0))?;
    for (circular, integrate) in METHODS {
        let (odd, even) = integrate(&f, &a, &b, 0, 20)?;
        // The sum of the remaining odd terms lies in [0, x^5/60].
        let low = if circular { &x - &cubic } else { &x + &cubic };
        check_value(&odd, &low)?;
        check_value(&odd, &(low + &pad))?;
        assert!(odd.re.radius() < &D::new(1, 30));
        assert!(odd.re.center() > &D::ZERO);
        assert!(odd.im.contains(&D::ZERO));
        assert!(even.im.contains(&D::ZERO));
    }
    Ok(())
}

#[test]
fn zero_polynomial_and_limits_before_shortcuts() -> Test {
    let f = P::new(&[])?;
    let a = endpoint(-1, 0);
    let b = endpoint(1, 1);
    let zero = point(0, 0)?;
    let delta = point(2, 1)?;
    let flat = (zero.clone(), zero.clone());
    let unit = (zero, delta);
    let big = P::new(&[rect("1e40", "0", "1e40", "0")?])?;
    for (_, integrate) in METHODS {
        assert_eq!(integrate(&f, &a, &b, 64, 1)?, unit);
        assert_eq!(integrate(&f, &a, &b, 0, 4096)?, unit);
        assert_eq!(integrate(&big, &a, &a, 0, 1)?, flat);
        let limit = Err(RealError::Limit);
        for (n, p) in [(65, 1), (usize::MAX, 1), (0, 0), (1, 4097)] {
            assert_eq!(integrate(&big, &a, &a, n, p), limit);
        }
        let domain = Err(RealError::Domain);
        for x in [D::NAN, -D::INFINITY, D::INFINITY] {
            let bad = Complex::new(x, D::ZERO);
            assert_eq!(integrate(&f, &bad, &a, 0, 24), domain);
            assert_eq!(integrate(&f, &b, &bad, 0, 24), domain);
        }
    }
    Ok(())
}

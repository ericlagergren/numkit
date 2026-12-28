//! Acb exponential witnesses and independent sine and cosine bounds.
use numkit::{
    Ball, Complex, Context, Decimal as D,
    real::{Bounds, ComplexBoxHyperbolic, RealError},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;
type Z = Complex<Ball<D>>;
type Rect = Complex<Bounds>;

fn point(x: D, y: D) -> Test<Z> {
    Ok(Z::new(Ball::new(x, D::ZERO)?, Ball::new(y, D::ZERO)?))
}

struct Sample {
    z: Complex<D>,
    exp: Rect,
    sin: Rect,
    cos: Rect,
}

fn samples() -> Test<Vec<Sample>> {
    let mut data = Vec::new();
    for line in include_str!("complex_functions.txt").lines() {
        if line.starts_with('#') {
            continue;
        }
        let mut fields = line.split_whitespace();
        let mut next = || -> Test<D> { Ok(fields.next().ok_or("missing endpoint")?.parse()?) };
        let z = Complex::new(next()?, next()?);
        let mut axis = || -> Test<Bounds> { Ok(Bounds::new(next()?, next()?)?) };
        let mut image = || -> Test<Rect> { Ok(Rect::new(axis()?, axis()?)) };
        data.push(Sample {
            z,
            exp: image()?,
            sin: image()?,
            cos: image()?,
        });
    }
    assert_eq!(data.len(), 30);
    Ok(data)
}

fn check(z: &Z, target: &Rect) {
    for (axis, exact) in [(&z.re, &target.re), (&z.im, &target.im)] {
        let (lo, hi) = exact.as_bounds();
        assert!(axis.contains(lo) && axis.contains(hi));
    }
}

fn independent(a: &Sample, b: &Sample) -> Test<(Rect, Rect)> {
    // exp(z) and exp(−z) are independent Acb reference boxes.
    let mut cx = Context::new(160)?;
    let two = Bounds::singleton(D::from(2))?;
    let zero = Bounds::singleton(D::ZERO)?;
    let mut combine = |x: &Bounds, y: &Bounds| -> Test<(Bounds, Bounds)> {
        let diff = x.sub_with(y, &mut cx)?.div_with(&two, &mut cx)?;
        let sum = x.add_with(y, &mut cx)?.div_with(&two, &mut cx)?;
        Ok((diff, sum))
    };
    let (mut sr, cr) = combine(&a.exp.re, &b.exp.re)?;
    let (mut si, mut ci) = combine(&a.exp.im, &b.exp.im)?;
    // Preserve exact zero components despite independent Acb widths.
    if a.z.re.is_zero() {
        sr = zero.clone();
        ci = zero.clone();
    }
    if a.z.im.is_zero() {
        si = zero.clone();
        ci = zero;
    }
    Ok((Rect::new(sr, si), Rect::new(cr, ci)))
}

#[test]
fn acb_exponential_grid_and_rotated_circular_bounds() -> Test {
    let data = samples()?;
    let axis = Ball::new(D::ZERO, D::from(2))?;
    let grid = Z::new(axis.clone(), axis);
    for p in [1, 16, 60] {
        let (wide_s, wide_c) = grid.sinh_cosh_at(p)?;
        for a in &data {
            let z = point(a.z.im.clone(), -&a.z.re)?;
            let (s, c) = z.sinh_cosh_at(p)?;
            let target = Rect::new(a.sin.im.clone(), a.sin.re.clone().try_neg()?);
            check(&s, &target);
            check(&c, &a.cos);
            assert_eq!(s, z.sinh_at(p)?);
            assert_eq!(c, z.cosh_at(p)?);
        }
        for a in &data[..25] {
            let b = data
                .iter()
                .find(|b| b.z.re == -&a.z.re && b.z.im == -&a.z.im)
                .ok_or("missing opposite point")?;
            let (sin, cos) = independent(a, b)?;
            let z = point(a.z.re.clone(), a.z.im.clone())?;
            let (s, c) = z.sinh_cosh_at(p)?;
            check(&s, &sin);
            check(&c, &cos);
            check(&wide_s, &sin);
            check(&wide_c, &cos);
        }
    }
    Ok(())
}

#[test]
fn symmetries_and_signed_zero() -> Test {
    let zero = point(D::ZERO, D::ZERO)?;
    let unit = point(D::ONE, D::ZERO)?;
    for x in [D::ZERO, -D::ZERO] {
        for y in [D::ZERO, -D::ZERO] {
            let (s, c) = point(x.clone(), y)?.sinh_cosh_at(16)?;
            assert_eq!(s, zero);
            assert_eq!(c, unit);
        }
    }
    let z = point(D::new(1, 1), D::from(-2))?;
    let (s, c) = z.sinh_cosh_at(27)?;
    let neg = Z::new(-z.re.clone(), -z.im.clone());
    let (odd, even) = neg.sinh_cosh_at(27)?;
    assert_eq!(odd, Z::new(-s.re.clone(), -s.im.clone()));
    assert_eq!(even, c);
    assert_eq!(z.conj().sinh_cosh_at(27)?, (s.conj(), c.conj()));
    Ok(())
}

#[test]
fn interior_extrema_and_large_components() -> Test {
    let zero = Ball::new(D::ZERO, D::ZERO)?;
    let real = Z::new(Ball::new(D::new(5, 1), D::new(15, 1))?, zero.clone());
    let c = real.cosh_at(18)?;
    assert!(c.re.contains(&D::ONE));
    assert!(!c.re.contains(&D::new(99, 2)));
    assert_eq!(c.im, zero);
    let full = Ball::new(D::ZERO, D::ONE)?;
    let far = Ball::new(D::from(2_147_483_649_i64), D::from(4))?;
    let wide = Z::new(zero.clone(), far);
    let (s, c) = wide.sinh_cosh_at(20)?;
    assert_eq!(s, Z::new(zero.clone(), full.clone()));
    assert_eq!(c, Z::new(full, zero));

    let large = point(D::from(1000), D::ZERO)?;
    let (s, c) = large.sinh_cosh_at(16)?;
    for value in [s, c] {
        assert!(value.re.center() > &"1e433".parse::<D>()?);
        assert!(value.im.is_singleton() && value.im.contains(&D::ZERO));
    }
    Ok(())
}

#[test]
fn precision_and_reduction_limits() -> Test {
    let zero = point(D::ZERO, D::ZERO)?;
    for p in [0, 4097, usize::MAX] {
        assert_eq!(zero.sinh_at(p), Err(RealError::Limit));
        assert_eq!(zero.cosh_at(p), Err(RealError::Limit));
        assert_eq!(zero.sinh_cosh_at(p), Err(RealError::Limit));
    }
    let huge = D::from(2_147_483_649_i64);
    for z in [point(huge.clone(), D::ZERO)?, point(D::ZERO, huge)?] {
        assert_eq!(z.sinh_at(20), Err(RealError::Limit));
        assert_eq!(z.cosh_at(20), Err(RealError::Limit));
        assert_eq!(z.sinh_cosh_at(20), Err(RealError::Limit));
    }
    Ok(())
}

//! Inverse tangent witnesses from a single independent Acb logarithm.
use numkit::{
    Ball, Complex, Context, Decimal as D,
    real::{Bounds, ComplexBoxInverseTangents, RealError},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;
type Z = Complex<Ball<D>>;

fn point(x: D, y: D) -> Test<Z> {
    Ok(Z::new(Ball::new(x, D::ZERO)?, Ball::new(y, D::ZERO)?))
}

fn rotate(z: &Z) -> Z {
    Z::new(z.im.clone(), -z.re.clone())
}

struct Sample {
    z: Complex<D>,
    re: Bounds,
    im: Bounds,
}

// Choose integer w from the Acb grid for which z = (w−1)/(w+1) has
// two terminating decimal places. Then atanh(z) = Log(w)/2. Reflect
// x ↦ −x via w ↦ 1/conj(w), which preserves the upper cut convention.
fn samples() -> Test<Vec<Sample>> {
    let mut points = Vec::new();
    let mut cx = Context::new(160)?;
    let two = Bounds::singleton(D::from(2))?;
    for line in include_str!("complex_log.txt").lines() {
        let mut fields = line.split_whitespace();
        let mut integer = || fields.next()?.parse::<i32>().ok();
        let (Some(a), Some(b)) = (integer(), integer()) else {
            continue;
        };
        let d = (a + 1).pow(2) + b * b;
        let x = 100 * (a * a + b * b - 1);
        let y = 200 * b;
        if d == 0 || x % d != 0 || y % d != 0 {
            continue;
        }
        let mut next = || -> Test<D> { Ok(fields.next().ok_or("missing endpoint")?.parse()?) };
        let re = Bounds::new(next()?, next()?)?.div_with(&two, &mut cx)?;
        let im = Bounds::new(next()?, next()?)?.div_with(&two, &mut cx)?;
        let z = Complex::new(D::new((x / d).into(), 2), D::new((y / d).into(), 2));
        if x != 0 {
            points.push(Sample {
                z: Complex::new(-z.re.clone(), z.im.clone()),
                re: re.clone().try_neg()?,
                im: im.clone(),
            });
        }
        points.push(Sample { z, re, im });
    }
    assert_eq!(points.len(), 59);
    Ok(points)
}

fn check(axis: &Ball<D>, bounds: &Bounds) {
    let (lo, hi) = bounds.as_bounds();
    let enclosed = axis.contains(lo) && axis.contains(hi);
    assert!(enclosed, "{axis} vs {bounds:?}");
}

fn verify(input: &Z, data: &[Sample], p: usize) -> Test<usize> {
    let h = input.atanh_at(p)?;
    let t = rotate(input).atan_at(p)?;
    let mut count = 0;
    for s in data {
        if input.contains(&s.z) {
            check(&h.re, &s.re);
            check(&h.im, &s.im);
            check(&t.re, &s.im);
            check(&t.im, &s.re.clone().try_neg()?);
            count += 1;
        }
    }
    Ok(count)
}

#[test]
fn independent_mobius_witnesses() -> Test {
    let data = samples()?;
    for s in &data {
        let z = point(s.z.re.clone(), s.z.im.clone())?;
        for p in [1, 16, 60] {
            assert_eq!(verify(&z, core::slice::from_ref(s), p)?, 1);
        }
    }
    Ok(())
}

#[test]
fn crossing_and_touching_each_cut() -> Test {
    let data = samples()?;
    for sign in [-1, 1] {
        let x = Ball::new(D::new(25 * sign, 1), D::new(5, 1))?;
        for mid in [-5, 0, 5] {
            let r = if mid == 0 { D::ONE } else { D::new(5, 1) };
            let z = Z::new(x.clone(), Ball::new(D::new(mid, 1), r)?);
            assert!(verify(&z, &data, 24)? >= 2);
            let im = z.atanh_at(24)?.im;
            if mid <= 0 {
                // Even just touching from below includes both limits.
                assert!(im.contains(&-D::ONE) && im.contains(&D::ONE));
            } else {
                assert!(im.center() > im.radius());
            }
        }
        for zero in [D::ZERO, -D::ZERO] {
            let cut = point(D::new(2 * sign, 0), zero)?;
            assert!(cut.atanh_at(24)?.im.center() > &D::ONE);
            assert!(rotate(&cut).atan_at(24)?.re.center() > &D::ONE);
        }
        for side in [-1, 1] {
            let z = point(D::new(2 * sign, 0), D::new(side, 30))?;
            let im = z.atanh_at(24)?.im;
            if side > 0 {
                assert!(im.center() > im.radius());
            } else {
                assert!(im.center() < &-im.radius());
            }
        }
    }
    Ok(())
}

#[test]
fn exact_and_rounded_singularities() -> Test {
    for sign in [-1, 1] {
        let pole = point(D::from(sign), D::ZERO)?;
        let edge = Z::new(
            Ball::new(D::from(2 * sign), D::ONE)?,
            Ball::new(D::ONE, D::ONE)?,
        );
        for z in [pole, edge] {
            assert_eq!(z.atanh_at(16), Err(RealError::Domain));
            assert_eq!(rotate(&z).atan_at(16), Err(RealError::Domain));
        }
    }
    let x = "1.00000000000000000000000000000000000000000000000001".parse::<D>()?;
    for near in [point(x.clone(), D::ZERO)?, point(-x, D::ZERO)?] {
        assert_eq!(near.atanh_at(1), Err(RealError::Unresolved));
        assert_eq!(rotate(&near).atan_at(1), Err(RealError::Unresolved));
        assert!(near.atanh_at(80)?.im.center() > &D::ONE);
        assert!(rotate(&near).atan_at(80)?.re.center() > &D::ONE);
    }
    let zero = point(D::ZERO, D::ZERO)?;
    for p in [0, 4097, usize::MAX] {
        assert_eq!(zero.atanh_at(p), Err(RealError::Limit));
        assert_eq!(zero.atan_at(p), Err(RealError::Limit));
    }
    Ok(())
}

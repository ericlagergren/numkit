//! Independent beta moments for measured Kummer values.

use numkit::{Ball, Context, Decimal as D};
use numkit_real::{Bounds, DecimalSet as RealSet, RealError, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(bounds) => Ok(bounds),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

// Only used with n ≤ 62.
fn choose(n: usize, k: usize) -> u128 {
    let mut c = 1;
    for j in 1..=k {
        c = c * (n - j + 1) as u128 / j as u128;
    }
    c
}

// Integrate exp(xt) t^j over [0, 1] by parts, independently of the
// hypergeometric series and the treatment of negative arguments.
fn moments(x: &Bounds, cx: &mut Context) -> Result<Vec<Bounds>> {
    let exp = x.exp_with(cx)?;
    let one = Bounds::singleton(D::ONE)?;
    let mut term = exp.sub_with(&one, cx)?.div_with(x, cx)?;
    let mut values = vec![term.clone()];
    for j in 1..=62 {
        let c = Bounds::singleton(D::from(j))?;
        let product = c.mul_with(&term, cx)?;
        term = exp.sub_with(&product, cx)?.div_with(x, cx)?;
        values.push(term.clone());
    }
    Ok(values)
}

fn integral(a: usize, b: usize, values: &[Bounds], cx: &mut Context) -> Result<Bounds> {
    let degree = b - a - 1;
    let normal = (b - 1) as u128 * choose(b - 2, a - 1);
    let mut sum = Bounds::singleton(D::ZERO)?;
    for j in 0..=degree {
        let c = Bounds::singleton(D::from(normal * choose(degree, j)))?;
        let term = c.mul_with(&values[a - 1 + j], cx)?;
        sum = if j.is_multiple_of(2) {
            sum.add_with(&term, cx)?
        } else {
            sum.sub_with(&term, cx)?
        };
    }
    Ok(sum)
}

#[test]
fn independent_beta_integrals() -> Result {
    let shapes = [
        (1, 2),
        (1, 7),
        (3, 7),
        (6, 7),
        (8, 16),
        (15, 16),
        (1, 64),
        (63, 64),
    ];
    let mut count = 0;
    for x in [-64, -16, -1, 1, 16, 64] {
        let mut oracle = Context::new(240)?;
        let point = Bounds::singleton(D::from(x))?;
        let values = moments(&point, &mut oracle)?;
        let input = RealSet::from(point);
        for (a, b) in shapes {
            let target = integral(a, b, &values, &mut oracle)?;
            for p in [7, 34, 68] {
                let got = defined(input.hyp1f1_at(a as i32, b as i32, p)?)?;
                assert!(got.encloses(target.clone()), "a={a}, b={b}, x={x}, p={p}");
                let mut cx = Context::new(p)?;
                let width = got.width_with(&mut cx)?;
                let tolerance = cx.mul(got.as_bounds().1, &D::new(4, p as i32 - 1));
                assert!(width <= tolerance);
                assert!(got.as_bounds().0 > &D::ZERO);
                count += 1;
            }
        }
    }
    assert_eq!(count, 144);
    Ok(())
}

#[test]
fn tiny_arguments_and_large_parameters() -> Result {
    let tiny = D::new(1, 1000);
    let left = RealSet::from(Bounds::singleton(-&tiny)?);
    let right = RealSet::from(Bounds::singleton(tiny)?);
    let mut cx = Context::new(34)?;
    let below = Bounds::new(cx.next_minus(&D::ONE), D::ONE)?;
    let above = Bounds::new(D::ONE, cx.next_plus(&D::ONE))?;
    for a in [1, i32::MAX - 1] {
        assert_eq!(defined(left.hyp1f1_at(a, i32::MAX, 34)?)?, below);
        assert_eq!(defined(right.hyp1f1_at(a, i32::MAX, 34)?)?, above);
    }
    let x = RealSet::from(Bounds::singleton(D::from(64))?);
    let value = defined(x.hyp1f1_at(1, i32::MAX, 256)?)?;
    assert!(value.as_bounds().0 > &D::ONE);
    assert!(value.as_bounds().1 < &D::new(10001, 4));
    Ok(())
}

#[test]
fn measured_extremes_and_exact_cases() -> Result {
    let lo = D::from(-64);
    let hi = D::from(16);
    let range = Bounds::new(lo.clone(), hi.clone())?;
    let l = RealSet::from(Bounds::singleton(lo)?);
    let r = RealSet::from(Bounds::singleton(hi)?);
    let low = defined(l.hyp1f1_at(63, 64, 34)?)?.into_bounds().0;
    let high = defined(r.hyp1f1_at(63, 64, 34)?)?.into_bounds().1;
    let expected = Bounds::new(low, high)?;
    let exp = range.exp_with(&mut Context::new(34)?)?;
    let interval = RealSet::from(range);
    let ball = RealSet::from(Ball::new(D::from(-24), D::from(40))?);
    let one = Bounds::singleton(D::ONE)?;
    for input in [interval, ball] {
        assert_eq!(defined(input.hyp1f1_at(63, 64, 34)?)?, expected);
        assert_eq!(defined(input.hyp1f1_at(0, 4, 34)?)?, one);
        assert_eq!(defined(input.hyp1f1_at(4, 4, 34)?)?, exp);
    }
    let origin = RealSet::from(Bounds::singleton(-D::ZERO)?);
    assert_eq!(defined(origin.hyp1f1_at(3, 5, 1)?)?, one);
    Ok(())
}

#[test]
fn empty_parameters_and_work_limits() -> Result {
    assert_eq!(RealSet::Empty.hyp1f1_at(1, 2, 1)?, SetImage::Empty);
    let x = RealSet::from(Bounds::singleton(D::ZERO)?);
    for b in [i32::MIN, -1, 0] {
        assert_eq!(x.hyp1f1_at(1, b, 7), Err(RealError::Domain));
    }
    for a in [i32::MIN, -1, 3, i32::MAX] {
        assert_eq!(x.hyp1f1_at(a, 2, 7), Err(RealError::Limit));
    }
    for p in [0, 257, usize::MAX] {
        assert_eq!(x.hyp1f1_at(1, 2, p), Err(RealError::Limit));
    }
    let mut exact = Context::UNLIMITED;
    let excess = exact.add(&D::ONE, &D::new(1, 90));
    for sign in [-1, 1] {
        let outside = RealSet::from(Ball::new(D::from(63 * sign), excess.clone())?);
        assert_eq!(outside.hyp1f1_at(1, 2, 1), Err(RealError::Limit));
    }
    Ok(())
}

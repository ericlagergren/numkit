//! Signed and restricted Taylor integrals with exact centered moments.

use numkit::{
    Decimal as D,
    real::{Bounds, RealError, RealSet, TaylorModel},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn seed(a: D, b: D, n: usize, p: usize) -> Result<TaylorModel, RealError> {
    RealSet::from(Bounds::new(a, b)?)
        .taylor(n, p)?
        .ok_or(RealError::Domain)
}

#[test]
fn shifted_monomials_and_reversed_subintervals() -> Test {
    for p in [2, 18] {
        let x = seed(D::from(-3), D::from(9), 16, p)?;
        assert_eq!(x.center(), &D::from(3));
        let h = x.sub(&x.constant(D::from(3))?)?;
        let mut power = x.constant(D::ONE)?;
        for k in 1..=17_u32 {
            // k h^(k−1) has primitive h^k. Both endpoint powers fit i128.
            let f = power.mul(&x.constant(D::from(k))?)?;
            for (a, b) in [
                (-3_i128, 9_i128),
                (-2, 0),
                (0, 5),
                (1, 5),
                (2, 3),
                (3, 3),
                (6, 9),
            ] {
                let expected = D::from((b - 3).pow(k) - (a - 3).pow(k));
                let a = D::from(a);
                let b = D::from(b);
                let forward = f.integral_between(&a, &b)?;
                let reverse = f.integral_between(&b, &a)?;
                assert!(forward.contains(expected.clone()));
                assert!(reverse.contains(-expected));
                let (lo, hi) = forward.as_bounds();
                assert_eq!(reverse, Bounds::new(-hi, -lo)?);
                let interval = Bounds::new(a, b)?;
                assert_eq!(f.integral_on(&interval)?, forward);
                if &interval == f.domain() {
                    assert_eq!(f.integral()?, forward);
                }
            }
            power = power.mul(&h)?;
        }
    }
    Ok(())
}

#[test]
fn nearby_and_nearly_opposite_displacements() -> Test {
    // At six digits the endpoints of the seed are exact, centered at
    // 10^35. The integration endpoints have far more significant digits.
    let r = D::new(1, -40);
    let c = D::new(1, -35);
    let x = seed(-&r, D::new(100002, -35), 16, 6)?;
    assert_eq!(x.center(), &c);
    let h = x.sub(&x.constant(c.clone())?)?;
    let a = &c - &r;
    let b = &c + &r;
    let near = &b - D::ONE;
    // Integral of h from a to near is −10^40 + 1/2.
    let half = D::new(5, 1);
    let almost = h.integral_between(&a, &near)?;
    assert!(almost.contains(-&r + &half));
    assert!(almost.as_bounds().1 < &-D::new(99, -38));
    let short = h.integral_between(&near, &b)?;
    assert!(short.contains(&r - half));
    assert!(short.as_bounds().0 > &D::new(99, -38));
    let cube = h.mul(&h)?.mul(&h)?;
    let tail = cube.integral_between(&a, &near)?;
    assert!(tail.as_bounds().1 < &-D::new(99, -118));
    assert_eq!(cube.integral_between(&a, &b)?, Bounds::singleton(D::ZERO)?);
    let unit = x.constant(D::ONE)?.integral_between(&near, &b)?;
    assert_eq!(unit, Bounds::singleton(D::ONE)?);
    Ok(())
}

#[test]
fn signed_tail_scales_with_the_requested_width() -> Test {
    let x = seed(-D::ONE, D::ONE, 1, 16)?;
    let square = x.mul(&x)?;
    let negative = x.constant(D::ZERO)?.sub(&square)?;
    let a = D::new(125, 3);
    let b = D::new(625, 3);
    let half = D::new(5, 1);
    let up = Bounds::new(D::ZERO, half.clone())?;
    let down = Bounds::new(-half, D::ZERO)?;
    assert_eq!(square.integral_between(&a, &b)?, up);
    assert_eq!(square.integral_between(&b, &a)?, down);
    assert_eq!(negative.integral_between(&a, &b)?, down);
    assert_eq!(negative.integral_between(&b, &a)?, up);
    let same = square.integral_between(&b, &b)?;
    assert_eq!(same, Bounds::singleton(D::ZERO)?);
    Ok(())
}

#[test]
fn exponential_primitive_against_arb() -> Test {
    let r = D::new(125, 3);
    let f = seed(-&r, r, 16, 40)?.exp()?;
    for line in include_str!("taylor.txt")
        .lines()
        .filter(|s| !s.starts_with('#'))
    {
        let mut fields = line.split_whitespace();
        let i: i128 = fields.next().ok_or("index")?.parse()?;
        let t = D::new(i * 3125, 5);
        let value = f.integral_between(&D::ZERO, &t)?;
        let reverse = f.integral_between(&t, &D::ZERO)?;
        for _ in 0..2 {
            let bound: D = fields.next().ok_or("endpoint")?.parse()?;
            assert!(value.contains(&bound - D::ONE));
            assert!(reverse.contains(D::ONE - bound));
        }
    }
    Ok(())
}

#[test]
fn check_both_endpoints_before_equal_or_constant_shortcuts() -> Test {
    let x = seed(D::ZERO, D::ONE, 16, 4096)?;
    let one = x.constant(D::ONE)?;
    assert_eq!(one.integral()?, Bounds::singleton(D::ONE)?);
    let domain = Err(RealError::Domain);
    for bad in [-D::ONE, D::from(2), D::INFINITY, -D::INFINITY, D::NAN] {
        assert_eq!(one.integral_between(&bad, &D::ONE), domain);
        assert_eq!(one.integral_between(&D::ZERO, &bad), domain);
        assert_eq!(one.integral_between(&bad, &bad), domain);
    }
    let invalid = Bounds::new(-D::ONE, D::ZERO)?;
    assert_eq!(one.integral_on(&invalid), domain);
    Ok(())
}

#[test]
fn narrow_width_scales_a_large_constant_and_remainder() -> Test {
    let quarter = D::new(25, 2);
    let x = seed(-&quarter, quarter.clone(), 1, 16)?;
    let q = x
        .mul(&x)?
        .mul(&x.constant("8e999999999999999999".parse()?)?)?;
    let large = x.constant("9.9e999999999999999999".parse()?)?;
    let f = large.add(&q.sub(&q)?)?;
    let lo: D = "4.7e999999999999999999".parse()?;
    let hi: D = "5.2e999999999999999999".parse()?;
    assert_eq!(f.integral()?, Bounds::new(lo.clone(), hi.clone())?);
    assert_eq!(
        f.integral_between(&quarter, &-&quarter)?,
        Bounds::new(-hi, -lo)?
    );
    Ok(())
}

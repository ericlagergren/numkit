//! Shared input dependence and uniform truncation errors.
use numkit::{
    Ball, Context, Decimal as D, binary,
    real::{BinarySet, Bounds, DecimalSet as RealSet, RealError, SetImage, TaylorModel},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn seed(input: &RealSet, order: usize, precision: usize) -> Result<TaylorModel, RealError> {
    input.taylor(order, precision)?.ok_or(RealError::Domain)
}

#[test]
fn shared_axis_and_restriction() -> Test {
    let unit = Bounds::new(D::ZERO, D::ONE)?;
    let input = RealSet::from(unit.clone());
    let x = seed(&input, 2, 16)?;
    let y = x.mul(&x.constant(D::ONE)?.sub(&x)?)?;
    let zero = Bounds::singleton(D::ZERO)?;
    assert_eq!(x.domain(), &unit);
    assert_eq!(x.center(), &D::new(5, 1));
    assert_eq!(x.sub(&x.clone())?.range()?, zero);
    assert_eq!(input.product_at(&input, 16)?, SetImage::Defined(unit));
    assert_eq!(y.range()?, Bounds::new(D::ZERO, D::new(25, 2))?);
    assert_eq!(y.remainder(), &zero);
    assert_eq!(
        y.coefficients(),
        &[
            Bounds::singleton(D::new(25, 2))?,
            zero.clone(),
            Bounds::singleton(-D::ONE)?
        ]
    );
    assert_eq!(y.range_on(&Bounds::singleton(D::ONE)?)?, zero);
    assert_eq!(
        y.range_on(&Bounds::new(D::new(4, 1), D::new(6, 1))?)?,
        Bounds::new(D::new(24, 2), D::new(25, 2))?
    );
    assert_eq!(
        y.range_on(&Bounds::singleton(-D::ONE)?),
        Err(RealError::Domain)
    );
    let other = seed(&input, 2, 16)?;
    assert!(matches!(x.sub(&other), Err(RealError::Domain)));
    assert!(matches!(x.mul(&other), Err(RealError::Domain)));
    Ok(())
}

#[test]
fn discarded_even_and_odd_powers() -> Test {
    let input = RealSet::from(Ball::new(D::ZERO, D::from(2))?);
    let x = seed(&input, 2, 12)?;
    let square = x.mul(&x)?;
    let cube = x.mul(&square)?;
    let fourth = square.mul(&square)?;
    assert_eq!(cube.remainder(), &Bounds::new(D::from(-8), D::from(8))?);
    assert_eq!(fourth.remainder(), &Bounds::new(D::ZERO, D::from(16))?);
    // Both inputs have a nonzero tail. Dropping their cross product
    // would incorrectly return the singleton zero.
    let seventh = fourth.mul(&cube)?;
    assert_eq!(seventh.range()?, Bounds::new(D::from(-128), D::from(128))?);
    let sum = fourth.add(&cube)?;
    assert_eq!(sum.range()?, Bounds::new(D::from(-8), D::from(24))?);
    Ok(())
}

#[test]
fn exact_samples_after_composition() -> Test {
    // Neither the grid nor the coefficients are rounded in the oracle.
    let input = RealSet::from(Bounds::new(D::new(-37, 2), D::new(119, 2))?);
    let c = [7, -11, 4, 3, -1].map(D::from);
    for prec in [1, 4, 16] {
        for order in 1..=5 {
            let x = seed(&input, order, prec)?;
            let q = x.polynomial(&c)?;
            let y = q.mul(&q)?.sub(&x)?;
            let range = y.range()?;
            for k in -37..=119 {
                let t = D::new(k, 2);
                let p = c.iter().fold(D::ZERO, |a, b| a * &t + b);
                let expected = &p * &p - &t;
                assert!(range.contains(expected.clone()));
                assert!(y.range_on(&Bounds::singleton(t)?)?.contains(expected));
            }
        }
    }
    Ok(())
}

#[test]
fn arb_exponentials() -> Test {
    let r = D::new(125, 3);
    let input = RealSet::from(Bounds::new(-&r, r)?);
    for order in [1, 3, 6, 12, 16] {
        let x = seed(&input, order, 40)?;
        let exp = x.exp()?;
        let square = x.mul(&x)?;
        let nested = x.sub(&square.mul(&square)?)?.exp()?;
        for line in include_str!("taylor.txt")
            .lines()
            .filter(|s| !s.starts_with('#'))
        {
            let mut parts = line.split_whitespace();
            let i: i128 = parts.next().ok_or("index")?.parse()?;
            let point = Bounds::singleton(D::new(i * 3125, 5))?;
            for model in [&exp, &nested] {
                let lo = parts.next().ok_or("lo")?.parse()?;
                let hi = parts.next().ok_or("hi")?.parse()?;
                let value = model.range_on(&point)?;
                assert!(
                    value.encloses(Bounds::new(lo, hi)?),
                    "order {order}, i {i}, {value}"
                );
            }
        }
        // The Taylor polynomial at zero has no discarded product terms.
        // exp(1/8) (1/8)^17 / 17! is below 2 × 10^-30.
        if order == 16 {
            let width = exp.remainder().width_with(&mut Context::new(45)?)?;
            assert!(width > D::ZERO && width < D::new(4, 30), "{width}");
        }
    }
    Ok(())
}

#[test]
fn empty_constants_and_limits() -> Test {
    assert!(RealSet::Empty.taylor(1, 1)?.is_none());
    let input = RealSet::from(Bounds::singleton(D::ZERO)?);
    for (n, p) in [
        (0, 5),
        ((i32::MAX as usize) / 2 + 1, 5),
        (usize::MAX, 5),
        (1, 0),
        (1, Context::MAX_PRECISION + 1),
        (1, usize::MAX),
    ] {
        assert!(matches!(input.taylor(n, p), Err(RealError::Limit)));
    }
    let x = seed(&input, 17, 4097)?;
    assert_eq!(x.range()?, Bounds::singleton(D::ZERO)?);
    assert_eq!(x.polynomial(&[])?.range()?, Bounds::singleton(D::ZERO)?);
    assert_eq!(
        x.polynomial(&[const { D::ONE }; 66])?.range()?,
        Bounds::singleton(D::ONE)?
    );
    assert!(x.constant(D::NAN).is_err());
    assert!(x.constant(D::INFINITY).is_err());
    Ok(())
}

#[test]
fn high_order_models_above_i128_factorials_and_binary_endpoints() -> Test {
    // Order 35 exercises both 36! in sin_cos/sinh_cosh and 2^36 * 36! in sqrt,
    // both of which exceed i128::MAX.
    let quarter = D::new(25, 2);
    let positive = RealSet::from(Bounds::new(D::ONE, D::ONE + &quarter)?);
    let xp = seed(&positive, 35, 64)?;
    let root = xp.sqrt()?;
    let root_err = root.mul(&root)?.sub(&xp)?.range()?;
    assert!(root_err.contains(D::ZERO));
    assert!(root_err.width_with(&mut Context::new(72)?)? < D::new(1, 30));

    let symmetric = RealSet::from(Bounds::new(-&quarter, quarter)?);
    let xs = seed(&symmetric, 35, 64)?;
    let (s, c) = xs.sin_cos()?;
    let pyth = s.mul(&s)?.add(&c.mul(&c)?)?.sub(&xs.constant(D::ONE)?)?;
    assert!(pyth.range()?.contains(D::ZERO));
    let (sh, ch) = xs.sinh_cosh()?;
    let hyp = ch
        .mul(&ch)?
        .sub(&sh.mul(&sh)?)?
        .sub(&xs.constant(D::ONE)?)?;
    assert!(hyp.range()?.contains(D::ZERO));

    // Binary TaylorModel at order 17 and 4097+ bits.
    let bin_input = BinarySet::from(Bounds::new(
        binary::Float::from(0.75),
        binary::Float::from(1.25),
    )?);
    let xb = bin_input.taylor(17, 4097)?.ok_or(RealError::Domain)?;
    let rb = xb.sqrt()?;
    assert!(
        rb.mul(&rb)?
            .sub(&xb)?
            .range()?
            .contains(binary::Float::ZERO)
    );
    let (sb, cb) = xb.sin_cos()?;
    assert!(
        sb.mul(&sb)?
            .add(&cb.mul(&cb)?)?
            .sub(&xb.constant(binary::Float::ONE)?)?
            .range()?
            .contains(binary::Float::ZERO)
    );
    Ok(())
}

#[test]
fn integrated_polynomial_and_remainder() -> Test {
    let input = RealSet::from(Bounds::new(D::ZERO, D::ONE)?);
    // Integral of 3x²+2x+1 is exactly 3. For order 1 the missing
    // quadratic contribution must be covered by the remainder.
    for n in [1, 2, 16] {
        let x = seed(&input, n, 40)?;
        let p = x.polynomial(&[D::from(3), D::from(2), D::ONE])?;
        let integral = p.integral()?;
        assert!(integral.contains(D::from(3)));
        if n == 1 {
            assert!(!integral.is_singleton());
        }
        if n == 16 {
            let value = x.exp()?.integral()?;
            let mut digits = include_str!("reference-v1.txt")
                .lines()
                .find_map(|row| row.strip_prefix("e arb "))
                .ok_or("missing e")?
                .split_whitespace();
            for _ in 0..2 {
                let e: D = digits.next().ok_or("e bound")?.parse()?;
                assert!(value.contains(e - D::ONE));
            }
            assert!(value.width_with(&mut Context::new(45)?)? < D::new(2, 19));
        }
    }
    let singleton = RealSet::from(Bounds::singleton(D::from(7))?);
    assert_eq!(
        seed(&singleton, 2, 10)?.integral()?,
        Bounds::singleton(D::ZERO)?
    );
    Ok(())
}

#[test]
fn integral_uses_the_rounded_domain_and_fixed_coefficients() -> Test {
    // At one digit [0.11, 0.29] rounds outward to [0.1, 0.3].
    let input = RealSet::from(Bounds::new(D::new(11, 2), D::new(29, 2))?);
    let x = seed(&input, 1, 1)?;
    assert_eq!(x.domain(), &Bounds::new(D::new(1, 1), D::new(3, 1))?);
    assert_eq!(
        x.constant(D::ONE)?.integral()?,
        Bounds::singleton(D::new(2, 1))?
    );

    // The slope of 1.2 x rounds to [1, 2]. Each possible fixed slope
    // integrates to zero over the symmetric seed.
    let symmetric = RealSet::from(Bounds::new(-D::ONE, D::ONE)?);
    let x = seed(&symmetric, 1, 1)?;
    let line = x.mul(&x.constant(D::new(12, 1))?)?;
    assert_eq!(line.coefficients()[1], Bounds::new(D::ONE, D::from(2))?);
    assert_eq!(line.integral()?, Bounds::singleton(D::ZERO)?);
    Ok(())
}

//! Partition-independent rational reductions and transactional growth limits.
#![cfg(feature = "alloc")]

use numkit::{
    BigInt, BigUint,
    ConversionError::{self, Invalid, Range},
    Rational as R, RationalDot, RationalProduct, RationalSum,
};

#[test]
fn identities_and_reuse() -> Result<(), ConversionError> {
    let mut sum = RationalSum::default();
    let mut product = RationalProduct::default();
    let mut dot = RationalDot::default();
    assert_eq!(sum.value(), &R::ZERO);
    assert_eq!(product.value(), &R::ONE);
    assert_eq!(dot.value(), &R::ZERO);
    for bits in [0usize, 128, 256, 513, 961, 1024, 1921, 2048, 4096, 256, 0] {
        let n = BigUint::from(1u8) << bits;
        let x = R::from_ratio(-BigInt::from(n.clone()), n + 1u8)?;
        let y = x.checked_recip()?;
        for value in [&x, &y] {
            sum.push(value)?;
            product.push(value)?;
            dot.add_product(value, &R::ONE)?;
            assert_eq!(sum.value(), value);
            assert_eq!(product.value(), value);
            assert_eq!(dot.value(), value);
            sum.clear();
            product.clear();
            dot.clear();
        }
    }
    assert_eq!(sum.into_inner(), R::ZERO);
    assert_eq!(product.into_inner(), R::ONE);
    assert_eq!(dot.into_inner(), R::ZERO);
    Ok(())
}

#[test]
fn cap_and_shape_errors_are_atomic() -> Result<(), ConversionError> {
    assert!(matches!(RationalSum::with_max_bits(0), Err(Invalid)));
    let mut sum = RationalSum::with_max_bits(3)?;
    let mut product = RationalProduct::with_max_bits(3)?;
    let mut dot = RationalDot::with_max_bits(3)?;
    let x = R::from_integer(7);
    let y = R::new(1, 7)?;
    let big = R::from_integer(8);
    assert_eq!(sum.push(&big), Err(Range));
    assert_eq!(sum.value(), &R::ZERO);
    sum.push_owned(x.clone())?;
    assert_eq!(sum.push(&R::ONE), Err(Range));
    assert_eq!(sum.value(), &x);
    product.push(&y)?;
    assert_eq!(product.push_owned(y.clone()), Err(Range));
    assert_eq!(product.value(), &y);
    product.push(&x)?;
    assert_eq!(product.value(), &R::ONE);

    // The receiver's cap applies to the reduced result of each merge.
    let mut other = RationalSum::default();
    other.push(&big)?;
    assert_eq!(sum.merge(&other), Err(Range));
    assert_eq!(sum.value(), &x);
    other.clear();
    other.push(&-&big)?;
    sum.merge(&other)?;
    assert_eq!(sum.into_inner(), -R::ONE);
    dot.add_product(&x, &y)?;
    assert_eq!(
        dot.add_products(&[big.clone(), big.clone()], &[R::ONE]),
        Err(Invalid)
    );
    assert_eq!(
        dot.add_products(core::slice::from_ref(&big), &[R::ONE]),
        Err(Range)
    );
    assert_eq!(dot.add_product(&x, &x), Err(Range));
    assert_eq!(dot.value(), &R::ONE);
    dot.add_products(&[big.clone(), -big], &[x.clone(), x])?;
    assert_eq!(dot.value(), &R::ONE);
    Ok(())
}

#[test]
fn multiword_limits() -> Result<(), ConversionError> {
    let magnitude = BigUint::from(1u8) << 128usize;
    for term in [
        R::from_ratio(-BigInt::from(magnitude.clone()), 1u8.into())?,
        R::from_ratio(1.into(), magnitude)?,
    ] {
        let mut small = RationalSum::with_max_bits(128)?;
        let mut exact = RationalSum::with_max_bits(129)?;
        assert_eq!(small.push(&term), Err(Range));
        assert_eq!(small.value(), &R::ZERO);
        exact.push(&term)?;
        assert_eq!(exact.value(), &term);
        assert_eq!(small.merge(&exact), Err(Range));
        assert_eq!(small.into_inner(), R::ZERO);
    }
    Ok(())
}

#[test]
fn exact_partitions() -> Result<(), ConversionError> {
    let x = R::from_ratio(BigInt::from(1u8) << 1024usize, 3u8.into())?;
    let y = x.checked_recip()?;
    let mut values = [x.clone(), R::new(2, 3)?, -x, y.clone(), -y];
    let sum: R = values.iter().sum();
    let prod: R = values.iter().product();
    let dot: R = values.iter().map(|a| a * a).sum();
    assert_eq!(sum, R::new(2, 3)?);
    for _ in 0..values.len() {
        values.rotate_left(1);
        for i in 0..=values.len() {
            let (left, right) = values.split_at(i);
            let mut a = RationalSum::default();
            let mut b = RationalProduct::default();
            let mut c = RationalDot::default();
            for part in [right, left] {
                let mut u = RationalSum::default();
                let mut v = RationalProduct::default();
                let mut w = RationalDot::default();
                for value in part {
                    u.push(value)?;
                    v.push_owned(value.clone())?;
                }
                w.add_products(part, part)?;
                a.merge(&u)?;
                b.merge(&v)?;
                c.merge(&w)?;
            }
            assert_eq!(a.value(), &sum);
            assert_eq!(b.value(), &prod);
            assert_eq!(c.value(), &dot);
        }
    }
    Ok(())
}

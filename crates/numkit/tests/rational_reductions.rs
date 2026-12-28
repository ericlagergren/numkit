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
fn zero_terms_and_unit_weights_preserve_caps_after_clear() -> Result<(), ConversionError> {
    let mut sum = RationalSum::with_max_bits(1)?;
    let mut dot = RationalDot::with_max_bits(1)?;
    let mut product = RationalProduct::with_max_bits(1)?;
    let large = R::from_ratio(BigInt::from(1) << 2048usize, 17u8.into())?;
    let zero = R::new(0, 127)?;
    let one = R::new(9, 9)?;
    for _ in 0..2 {
        sum.push_owned(zero.clone())?;
        sum.push(&zero)?;
        dot.add_product(&large, &zero)?;
        dot.add_product(&zero, &large)?;
        dot.add_products(&[], &[])?;
        assert_eq!(dot.add_products(&[], &[R::ZERO]), Err(Invalid));
        assert_eq!(sum.push(&large), Err(Range));
        assert_eq!(dot.add_product(&one, &large), Err(Range));
        assert_eq!(dot.add_product(&large, &one), Err(Range));
        assert_eq!(sum.value(), &R::ZERO);
        assert_eq!(dot.value(), &R::ZERO);

        sum.push(&one)?;
        dot.add_product(&one, &one)?;
        let mut other = RationalDot::default();
        other.add_product(&large, &zero)?;
        dot.merge(&other)?;
        other.add_product(&large, &one)?;
        assert_eq!(dot.merge(&other), Err(Range));
        other.add_product(&one, &-&large)?;
        dot.merge(&other)?;
        dot.add_products(
            &[large.clone(), one.clone(), large.clone()],
            &[one.clone(), -&large, zero.clone()],
        )?;
        assert_eq!(sum.value(), &one);
        assert_eq!(dot.value(), &one);

        product.push(&zero)?;
        product.push(&large)?;
        assert_eq!(product.value(), &zero);
        sum.clear();
        dot.clear();
        product.clear();
    }
    Ok(())
}

#[test]
fn unit_products_check_the_combined_result() -> Result<(), ConversionError> {
    for bits in [1u64, 7, 128, 256, 1024] {
        let n = BigUint::from(1u8) << bits;
        let first = R::from_ratio(BigInt::from(&n - 1u8), 1u8.into())?;
        let wide = R::from_ratio(-BigInt::from(n.clone()), 1u8.into())?;
        let tiny = R::from_ratio(1.into(), n)?;
        let mut dot = RationalDot::with_max_bits(bits)?;
        dot.add_product(&first, &R::ONE)?;
        dot.add_product(&R::ONE, &wide)?;
        assert_eq!(dot.value(), &-R::ONE);
        assert_eq!(dot.add_product(&tiny, &R::ONE), Err(Range));
        assert_eq!(dot.value(), &-R::ONE);
        dot.clear();
        dot.add_product(&R::ONE, &first)?;
        dot.add_products(
            &[R::ONE, -&wide, tiny.clone(), wide.clone()],
            &[wide.clone(), R::ONE, R::ZERO, R::ONE],
        )?;
        assert_eq!(dot.value(), &-R::ONE);
        assert_eq!(
            dot.add_products(&[R::ZERO, R::ONE], &[wide, tiny]),
            Err(Range)
        );
        assert_eq!(dot.into_inner(), -R::ONE);
    }
    Ok(())
}

#[test]
fn sparse_streams_match_dense_products_through_cancellation() -> Result<(), ConversionError> {
    let mut sum = RationalSum::default();
    let mut dot = RationalDot::default();
    for bits in [1024, 1024, 2048, 4096, 4096, 300, 50] {
        let high = BigUint::from(1u8) << (bits - 1usize);
        let x = R::from_ratio(BigInt::from(&high + 1u8), high)?;
        let terms = [R::ZERO, x.clone(), -&x, R::ZERO, R::ONE, -R::ONE];
        let weights = [x.clone(), R::ONE, R::ONE, -&x, x.clone(), R::ZERO];
        let exact: R = terms.iter().zip(&weights).map(|(a, b)| a * b).sum();
        assert_eq!(exact, x);
        for i in 0..=terms.len() {
            sum.clear();
            dot.clear();
            let mut tail = RationalDot::default();
            for (a, b) in terms.iter().zip(&weights) {
                sum.push(&(a * b))?;
            }
            dot.add_products(&terms[..i], &weights[..i])?;
            tail.add_products(&terms[i..], &weights[i..])?;
            dot.merge(&tail)?;
            assert_eq!(dot.value(), &exact);
            assert_eq!(sum.value(), &exact);
        }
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

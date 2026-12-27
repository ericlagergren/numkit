//! Compile-time construction using each rational representation.

use numkit::{
    ConversionError, Fixed256, Rational32, Rational64, Rational128, Rational256, prelude::rat,
};

#[test]
fn checked_constants() -> Result<(), ConversionError> {
    const A: Rational32 = rat!(-2_147_483_648 / 4_294_967_295 as Rational32);
    const B: Rational64 = rat!(-9223372036854775808 / 18446744073709551615 as Rational64);
    const C: Rational128 = rat!(
        -170141183460469231731687303715884105728
            / 340282366920938463463374607431768211455 as Rational128
    );
    const D: Rational256 = rat!(
        -57896044618658097711785492504343953926634992332820282019728792003956564819968
            / 115792089237316195423570985008687907853269984665640564039457584007913129639935
                as Rational256
    );
    assert_eq!(A, Rational32::new(i32::MIN, u32::MAX)?);
    assert_eq!(B, Rational64::new(i64::MIN, u64::MAX)?);
    assert_eq!(C, Rational128::new(i128::MIN, u128::MAX)?);
    assert_eq!(D, Rational256::new(Fixed256::MIN, [u64::MAX; 4])?);
    assert_eq!(rat!(-0 / 13 as Rational256), Rational256::ZERO);
    assert_eq!(rat!(1_250 / 2_500 as Rational32), Rational32::new(1, 2)?);
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn arbitrary_constant() -> Result<(), ConversionError> {
    use numkit::Rational;
    const X: Rational = rat!(-170141183460469231731687303715884105728 / 2 as Rational);
    assert_eq!(X, Rational::new(i128::MIN, 2)?);
    assert_eq!(rat!(-2 / 3 as Rational), Rational::new(-2, 3)?);
    Ok(())
}

#[cfg(all(feature = "alloc", feature = "num-traits"))]
#[test]
fn generic_identities() -> Result<(), ConversionError> {
    use num_traits::{One, Zero};
    use numkit::{BigInt, Rational};
    fn sum<T: Zero>(values: impl IntoIterator<Item = T>) -> T {
        values.into_iter().fold(T::zero(), |x, y| x + y)
    }
    fn product<T: One>(values: impl IntoIterator<Item = T>) -> T {
        values.into_iter().fold(T::one(), |x, y| x * y)
    }
    assert_eq!(Rational::zero(), Rational::ZERO);
    assert_eq!(Rational::one(), Rational::ONE);
    let small = rat!(-2 / 3 as Rational32);
    let big = Rational::from_ratio(BigInt::from(1u8) << 1024usize, 5u8.into())?;
    let terms = [big.clone(), Rational::from(small), -big.clone()];
    assert_eq!(Rational32::try_from(sum(terms))?, small);
    assert!(sum([big.clone(), -big.clone()]).is_zero());
    assert!(product([big.clone(), big.checked_recip()?]).is_one());
    assert_eq!(
        Rational32::try_from(product([
            big.clone(),
            Rational::from(small),
            big.checked_recip()?
        ]))?,
        small
    );
    assert_eq!(Rational256::try_from(big), Err(ConversionError::Range));
    Ok(())
}

#[cfg(all(feature = "alloc", feature = "num-traits"))]
#[test]
fn generic_constant_identities() -> Result<(), ConversionError> {
    use num_traits::{ConstOne, ConstZero};
    use numkit::Rational;

    const fn identities<T: ConstZero + ConstOne>() -> (T, T) {
        (T::ZERO, T::ONE)
    }

    const PAIR: (Rational, Rational) = identities();
    let (zero, one) = PAIR;
    assert_eq!(zero, Rational::ZERO);
    assert_eq!(one, Rational::ONE);
    let x = Rational::new(-2, 3)?;
    assert_eq!(x.mul_add(&one, &zero), x);
    Ok(())
}

#[cfg(all(feature = "alloc", feature = "num-traits"))]
#[test]
fn generic_exact_mul_add() -> Result<(), ConversionError> {
    use num_traits::MulAdd;
    use numkit::{BigInt, Rational};

    fn fused<X: MulAdd<Y, Z>, Y, Z>(x: X, y: Y, z: Z) -> X::Output {
        x.mul_add(y, z)
    }

    // (2^1024 + 1) / 3 * (−3 / 5) + 2^1024 / 5 = −1 / 5.
    // Cancellation returns a bounded result after a promoted product.
    let n = BigInt::from(1u8) << 1024usize;
    let x = Rational::from_ratio(&n + 1u8, 3u8.into())?;
    let y = Rational::new(-3, 5)?;
    let z = Rational::from_ratio(n, 5u8.into())?;
    let expected = Rational::new(-1, 5)?;
    assert_eq!(fused(&x, &y, &z), expected);
    assert_eq!(fused(&x, &y, z.clone()), expected);
    assert_eq!(fused(&x, y.clone(), &z), expected);
    assert_eq!(fused(&x, y.clone(), z.clone()), expected);
    assert_eq!(fused(x.clone(), &y, &z), expected);
    assert_eq!(fused(x.clone(), &y, z.clone()), expected);
    assert_eq!(fused(x.clone(), y.clone(), &z), expected);
    assert_eq!(fused(x, y, z), expected);
    Ok(())
}

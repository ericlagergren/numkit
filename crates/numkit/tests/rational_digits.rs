//! Fractional decimal digits from bounded ratios.

use numkit::{ConversionError, Fixed256, Rational32, Rational64, Rational128, Rational256};

#[test]
fn fractional_expansions() -> Result<(), ConversionError> {
    macro_rules! check {
        ($ty:ty) => {{
            assert_eq!(<$ty>::ZERO.decimal_digits().next(), None);
            assert_eq!(<$ty>::ONE.decimal_digits().next(), None);
            let x = <$ty>::from(Rational32::new(-201, 200)?);
            assert!(x.decimal_digits().eq([0, 0, 5]));
            let y = <$ty>::from(Rational32::new(-7, 6)?);
            assert!(y.decimal_digits().take(5).eq([1, 6, 6, 6, 6]));
            let z = <$ty>::from(Rational32::new(1, 333)?);
            assert!(z.decimal_digits().take(6).eq([0, 0, 3, 0, 0, 3]));
        }};
    }
    check!(Rational32);
    check!(Rational64);
    check!(Rational128);
    check!(Rational256);
    // The last nonzero digit of 1 / 2^255 is the units digit of 5^255.
    let x = Rational256::new(Fixed256::from_i128(1), [0, 0, 0, 1 << 63])?;
    assert!(x.decimal_digits().skip(254).eq([5]));
    Ok(())
}

#[test]
fn unsigned_denominator_limits() -> Result<(), ConversionError> {
    // 2^(n-1) / (2^n - 1) = 1/2 + 1/(2*(2^n - 1)).
    fn check(mut digits: impl Iterator<Item = u8>, zeros: usize, suffix: [u8; 5]) {
        assert_eq!(digits.next(), Some(5));
        assert!(
            digits
                .by_ref()
                .take(zeros)
                .eq(core::iter::repeat_n(0, zeros))
        );
        assert!(digits.take(5).eq(suffix));
    }
    let a = Rational32::new(i32::MIN, u32::MAX)?;
    let b = Rational64::new(i64::MIN, u64::MAX)?;
    let c = Rational128::new(i128::MIN, u128::MAX)?;
    let d = Rational256::new(Fixed256::MIN, [u64::MAX; 4])?;
    check(a.decimal_digits(), 8, [1, 1, 6, 4, 1]);
    check(b.decimal_digits(), 18, [2, 7, 1, 0, 5]);
    check(c.decimal_digits(), 37, [1, 4, 6, 9, 3]);
    check(d.decimal_digits(), 76, [4, 3, 1, 8, 0]);
    #[cfg(feature = "alloc")]
    {
        use numkit::Rational;

        macro_rules! compare {
            ($x:ident) => {
                assert!(
                    $x.decimal_digits()
                        .take(512)
                        .eq(Rational::from($x).decimal_digits().take(512))
                );
            };
        }
        compare!(a);
        compare!(b);
        compare!(c);
        compare!(d);
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn inline_and_promoted_streams() -> Result<(), Box<dyn std::error::Error>> {
    use numkit::{BigInt, BigUint, Rational};
    for k in [90usize, 180, 256, 1000] {
        let d = (BigUint::from(1u8) << k) + 1u8;
        let mut digits = Rational::from_ratio(BigInt::from(-1), d.clone())?.decimal_digits();
        let mut r = BigUint::from(1u8);
        for _ in 0..400 {
            r *= 10u8;
            let q = &r / &d;
            assert_eq!(digits.next().map(BigUint::from), Some(q));
            r %= &d;
        }
    }
    Ok(())
}

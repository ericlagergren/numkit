//! Exact reconstruction of finite regular continued fractions.
#![cfg(feature = "alloc")]

use numkit::{
    BigInt, BigUint,
    ConversionError::{self, Invalid, Range},
    Rational as R,
};

#[test]
fn round_trips() -> Result<(), ConversionError> {
    for n in -32..=32 {
        for d in 1..=32 {
            let x = R::new(n, d)?;
            assert_eq!(R::from_continued_fraction(x.continued_fraction()?)?, x);
        }
    }
    // The signed floor, the last partial quotient and both components
    // of the result exceed the inline representation.
    let a = BigInt::from(-1) << 521usize;
    let b = (BigUint::from(1u8) << 1031usize) + 7u8;
    let x = R::from_ratio(&a * BigInt::from(b.clone()) + 1u8, b.clone())?;
    assert_eq!(R::from_continued_fraction([a, b.into()])?, x);
    assert_eq!(R::from_continued_fraction(x.continued_fraction()?)?, x);
    Ok(())
}

#[test]
fn alternate_expansions() -> Result<(), ConversionError> {
    assert_eq!(R::from_continued_fraction([-1, 1])?, R::ZERO);
    assert_eq!(
        R::from_continued_fraction([3, 7, 15, 1])?,
        R::new(355, 113)?
    );
    let x = R::from_continued_fraction([-2, 1, 2, 1])?;
    assert_eq!(x, R::new(-5, 4)?);
    assert!(x.continued_fraction()?.eq([-2, 1, 3].map(BigInt::from)));
    Ok(())
}

#[test]
fn invalid_terms() {
    assert_eq!(
        R::from_continued_fraction(core::iter::empty::<i32>()),
        Err(Invalid)
    );
    for tail in [-1, 0] {
        assert_eq!(R::from_continued_fraction([0, tail]), Err(Invalid));
        assert_eq!(R::from_continued_fraction([-1, 1, tail, 2]), Err(Invalid));
    }
}

#[test]
fn term_budget() -> Result<(), ConversionError> {
    assert_eq!(R::from_continued_fraction_with_limit([1], 0), Err(Range));
    assert_eq!(R::from_continued_fraction_with_limit([3, 7], 1), Err(Range));
    assert_eq!(
        R::from_continued_fraction_with_limit([3, 7], 2)?,
        R::new(22, 7)?
    );
    let mut reads = 0;
    let terms = core::iter::repeat(1).inspect(|_| reads += 1);
    assert_eq!(R::from_continued_fraction_with_limit(terms, 8), Err(Range));
    assert_eq!(reads, 9);
    Ok(())
}

#[test]
fn already_within_denominator_cap() -> Result<(), Box<dyn std::error::Error>> {
    for d in [1, 113, u64::MAX] {
        let x = R::new(-1, d.into())?;
        assert_eq!(x.limit_denominator(d)?, x);
        assert_eq!(x.limit_denominator(0), Err(Invalid));
    }
    let x = R::new(1, 1u128 << 64)?;
    assert_ne!(x.limit_denominator(u64::MAX)?, x);
    Ok(())
}

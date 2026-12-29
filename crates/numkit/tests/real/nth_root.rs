//! Non-square root domains and algebraic separation in both radices.

use core::cmp::Ordering::{Equal, Greater, Less};

use numkit::{
    Decimal, FloatContext, Rational, Rounding,
    binary::Float,
    real::{Real, RealEndpoint, RealError},
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn exact_powers_and_domains() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let r = Real::<T>::from;
        for (x, n, expected) in [(81, 4, 3), (-32, 5, -2), (-27, 3, -3), (-5, 1, -5)] {
            let root = r(x).nth_root(n);
            assert_eq!(root.compare(&r(expected))?, Equal);
        }
        assert_eq!(r(1).nth_root(0).sign(), Err(RealError::Domain));
        assert_eq!(r(-1).nth_root(4).sign(), Err(RealError::Domain));
        assert_eq!(r(-1).sqrt().nth_root(1).sign(), Err(RealError::Domain));
        let third = Real::<T>::from(Rational::new(1, 3)?);
        let product = third * r(3);
        let gap = &product - r(1);
        assert_eq!(gap.clone().nth_root(4).sign()?, Equal);
        let epsilon = Real::from(Rational::new(1, 10_u128.pow(25))?);
        assert_eq!((gap + &epsilon).nth_root(4).sign()?, Greater);
        let root = r(2).sqrt();
        let near = &root - (&root - epsilon);
        assert_eq!(
            near.nth_root(4).bounds_with(&T::Context::new(4)?),
            Err(RealError::Unresolved)
        );
        let root = r(2).nth_root(2);
        assert_eq!((&root * &root).enclose(4)?, r(2).enclose(4)?);
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn shared_irrational_roots_certify_their_powers() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        for (n, denominator) in [(3, -3), (4, 3), (5, -3), (7, 3)] {
            // A negative denominator exercises the choice of numerator
            // when taking the root of a quotient.
            let x = Real::<T>::from(2) / Real::from(denominator);
            let root = x.clone().nth_root(n);
            let power: Real<T> = (0..n).map(|_| root.clone()).product();
            assert_eq!(power.compare(&x)?, Equal);
            for (offset, expected) in [(-1, Less), (1, Greater)] {
                let epsilon = Real::<T>::from(Rational::new(offset, 10_u128.pow(20))?);
                assert_eq!((&power - &x + epsilon).sign()?, expected);
            }
        }
        let cube = Real::<T>::from(2).nth_root(3);
        let two = &cube * &cube * &cube;
        let cx = T::Context::new(3)?.with_rounding(Rounding::Floor);
        assert_eq!(two.round_with(&cx)?, T::from(2));
        // Different expressions for the same sixth root.
        let nested = Real::<T>::from(2).sqrt().nth_root(3);
        let direct = Real::<T>::from(2).nth_root(6);
        assert_eq!(nested.compare(&direct)?, Equal);
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn maximum_degree_preserves_radix_powers_and_canonical_zero() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let cx = T::Context::new(8)?;
        let n = u32::MAX;
        for sign in [false, true] {
            for e in [-1, 0, 1] {
                let x = T::unit(i64::from(n) * e)?;
                let y = T::unit(e)?;
                let root = Real::<T>::from_exact(if sign { -x } else { x })?.nth_root(n);
                assert_eq!(root.round_with(&cx)?, if sign { -y } else { y });
            }
            for degree in [n - 1, n] {
                let zero = if sign { -T::ZERO } else { T::ZERO };
                let root = Real::<T>::from_exact(zero)?.nth_root(degree);
                let value = root.round_with(&cx)?;
                assert!(value.is_zero());
                assert!(!value.is_sign_negative());
            }
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

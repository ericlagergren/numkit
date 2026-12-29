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
            assert_eq!(root.compare(&r(expected), 32)?.value, Equal);
        }
        assert_eq!(r(1).nth_root(0).sign(32), Err(RealError::Domain));
        assert_eq!(r(-1).nth_root(4).sign(32), Err(RealError::Domain));
        assert_eq!(r(-1).sqrt().nth_root(1).sign(32), Err(RealError::Domain));
        let third = Real::<T>::from(Rational::new(1, 3)?);
        let gap = third * r(3) - r(1);
        assert_eq!(gap.clone().nth_root(4).sign(16)?.value, Equal);
        let near = gap + Real::from(Rational::new(1, 10_u128.pow(25))?);
        assert_eq!(near.nth_root(4).sign(16), Err(RealError::Unresolved));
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
            assert_eq!(power.compare(&x, 256)?.value, Equal);
            for (offset, expected) in [(-1, Less), (1, Greater)] {
                let epsilon = Real::<T>::from(Rational::new(offset, 10_u128.pow(20))?);
                assert_eq!((&power - &x + epsilon).sign(192)?.value, expected);
            }
        }
        let cube = Real::<T>::from(2).nth_root(3);
        let two = &cube * &cube * &cube;
        let cx = T::Context::new(3)?.with_rounding(Rounding::Floor);
        let proof = two.round_with(&cx, 128)?;
        assert_eq!(proof.value, T::from(2));
        assert!(proof.bounds.is_singleton());
        // Different expressions for the same sixth root.
        let nested = Real::<T>::from(2).sqrt().nth_root(3);
        let direct = Real::<T>::from(2).nth_root(6);
        assert_eq!(nested.compare(&direct, 192)?.value, Equal);
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

#[test]
fn maximum_degree_preserves_zero_signs_and_radix_powers() -> Test {
    fn check<T: RealEndpoint + core::fmt::Debug>() -> Test {
        let cx = T::Context::new(8)?;
        let n = u32::MAX;
        for sign in [false, true] {
            for e in [-1, 0, 1] {
                let x = T::unit(i64::from(n) * e)?;
                let y = T::unit(e)?;
                let root = Real::<T>::from_exact(if sign { -x } else { x })?.nth_root(n);
                assert_eq!(root.round_with(&cx, 32)?.value, if sign { -y } else { y });
            }
            for degree in [n - 1, n] {
                let zero = if sign { -T::ZERO } else { T::ZERO };
                let root = Real::<T>::from_exact(zero)?.nth_root(degree);
                let value = root.round_with(&cx, 16)?.value;
                assert!(value.is_zero());
                assert_eq!(value.is_sign_negative(), sign);
            }
        }
        Ok(())
    }
    check::<Decimal>()?;
    check::<Float>()
}

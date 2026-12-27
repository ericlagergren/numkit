//! Every generated rational is reduced. Fuzzer input has a fixed size
//! and all property strategies can shrink to zero.
#![cfg(any(feature = "arbitrary", feature = "proptest"))]

#[cfg(feature = "alloc")]
use numkit::Rational;
use numkit::{Rational32, Rational64, Rational128, Rational256};

#[cfg(feature = "arbitrary")]
mod fuzzing {
    use arbitrary::{Arbitrary, Unstructured};
    use ruint::aliases::U512;

    #[cfg(feature = "alloc")]
    use super::Rational;
    use super::{Rational32, Rational64, Rational128, Rational256};

    fn check<T: for<'a> Arbitrary<'a> + ToString>(bytes: usize) {
        let size = 1 + 2 * bytes;
        assert_eq!(T::size_hint(0), (size, Some(size)));
        assert_eq!(
            T::arbitrary(&mut Unstructured::new(&[]))
                .unwrap()
                .to_string(),
            "0"
        );
        let mut raw = vec![0; size + 3];
        let unit = U512::ONE << (8 * bytes - 1);
        let max = unit + unit.wrapping_sub(U512::ONE);
        let top = unit - U512::ONE;
        for (class, output) in [
            (0, "0".to_string()),
            (10, "0".to_string()),
            (11, top.to_string()),
            (12, format!("-{unit}")),
            (13, format!("-{unit}/{max}")),
            (14, format!("1/{max}")),
        ] {
            raw[0] = class;
            let mut u = Unstructured::new(&raw);
            assert_eq!(T::arbitrary(&mut u).unwrap().to_string(), output);
            assert_eq!(u.len(), 3);
        }
        // Multiplying numerator and denominator by 2^(4*bytes) leaves
        // the same reduced value. Discard nonzero low bits in class 6.
        raw[0] = 6;
        raw[1] = 255;
        raw[1 + bytes] = 2;
        raw[1 + bytes / 2] = 6;
        raw[1 + bytes + bytes / 2] = 9;
        assert_eq!(
            T::arbitrary(&mut Unstructured::new(&raw))
                .unwrap()
                .to_string(),
            "2/3"
        );
        raw.fill(255);
        assert_eq!(
            T::arbitrary(&mut Unstructured::new(&raw))
                .unwrap()
                .to_string(),
            format!("{}/{top}", top - U512::ONE)
        );
    }

    #[test]
    fn extremes_and_common_factors() {
        check::<Rational32>(4);
        check::<Rational64>(8);
        check::<Rational128>(16);
        check::<Rational256>(32);
        #[cfg(feature = "alloc")]
        check::<Rational>(64);
    }
}

#[cfg(feature = "proptest")]
mod properties {
    use core::str::FromStr;

    use proptest::{
        arbitrary::{Arbitrary, any},
        strategy::{Strategy, ValueTree},
        test_runner::TestRunner,
    };

    #[cfg(feature = "alloc")]
    use super::Rational;
    use super::{Rational32, Rational64, Rational128, Rational256};

    fn check<T: Arbitrary + FromStr + ToString + Eq>() {
        let mut runner = TestRunner::deterministic();
        let strategy = any::<T>();
        let mut signs = [false; 2];
        for _ in 0..32 {
            let mut tree = strategy.new_tree(&mut runner).unwrap();
            let x = tree.current();
            let text = x.to_string();
            assert_eq!(text.parse::<T>().ok(), Some(x));
            if text != "0" {
                signs[usize::from(text.starts_with('-'))] = true;
            }
            while tree.simplify() {}
            assert_eq!(tree.current().to_string(), "0");
        }
        assert_eq!(signs, [true, true]);
    }

    #[test]
    fn round_trip_and_shrink() {
        check::<Rational32>();
        check::<Rational64>();
        check::<Rational128>();
        check::<Rational256>();
        #[cfg(feature = "alloc")]
        check::<Rational>();
    }
}

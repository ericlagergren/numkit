//! Generator inputs stay paired and valid during shrinking.
#![cfg(any(feature = "arbitrary", feature = "proptest"))]

use numkit::{Ball, Bid64, Complex, Dual, Fixed32, Interval};

#[cfg(feature = "arbitrary")]
mod fuzz {
    use arbitrary::{Arbitrary, Unstructured};

    use super::{Ball, Bid64, Complex, Dual, Fixed32, Interval};

    /// Use the existing scalar generator's class and low word fields.
    fn seed(class: u8, word: u64) -> [u8; 16] {
        let mut bytes = [0u8; 16];
        bytes[0] = class;
        bytes[8..].copy_from_slice(&word.to_le_bytes());
        bytes
    }

    #[test]
    fn preserve_pair_fields() -> arbitrary::Result<()> {
        let data = [seed(13, 0), seed(13, 2)].concat();
        assert_eq!(Complex::<Bid64>::size_hint(0), (32, Some(32)));
        assert_eq!(Dual::<Bid64>::try_size_hint(1).unwrap(), (32, Some(32)));
        assert!(Dual::<Bid64>::try_size_hint(usize::MAX).is_err());
        let mut reader = Unstructured::new(&data);
        let z = Complex::<Bid64>::arbitrary(&mut reader)?;
        assert!(reader.is_empty());
        assert!(z.re.is_infinite() && z.im.is_signaling());
        let d = Dual::<Bid64>::arbitrary_take_rest(Unstructured::new(&data))?;
        assert_eq!(d.value.to_bits(), z.re.to_bits());
        assert_eq!(d.derivative.to_bits(), z.im.to_bits());
        let bounds = Interval::<Bid64>::arbitrary(&mut Unstructured::new(&data))?;
        assert_eq!(bounds.into_bounds(), (Bid64::ZERO, Bid64::ZERO));
        let ball = Ball::<Bid64>::arbitrary(&mut Unstructured::new(&data))?;
        assert_eq!(ball.into_parts(), (Bid64::ZERO, Bid64::ZERO));
        Ok(())
    }

    #[test]
    fn bounds_and_signed_minimum() -> arbitrary::Result<()> {
        type F = Fixed32<0>;
        let mut negative = seed(0, 3);
        negative[3] = 1;
        let data = [seed(0, 7), negative].concat();
        let mut input = Unstructured::new(&data);
        let x = Interval::<F>::arbitrary(&mut input)?;
        assert_eq!(x.into_bounds(), (F::from_raw(-3), F::from_raw(7)));
        assert!(input.is_empty());
        let y = Ball::<F>::arbitrary_take_rest(Unstructured::new(&data))?;
        assert_eq!(y.into_parts(), (F::from_raw(7), F::from_raw(3)));
        negative[1] = 6; // max + 1 when the low word is divisible by three
        let data = [seed(0, 7), negative].concat();
        let d = Dual::<F>::arbitrary(&mut Unstructured::new(&data))?;
        assert_eq!(d.derivative, F::MIN);
        let y = Ball::<F>::arbitrary(&mut Unstructured::new(&data))?;
        assert_eq!(y.into_parts(), (d.value, F::ZERO));
        Ok(())
    }

    #[test]
    fn equal_values_distinct_quanta_and_exhaustion() -> arbitrary::Result<()> {
        let mut negative = seed(0, 0);
        negative[3] = 1;
        negative[4] = 3; // scalar exponent -2
        let data = [negative, seed(0, 0)].concat();
        let (lo, hi) =
            Interval::<Bid64>::arbitrary_take_rest(Unstructured::new(&data))?.into_bounds();
        assert_eq!(
            (lo.to_string(), hi.to_string()),
            ("-0.00".into(), "0".into())
        );
        let mut empty = Unstructured::new(&[]);
        assert!(Ball::<Bid64>::arbitrary(&mut empty)?.is_singleton());
        assert!(Interval::<Bid64>::arbitrary(&mut empty)?.is_singleton());
        assert_eq!(
            Dual::<Complex<u16>>::arbitrary(&mut empty)?,
            Dual::new(Complex::new(0, 0), Complex::new(0, 0))
        );
        Ok(())
    }
}

#[cfg(feature = "proptest")]
mod properties {
    use numkit::{Dpd256, Numeric, Scaled128};
    use proptest::{
        arbitrary::{Arbitrary, any, any_with},
        prop_assert, proptest,
        strategy::{Just, Strategy, ValueTree},
        test_runner::TestRunner,
    };

    use super::{Ball, Bid64, Complex, Dual, Fixed32, Interval};

    proptest! {
        #[test]
        fn valid_domains(
            x: Interval<Dpd256>, y: Ball<Scaled128>, z: Interval<Numeric<8, -2>>, b: Ball<Bid64>
        ) {
            let (a, c) = x.into_bounds();
            prop_assert!(a.is_finite() && c.is_finite() && a <= c);
            prop_assert!(y.radius() >= &Scaled128::ZERO);
            let (a, c) = z.into_bounds();
            prop_assert!(a <= c);
            prop_assert!(b.center().is_finite() && b.radius().is_finite());
            prop_assert!(b.radius() >= &Bid64::ZERO);
        }

        #[cfg(feature = "alloc")]
        #[test]
        fn promoted(x: Interval<numkit::Decimal>, y: Ball<numkit::Decimal>) {
            let (a, b) = x.into_bounds();
            prop_assert!(a.is_finite() && b.is_finite() && a <= b);
            prop_assert!(y.center().is_finite() && y.radius().is_finite());
            prop_assert!(y.radius() >= &numkit::Decimal::ZERO);
        }

    }

    #[test]
    fn independent_parameters() {
        #[derive(Clone, Debug, Eq, PartialEq)]
        struct Marker(u8);

        impl Arbitrary for Marker {
            type Parameters = u8;
            type Strategy = Just<Self>;

            fn arbitrary_with(parameter: u8) -> Self::Strategy {
                Just(Self(parameter))
            }
        }

        let mut runner = TestRunner::deterministic();
        let strategy = any_with::<Complex<Dual<Marker>>>(((1, 2), (3, 4)));
        let pair = strategy.new_tree(&mut runner).unwrap().current();
        assert_eq!(pair.re, Dual::new(Marker(1), Marker(2)));
        assert_eq!(pair.im, Dual::new(Marker(3), Marker(4)));
    }

    #[test]
    fn shrink_to_zero() {
        let mut runner = TestRunner::deterministic();
        type F = Fixed32<2>;
        let mut tree = any::<(Interval<Bid64>, Ball<F>, Complex<Dual<F>>)>()
            .new_tree(&mut runner)
            .unwrap();
        loop {
            let (x, y, z) = tree.current();
            let (a, b) = x.into_bounds();
            assert!(a.is_finite() && b.is_finite() && a <= b);
            assert!(y.radius() >= &F::ZERO);
            if !tree.simplify() {
                assert!(a.is_zero() && b.is_zero());
                assert_eq!(y.into_parts(), (F::ZERO, F::ZERO));
                let zero = Dual::new(F::ZERO, F::ZERO);
                assert_eq!(z, Complex::new(zero, zero));
                break;
            }
        }
    }
}

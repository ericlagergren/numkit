//! Conversions round once and agree with the exact arbitrary-precision path.
#![cfg(test)]

use core::fmt::Debug;

use num_traits::{ConstOne, ConstZero, FromPrimitive, Signed, ToPrimitive};
use numkit::{
    Bid32, Bid64, Bid128, Bid256, Compact64, DotNetDecimal, Dpd32, Dpd64, Dpd128, Dpd256, Fixed32,
    Fixed64, Fixed128, Fixed256, NumClassify, Numeric, Scaled96, Scaled256,
};

fn signs<T>()
where
    T: Signed + ConstZero + ConstOne + NumClassify + PartialOrd + ToString + Debug,
    T::FromStrRadixErr: Debug,
{
    let n = |s| T::from_str_radix(s, 10).unwrap();
    assert!(T::from_str_radix("10", 16).is_err());
    assert_eq!(<T as ConstZero>::ZERO, n("0"));
    assert_eq!(<T as ConstOne>::ONE, n("1"));
    assert_eq!(n("-1.50").abs().to_string(), "1.50");
    assert_eq!(n("3").abs_sub(&n("5")), n("0"));
    assert_eq!(n("5").abs_sub(&n("-3")), n("8"));
    assert!(n("NaN").abs_sub(&n("1")).is_nan() && n("1").abs_sub(&n("NaN")).is_nan());
    for (s, sign) in [("-7", "-1"), ("-0", "-1"), ("0", "1"), ("Infinity", "1")] {
        assert_eq!(n(s).signum(), n(sign));
        assert_eq!(n(s).is_negative(), sign == "-1");
        assert_eq!(n(s).is_positive(), sign == "1");
    }
    assert!(n("NaN").signum().is_nan());
}

#[test]
fn signed_floats() {
    signs::<Bid32>();
    signs::<Dpd64>();
    signs::<Bid128>();
    signs::<Dpd256>();
    #[cfg(feature = "alloc")]
    signs::<numkit::Decimal>();
}

/// Truncation and range checks follow `f64` where it can hold the value.
fn integers<T: FromPrimitive + ToPrimitive + core::str::FromStr>()
where
    T::Err: Debug,
{
    for (s, x) in [
        ("2.9", 2.9),
        ("-2.9", -2.9),
        ("-0.9", -0.9),
        ("0", 0.0),
        ("-129", -129.0),
    ] {
        let d: T = s.parse().unwrap();
        assert_eq!(d.to_i8(), ToPrimitive::to_i8(&x), "{s}");
        assert_eq!(d.to_u8(), ToPrimitive::to_u8(&x), "{s}");
        assert_eq!(d.to_i64(), ToPrimitive::to_i64(&x), "{s}");
        assert_eq!(d.to_u64(), ToPrimitive::to_u64(&x), "{s}");
        assert_eq!(d.to_i128(), ToPrimitive::to_i128(&x), "{s}");
        assert_eq!(d.to_u128(), ToPrimitive::to_u128(&x), "{s}");
        assert_eq!(d.to_f64(), Some(x), "{s}");
        assert_eq!(d.to_f32(), Some(x as f32), "{s}");
    }
    assert_eq!(T::from_i8(-7).unwrap().to_i8(), Some(-7));
    assert_eq!(T::from_u8(255).unwrap().to_u64(), Some(255));
}

#[test]
fn every_type() {
    integers::<Bid32>();
    integers::<Dpd32>();
    integers::<Bid64>();
    integers::<Dpd128>();
    integers::<Bid256>();
    integers::<Fixed32<4>>();
    integers::<Fixed64<4>>();
    integers::<Fixed128<4>>();
    integers::<Fixed256<4>>();
    integers::<Numeric<9, 4>>();
    integers::<Scaled96>();
    integers::<Scaled256>();
    integers::<Compact64>();
    integers::<DotNetDecimal>();
    #[cfg(feature = "alloc")]
    integers::<numkit::Decimal>();
}

#[test]
fn limits() {
    // Floating types round integers and fixed types reject them.
    assert_eq!(
        Bid32::from_i64(12_345_675).unwrap().to_string(),
        "1.234568E+7"
    );
    assert_eq!(
        Bid32::from_u128(u128::MAX).unwrap().to_string(),
        "3.402824E+38"
    );
    assert_eq!(Fixed32::<2>::from_i64(i64::MAX), None);
    assert_eq!(Fixed64::<-3>::from_i64(1234), None);
    assert_eq!(Fixed64::<-3>::from_i64(5000).unwrap().raw(), 5);
    assert_eq!(
        Fixed128::<0>::from_i128(i128::MIN).unwrap().to_i128(),
        Some(i128::MIN)
    );
    assert_eq!(
        Bid256::from_u128(u128::MAX).unwrap().to_u128(),
        Some(u128::MAX)
    );
    // Binary input rounds once to the precision or scale.
    assert_eq!(
        <Bid64 as FromPrimitive>::from_f64(0.1).unwrap().to_string(),
        "0.1000000000000000"
    );
    assert_eq!(
        <Bid64 as FromPrimitive>::from_f64(1500.0)
            .unwrap()
            .to_string(),
        "1500"
    );
    assert_eq!(
        <Fixed64<2> as FromPrimitive>::from_f64(0.125)
            .unwrap()
            .raw(),
        12
    );
    assert_eq!(
        <Fixed64<2> as FromPrimitive>::from_f64(-1.005)
            .unwrap()
            .raw(),
        -100
    );
    assert_eq!(
        <Fixed64<2> as FromPrimitive>::from_f32(0.1).unwrap().raw(),
        10
    );
    // Special values exist only in floating types.
    assert!(
        <Bid64 as FromPrimitive>::from_f64(-f64::NAN)
            .unwrap()
            .is_sign_negative()
    );
    assert_eq!(
        <Dpd64 as FromPrimitive>::from_f64(f64::NEG_INFINITY),
        Some(Dpd64::NEG_INFINITY)
    );
    assert_eq!(
        <Bid64 as FromPrimitive>::from_f64(-0.0)
            .unwrap()
            .to_string(),
        "-0"
    );
    for x in [f64::NAN, f64::INFINITY, 1e300] {
        assert_eq!(<Fixed256<2> as FromPrimitive>::from_f64(x), None);
        assert_eq!(
            <Scaled96 as FromPrimitive>::from_f64(x).is_some(),
            x.is_finite()
        );
    }
    for x in [Bid64::NAN, Bid64::INFINITY, Bid64::MAX] {
        assert_eq!((x.to_i64(), x.to_u128()), (None, None));
    }
    assert!(ToPrimitive::to_f64(&Bid64::NAN).unwrap().is_nan());
    assert_eq!(
        ToPrimitive::to_f64(&Bid64::NEG_INFINITY),
        Some(f64::NEG_INFINITY)
    );
    assert_eq!(ToPrimitive::to_f64(&Bid128::MAX), Some(f64::INFINITY));
    assert_eq!(ToPrimitive::to_f32(&Bid64::MAX), Some(f32::INFINITY));
    assert_eq!(ToPrimitive::to_f64(&Bid128::MIN_POSITIVE), Some(0.0));
    // One rounding step, not two through binary64.
    let x: Bid128 = "1.00000017881393432617187499".parse().unwrap();
    assert_eq!(ToPrimitive::to_f32(&x), Some(1.000_000_1));
    assert_eq!(ToPrimitive::to_f64(&x).unwrap() as f32, 1.000_000_2);
}

#[test]
fn binary_inputs() {
    // Widening a binary32 input must preserve every bit of its value.
    for x in [f32::from_bits(1), f32::MIN_POSITIVE, -0.0, 0.1, f32::MAX] {
        let d = <Bid256 as FromPrimitive>::from_f32(x).unwrap();
        assert_eq!(ToPrimitive::to_f32(&d).unwrap().to_bits(), x.to_bits());
        assert!(
            d.total_cmp(&<Bid256 as FromPrimitive>::from_f64(x.into()).unwrap())
                .is_eq()
        );
    }
    assert!(
        <Dpd32 as FromPrimitive>::from_f32(-f32::NAN)
            .unwrap()
            .is_sign_negative()
    );
    assert_eq!(
        <DotNetDecimal as FromPrimitive>::from_f32(f32::INFINITY),
        None
    );
    assert_eq!(
        <DotNetDecimal as FromPrimitive>::from_f64(-0.0)
            .unwrap()
            .to_bits(),
        [0, 0, 0, 1 << 31]
    );
    // Rounding directly to cents must distinguish the neighbors of a tie.
    for (x, raw) in [
        (0.125f64.next_down(), 12),
        (0.125, 12),
        (0.125f64.next_up(), 13),
        (0.375, 38),
    ] {
        assert_eq!(
            <Fixed64<2> as FromPrimitive>::from_f64(x).unwrap().raw(),
            raw
        );
    }
    assert_eq!(
        <Fixed64<-2> as FromPrimitive>::from_f64(250.0)
            .unwrap()
            .raw(),
        2
    );
    assert_eq!(
        <Fixed64<-2> as FromPrimitive>::from_f64(350.0)
            .unwrap()
            .raw(),
        4
    );
}

#[cfg(feature = "alloc")]
#[test]
fn against_exact_values() {
    use numkit::{Decimal, Rounding::HalfEven};

    let mut state = 7219u64;
    let mut next = || {
        // SplitMix64
        state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    };
    // Include both sides of the stack coefficient limits and the
    // normal/subnormal boundary. An odd mantissa prevents cancellation.
    let odd = |e: i32| f64::from_bits(((e + 1075) as u64) << 52 | 1);
    let edges = [
        0.0,
        -0.0,
        f64::MAX,
        f64::MIN_POSITIVE,
        f64::MIN_POSITIVE.next_down(),
        f64::from_bits(1),
        f64::EPSILON,
        odd(-190),
        odd(-189),
        odd(459),
        odd(460),
    ];
    let random = (0..4000).map(|i| {
        let bits = next();
        if i % 2 == 0 {
            // Moderate exponents keep the fixed-point types in range.
            f64::from_bits(bits & !(0x7ff << 52) | (990 + bits % 70) << 52)
        } else {
            f64::from_bits(bits)
        }
    });
    for x in edges.into_iter().chain(random) {
        let exact = Decimal::from(x);
        assert!(
            <Decimal as FromPrimitive>::from_f64(x)
                .unwrap()
                .total_cmp(&exact)
                .is_eq()
        );
        if !x.is_finite() {
            continue;
        }
        macro_rules! ieee {
            ($($t:ident),+) => {
                $(
                    let y = <$t as FromPrimitive>::from_f64(x).unwrap();
                    let (z, _) = $t::round_from(&exact, HalfEven);
                    assert_eq!($t::from_f64(x).is_exact(), Decimal::from(z) == exact, "{x:e}");
                    assert!(y.total_cmp(&z).is_eq(), "{x:e} {y} {z}");
                    assert_eq!(ToPrimitive::to_f64(&y), Some(Decimal::from(y).to_f64().value()));
                )+
            };
        }
        ieee!(Bid32, Dpd64, Bid128, Dpd256);
        macro_rules! fixed {
            ($($t:ty),+) => {
                $(
                    let y = <$t as FromPrimitive>::from_f64(x);
                    assert_eq!(y, <$t>::round_from(&exact, HalfEven).ok(), "{x:e}");
                    if let Some(y) = y {
                        let preserved = Decimal::from(y) == exact && y.is_sign_negative() == x.is_sign_negative();
                        assert_eq!(<$t>::from_f64(x).unwrap().is_exact(), preserved, "{x:e}");
                        assert_eq!(ToPrimitive::to_f64(&y), Some(Decimal::from(y).to_f64().value()));
                        assert_eq!(y.to_i128(), ToPrimitive::to_i128(&Decimal::from(y)));
                    }
                )+
            };
        }
        fixed!(Fixed64<6>, Fixed256<40>, Numeric<38, 10>, Scaled256, Compact64, DotNetDecimal);
    }
}

#[cfg(feature = "alloc")]
#[test]
fn binary_floats() {
    use numkit::binary::Float;

    let x = Float::from_f64(-1.75).unwrap();
    assert_eq!(x.to_i64(), Some(-1));
    assert_eq!(x.to_u64(), None);
    assert_eq!(ToPrimitive::to_f64(&x), Some(-1.75));
    assert_eq!(x.signum(), -Float::ONE);
    assert_eq!(
        num_traits::MulAdd::mul_add(x, Float::from(2), Float::ONE),
        Float::from(-2.5)
    );
    assert_eq!(
        Float::from_u128(u128::MAX).unwrap().to_u128(),
        Some(u128::MAX)
    );
}

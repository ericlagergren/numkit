//! Signed rounding directions for decimal inputs at both binary widths.

use core::cmp::Ordering::{self, Equal, Greater, Less};

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128,
    Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, Rounding, Scaled96, Scaled128,
    Scaled256,
};

#[test]
fn decimal_formats() {
    const TIE: (f32, Option<Ordering>) =
        Fixed64::<0>::from_raw((1 << 24) + 1).to_f32_round(Rounding::HalfCeiling);
    const NEG: (f64, Option<Ordering>) = Fixed64::<1>::from_raw(-1).to_f64_round(Rounding::Ceiling);
    assert_eq!(TIE, (16_777_218.0, Some(Greater)));
    assert_eq!(NEG, ((-0.1f64).next_up(), Some(Greater)));

    macro_rules! formats {
        ($($ty:ty),+) => {$(
            let x = "-0.1".parse::<$ty>().unwrap();
            assert_eq!(x.to_f32_round(Rounding::Floor), (-0.1, Some(Less)));
            assert_eq!(x.to_f64_round(Rounding::Ceiling), NEG);
            let y = "0.125".parse::<$ty>().unwrap();
            assert_eq!(y.to_f64_round(Rounding::Up), (0.125, Some(Equal)));
        )+};
    }
    formats!(Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
        Fixed32<3>, Fixed64<3>, Fixed96<3>, Fixed128<3>, Fixed256<3>, Numeric<10, 3>,
        Scaled96, Scaled128, Scaled256, Compact64, DotNetDecimal);
    #[cfg(feature = "apd")]
    formats!(numkit::Decimal);
}

#[test]
fn signed_boundaries() {
    let nan = (-Dpd256::SNAN).to_f64_round(Rounding::Floor);
    assert!(nan.0.is_nan() && nan.0.is_sign_negative() && nan.1.is_none());
    assert_eq!(
        Bid64::NEG_INFINITY.to_f32_round(Rounding::Ceiling),
        (f32::NEG_INFINITY, Some(Equal))
    );
    let (zero, order) = (-Bid32::ZERO).to_f32_round(Rounding::Floor);
    assert_eq!((zero.to_bits(), order), ((-0.0f32).to_bits(), Some(Equal)));
    let tiny = Scaled256::from_i128(-1, i32::MAX);
    let (zero, order) = tiny.to_f64_round(Rounding::Ceiling);
    assert_eq!(
        (zero.to_bits(), order),
        ((-0.0f64).to_bits(), Some(Greater))
    );
    assert_eq!(
        tiny.to_f64_round(Rounding::Floor),
        (-f64::from_bits(1), Some(Less))
    );
    let large = Scaled128::new(-1, i32::MIN);
    assert_eq!(
        large.to_f32_round(Rounding::Down),
        (-f32::MAX, Some(Greater))
    );
    assert_eq!(
        large.to_f64_round(Rounding::Floor),
        (f64::NEG_INFINITY, Some(Less))
    );
    assert_eq!(
        Bid256::MAX.to_f64_round(Rounding::ZeroFiveUp),
        (f64::MAX, Some(Less))
    );
    let x: Bid128 = "1.00000017881393432617187499".parse().unwrap();
    assert_eq!(
        x.to_f32_round(Rounding::HalfEven),
        (1.000_000_1, Some(Less))
    );
    assert_eq!(x.to_f64().value() as f32, 1.000_000_2);
}

#[cfg(all(feature = "apd", feature = "apr"))]
#[test]
fn arbitrary_coefficients() {
    use numkit::Decimal;
    let huge = Decimal::new(1, i32::MIN);
    assert_eq!(huge.to_f64_round(Rounding::Floor), (f64::MAX, Some(Less)));
    assert_eq!(Decimal::NAN.to_f32_round(Rounding::Floor).1, None);
    assert_eq!(
        Decimal::INFINITY.to_f64_round(Rounding::Down),
        (f64::INFINITY, Some(Equal))
    );
    // Above a binary32 midpoint by just one digit after a long zero tail.
    let long = format!("1.000000059604644775390625{}1", "0".repeat(1500));
    let x = long.parse::<Decimal>().unwrap();
    assert_eq!(
        x.to_f32_round(Rounding::HalfEven),
        (1.0f32.next_up(), Some(Greater))
    );
    for digits in [
        "1".to_owned(),
        u128::MAX.to_string(),
        "123456789".repeat(8),
        "987654321".repeat(150),
    ] {
        for adjusted in [
            -400, -324, -323, -308, -150, -46, -45, -31, 0, 31, 32, 38, 39, 308, 309,
        ] {
            for sign in ["", "-"] {
                let exp = adjusted - digits.len() as i32 + 1;
                let x: Decimal = format!("{sign}{digits}e{exp}").parse().unwrap();
                let r = x.to_rational().unwrap();
                for mode in [
                    Rounding::Up,
                    Rounding::Down,
                    Rounding::Floor,
                    Rounding::Ceiling,
                    Rounding::HalfEven,
                    Rounding::HalfUp,
                    Rounding::HalfDown,
                    Rounding::HalfCeiling,
                    Rounding::HalfFloor,
                    Rounding::ZeroFiveUp,
                ] {
                    let (a, b) = x.to_f32_round(mode);
                    let (c, d) = r.to_f32_round(mode);
                    assert_eq!((a.to_bits(), b), (c.to_bits(), Some(d)));
                    let (a, b) = x.to_f64_round(mode);
                    let (c, d) = r.to_f64_round(mode);
                    assert_eq!((a.to_bits(), b), (c.to_bits(), Some(d)));
                }
            }
        }
    }
}

#[test]
fn mpfr_vectors() {
    fn check(input: &str, bits: u64, order: Option<Ordering>, expected: &str) {
        let (relation, hex) = expected.split_at(1);
        let want = match relation {
            "<" => Less,
            ">" => Greater,
            "=" => Equal,
            _ => panic!("invalid reference"),
        };
        assert_eq!(
            (bits, order),
            (u64::from_str_radix(hex, 16).unwrap(), Some(want)),
            "{input}"
        );
    }
    for line in include_str!("decimal_binary.txt").lines() {
        let mut fields = line.split_whitespace();
        let input = fields.next().unwrap();
        // Longer coefficients are tested only by the arbitrary-precision path.
        let bounded = (input.split('e').next().unwrap().len() <= 70)
            .then(|| input.parse::<Bid256>().unwrap());
        #[cfg(feature = "apd")]
        let decimal = input.parse::<numkit::Decimal>().unwrap();
        for mode in [
            Rounding::HalfEven,
            Rounding::Down,
            Rounding::Ceiling,
            Rounding::Floor,
            Rounding::Up,
        ] {
            let expected32 = fields.next().unwrap();
            let expected64 = fields.next().unwrap();
            macro_rules! verify {
                ($x:expr) => {{
                    let (a, b) = $x.to_f32_round(mode);
                    check(input, u64::from(a.to_bits()), b, expected32);
                    let (a, b) = $x.to_f64_round(mode);
                    check(input, a.to_bits(), b, expected64);
                }};
            }
            if let Some(x) = bounded {
                verify!(x);
            }
            #[cfg(feature = "apd")]
            verify!(decimal);
        }
        assert!(fields.next().is_none());
    }
}

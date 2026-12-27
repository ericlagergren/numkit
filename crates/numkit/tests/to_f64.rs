//! Binary conversions round once and report exactness independently of scale.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64,
    Conversion::{self, Exact, Inexact},
    DecimalConvert, DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96,
    Fixed128, Fixed256, Numeric, Rational32, Rational64, Rational128, Rational256, Scaled96,
    Scaled128, Scaled256,
};

#[test]
fn decimal_formats() {
    fn check(x: &impl DecimalConvert) {
        assert_eq!(x.to_f32(), Exact(-0.125));
        assert_eq!(x.to_f64(), Exact(-0.125));
    }
    macro_rules! formats {
        ($($t:ty),+) => {$(
            let x = "-0.125".parse::<$t>().unwrap();
            check(&x);
            assert_eq!(x.to_f32(), Exact(-0.125));
            assert_eq!("0.1".parse::<$t>().unwrap().to_f32(), Inexact(0.1));
            assert_eq!(x.to_f64(), Exact(-0.125));
            assert_eq!("0.1".parse::<$t>().unwrap().to_f64(), Inexact(0.1));
        )+};
    }
    formats!(Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
        Fixed32<3>, Fixed64<3>, Fixed96<3>, Fixed128<3>, Fixed256<3>, Numeric<10, 3>,
        Scaled96, Scaled128, Scaled256, Compact64, DotNetDecimal);
    #[cfg(feature = "alloc")]
    formats!(numkit::Decimal);
}

#[test]
fn sign_and_range() {
    for result in [
        (-Bid32::ZERO).to_f64(),
        DotNetDecimal::new(true, 0, 28).unwrap().to_f64(),
    ] {
        assert!(result.is_exact());
        assert_eq!(result.value().to_bits(), (-0.0f64).to_bits());
    }
    let nan = (-Dpd256::SNAN).to_f64();
    assert!(matches!(nan, Inexact(n) if n.is_nan() && n.is_sign_negative()));
    assert_eq!(Dpd64::NEG_INFINITY.to_f64(), Exact(f64::NEG_INFINITY));
    assert_eq!(Bid256::MAX.to_f64(), Inexact(f64::INFINITY));
    assert_eq!(
        Scaled128::new(-1, i32::MIN).to_f64(),
        Inexact(f64::NEG_INFINITY)
    );
    let tiny = Scaled256::from_i128(-1, i32::MAX).to_f64();
    assert_eq!(tiny.value().to_bits(), (-0.0f64).to_bits());
    assert!(!tiny.is_exact());
}

#[test]
fn binary32_rounding() {
    const TIE: Conversion<f32> = Fixed64::<0>::from_raw((1 << 24) + 1).to_f32();
    assert_eq!(TIE, Inexact(16_777_216.0));
    assert_eq!(
        Fixed64::<0>::from_raw((1 << 24) + 3).to_f32(),
        Inexact(16_777_220.0)
    );

    // Going through binary64 would turn this value into an exact midpoint.
    let x: Bid128 = "1.00000017881393432617187499".parse().unwrap();
    assert_eq!(x.to_f32(), Inexact(1.000_000_1));
    assert_eq!(x.to_f64().value() as f32, 1.000_000_2);

    let zero = (-Bid32::ZERO).to_f32();
    assert!(zero.is_exact());
    assert_eq!(zero.value().to_bits(), (-0.0f32).to_bits());
    assert!(matches!((-Dpd256::SNAN).to_f32(), Inexact(n) if n.is_nan() && n.is_sign_negative()));
    assert_eq!(Dpd64::NEG_INFINITY.to_f32(), Exact(f32::NEG_INFINITY));
    assert_eq!(Bid64::MAX.to_f32(), Inexact(f32::INFINITY));
    let tiny = Scaled256::from_i128(-1, i32::MAX).to_f32();
    assert!(!tiny.is_exact());
    assert_eq!(tiny.value().to_bits(), (-0.0f32).to_bits());
}

#[test]
fn halfway_and_carry() {
    const TIE: Conversion<f64> = Fixed64::<0>::from_raw((1 << 53) + 1).to_f64();
    assert_eq!(TIE, Inexact((1u64 << 53) as f64));
    assert_eq!(
        Fixed64::<0>::from_raw((1 << 53) + 3).to_f64(),
        Inexact(((1u64 << 53) + 4) as f64)
    );
    for (s, want) in [
        (
            "1.00000000000000011102230246251565404236316680908203125",
            1.0,
        ),
        (
            "1.000000000000000111022302462515654042363166809082031251",
            1.0f64.next_up(),
        ),
        (
            "1.99999999999999988897769753748434595763683319091796875",
            2.0,
        ),
        ("1.7976931348623158e308", f64::MAX),
        ("1.7976931348623159e308", f64::INFINITY),
        ("2.4703282292062327e-324", 0.0),
        ("2.4703282292062328e-324", f64::from_bits(1)),
        ("2.2250738585072013e-308", f64::MIN_POSITIVE),
    ] {
        assert_eq!(s.parse::<Bid256>().unwrap().to_f64(), Inexact(want), "{s}");
        #[cfg(feature = "alloc")]
        assert_eq!(
            s.parse::<numkit::Decimal>().unwrap().to_f64(),
            Inexact(want),
            "{s}"
        );
    }
}

#[test]
fn native_scale_boundaries() {
    const TINY: Conversion<f64> = Fixed64::<30>::from_raw(1).to_f64();
    assert_eq!(TINY, Inexact(1e-30));

    // (2^53 + 1) × 2^-k is halfway between adjacent binary64
    // values. One coefficient unit on either side must break the tie.
    for k in [22, 23, 27, 28, 30, 31, 32] {
        let five = 5u128.pow(k);
        let scale = k as i32;
        let step = 2f64.powi(-scale);
        let at = |n: u128| Scaled256::new([n as u64, (n >> 64) as u64, 0, 0], scale).to_f64();
        assert_eq!(at(five), Exact(step));
        for offset in [1, 3] {
            let odd = (1u128 << 53) + offset;
            let mid = odd * five;
            let lo = (odd - 1) as f64 * step;
            let hi = (odd + 1) as f64 * step;
            assert_eq!(at(mid - 1), Inexact(lo));
            assert_eq!(at(mid), Inexact(if offset == 1 { lo } else { hi }));
            assert_eq!(at(mid + 1), Inexact(hi));
        }
    }
}

#[test]
fn compare_with_standard_parser() {
    // Exercise both native and wide scaling across the entire output range.
    let mut state = 0xa716_0c58_4912_3357u64;
    let mut word = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    for scale in -309..=401 {
        for x in [
            Scaled256::from_i128(word() as i64 as i128, scale),
            Scaled256::new([word(), word(), word(), word()], scale),
        ] {
            let s = format!("{x:e}");
            let want: f64 = s.parse().unwrap();
            assert_eq!(x.to_f64().value().to_bits(), want.to_bits(), "{s}");
            #[cfg(feature = "alloc")]
            let d = s.parse::<numkit::Decimal>().unwrap();
            #[cfg(feature = "alloc")]
            {
                let expected = if numkit::Decimal::from(want) == d {
                    Exact(want)
                } else {
                    Inexact(want)
                };
                assert_eq!(x.to_f64(), expected, "{s}");
                assert_eq!(d.to_f64(), expected, "{s}");
            }
            let want: f32 = s.parse().unwrap();
            assert_eq!(x.to_f32().value().to_bits(), want.to_bits(), "{s}");
            #[cfg(feature = "alloc")]
            {
                let expected = if numkit::Decimal::from(want) == d {
                    Exact(want)
                } else {
                    Inexact(want)
                };
                assert_eq!(x.to_f32(), expected, "{s}");
                assert_eq!(d.to_f32(), expected, "{s}");
            }
        }
    }
}

#[test]
fn ratios() {
    const ONE: Conversion<f32> = Rational32::ONE.to_f32();
    assert_eq!(ONE, Exact(1.0));
    assert_eq!(
        Rational64::new(-1, 3).unwrap().to_f32(),
        Inexact(-1.0 / 3.0)
    );
    assert_eq!(
        Rational128::new(3, 1 << 100).unwrap().to_f32(),
        Exact(3.0 * 2.0f32.powi(-100))
    );
    for (numerator, want) in [
        (1, Inexact(0.0)),
        (2, Exact(f32::from_bits(1))),
        (3, Inexact(f32::from_bits(2))),
    ] {
        let x = Rational256::new(Fixed256::from_i128(numerator), [0, 0, 1 << 22, 0]).unwrap();
        assert_eq!(x.to_f32(), want);
    }
    const ZERO: Conversion<f64> = Rational32::ZERO.to_f64();
    assert_eq!(ZERO, Exact(0.0));
    assert_eq!(
        Rational64::new(-1, 3).unwrap().to_f64(),
        Inexact(-1.0 / 3.0)
    );
    assert_eq!(
        Rational128::new(3, 1 << 100).unwrap().to_f64(),
        Exact(3.0 / (1u128 << 100) as f64)
    );
    let r = Rational256::new(Fixed256::from_i128(1), [1, 0, 0, 1]).unwrap();
    assert_eq!(r.to_f64(), Inexact(2.0f64.powi(-192)));
}

#[cfg(feature = "alloc")]
mod arbitrary {
    use numkit::{
        BigInt, BigUint,
        Conversion::{Exact, Inexact},
        Decimal, DecimalUint, QuadraticSurd, Rational,
    };

    #[test]
    fn binary32_limits() {
        for exponent in 0..255 {
            let x = f32::from_bits((exponent << 23) | 0x805a_12c7);
            assert_eq!(Decimal::from(x).to_f32(), Exact(x));
        }
        let half = BigUint::from(5u8).pow(150);
        let tie = Decimal::from_parts(false, half.clone(), -150).unwrap();
        assert_eq!(tie.to_f32(), Inexact(0.0));
        let above =
            Decimal::from_parts(false, half * BigUint::from(10u8).pow(1000) + 1u8, -1150).unwrap();
        assert_eq!(above.to_f32(), Inexact(f32::from_bits(1)));

        let max =
            DecimalUint::from((BigUint::from(1u8) << 128usize) - (BigUint::from(1u8) << 104usize));
        assert_eq!(max.to_f32(), Exact(f32::MAX));
        let midpoint = max.add(&DecimalUint::from(BigUint::from(1u8) << 103usize));
        assert_eq!(midpoint.to_f32(), Inexact(f32::INFINITY));
        assert_eq!(
            midpoint.checked_sub(&DecimalUint::new(1)).unwrap().to_f32(),
            Inexact(f32::MAX)
        );
    }

    #[test]
    fn exact_round_trips() {
        for exponent in 0..2047 {
            let bits = (exponent << 52) | 0x800a_12c7_a5d8_c04f;
            let x = f64::from_bits(bits);
            assert_eq!(Decimal::from(x).to_f64(), Exact(x));
        }
        let n = DecimalUint::from(BigUint::from(1u8) << 700usize);
        assert_eq!(n.to_f64(), Exact(2.0f64.powi(700)));
        assert_eq!(
            n.add(&DecimalUint::new(1)).to_f64(),
            Inexact(2.0f64.powi(700))
        );
    }

    #[test]
    fn decimal_at_binary_limb_boundaries() {
        for bits in [128, 192, 255, 256] {
            let power = BigUint::from(1u8) << bits as usize;
            for n in [&power - 1u8, power.clone(), &power + 1u8] {
                for exp in [-401, -400, -123, -122, -55, -27, 0, 27, 230, 231, 232] {
                    let d = Decimal::from_parts(true, n.clone(), exp).unwrap();
                    let text = format!("-{n}e{exp}");
                    let f = d.to_f64();
                    let g = d.to_f32();
                    assert_eq!(f.value().to_bits(), text.parse::<f64>().unwrap().to_bits());
                    assert_eq!(g.value().to_bits(), text.parse::<f32>().unwrap().to_bits());
                    assert_eq!(f.is_exact(), Decimal::from(f.value()) == d);
                    assert_eq!(g.is_exact(), Decimal::from(g.value()) == d);
                }
            }
        }
    }

    #[test]
    fn distant_tails_at_local_midpoints() {
        // Start at 2^e or halfway to the next float. Perturb by a
        // single decimal unit far below the last binary digit.
        for precision in [24, 53] {
            for e in [-130, -40, -25, -24, -23, -1, 0, 1, 23, 52, 53, 80, 128] {
                let scale = 250;
                let unit = BigUint::from(10u8).pow(scale);
                // Build the exact midpoint in units of 10^-250.
                let half = if e > precision {
                    &unit << (e - precision) as usize
                } else {
                    &unit >> (precision - e) as usize
                };
                for offset in [0u8, 1, 3] {
                    let center = (&half << precision as usize) + &half * offset;
                    for value in [&center - 1u8, center.clone(), &center + 1u8] {
                        let text = format!("{value}e-{scale}");
                        let d = text.parse::<Decimal>().unwrap();
                        let f = d.to_f64();
                        let g = d.to_f32();
                        assert_eq!(f.value(), text.parse::<f64>().unwrap());
                        assert_eq!(g.value(), text.parse::<f32>().unwrap());
                        assert_eq!(f.is_exact(), Decimal::from(f.value()) == d);
                        assert_eq!(g.is_exact(), Decimal::from(g.value()) == d);
                    }
                }
            }
        }
    }

    #[test]
    fn extreme_exponents_and_distant_tails() {
        let parse = |s: &str| s.parse::<Decimal>().unwrap().to_f64();
        assert_eq!(parse("-1e999999999999999999"), Inexact(f64::NEG_INFINITY));
        assert_eq!(parse("1e-999999999999999999"), Inexact(0.0));
        assert_eq!(
            parse("-0e999999999999999999").value().to_bits(),
            (-0.0f64).to_bits()
        );
        let zeros = "0".repeat(10000);
        assert_eq!(parse(&format!("1.{zeros}")), Exact(1.0));
        assert_eq!(parse(&format!("1.{zeros}1")), Inexact(1.0));

        // 2^-1075 is exactly halfway between zero and the least subnormal.
        let half = BigUint::from(5u8).pow(1075);
        assert_eq!(parse(&format!("{half}e-1075")), Inexact(0.0));
        assert_eq!(
            parse(&format!("{half}{zeros}1e-11076")),
            Inexact(f64::from_bits(1))
        );
    }

    #[test]
    fn overflow_midpoint() {
        // The next power of two after MAX is 2^1024. At the midpoint
        // the upper significand is even, giving an infinite result.
        let one = BigUint::from(1u8);
        let midpoint = (&one << 1024usize) - (&one << 970usize);
        for (n, want) in [(&midpoint - 1u8, f64::MAX), (midpoint, f64::INFINITY)] {
            let d = Decimal::from(n.clone());
            let r = Rational::from_ratio(n.into(), one.clone()).unwrap();
            assert_eq!(d.to_f64(), Inexact(want));
            assert_eq!(r.to_f64(), Inexact(want));
        }
    }

    #[test]
    fn unbounded_ratios_and_radicals() {
        let one = BigUint::from(1u8);
        let huge = &one << 4096usize;
        let r = Rational::from_ratio(BigInt::from(&huge + 1u8), huge).unwrap();
        assert_eq!(r.to_f32(), Inexact(1.0));
        assert_eq!(r.to_f64(), Inexact(1.0));
        let tiny = Rational::from_ratio((-1).into(), &one << 1075usize).unwrap();
        assert_eq!(tiny.to_f64().value().to_bits(), (-0.0f64).to_bits());
        assert!(!tiny.to_f64().is_exact());
        let unit = Rational::from_ratio(1.into(), &one << 1074usize).unwrap();
        assert_eq!(unit.to_f64(), Exact(f64::from_bits(1)));
        assert_eq!(QuadraticSurd::from(unit).to_f64(), Exact(f64::from_bits(1)));
        let root = QuadraticSurd::sqrt(Rational::from_integer(2)).unwrap();
        assert_eq!(QuadraticSurd::from(Rational::ONE).to_f32(), Exact(1.0));
        assert_eq!(root.to_f32(), Inexact(core::f32::consts::SQRT_2));
        assert_eq!(root.to_f64(), Inexact(core::f64::consts::SQRT_2));
        // Cancellation must happen before either term is rounded.
        let scale = Rational::from_integer(1 << 100);
        let q = &scale * &scale + Rational::ONE;
        let diff = QuadraticSurd::new(scale, -Rational::ONE, q).unwrap();
        assert_eq!(diff.to_f32(), Inexact(-2.0f32.powi(-101)));
        assert_eq!(diff.to_f64(), Inexact(-2.0f64.powi(-101)));
        assert_eq!((-diff).to_f64(), Inexact(2.0f64.powi(-101)));
    }
}

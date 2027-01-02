//! Single-rounding geometric and harmonic means on BID and DPD words.

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;
const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Up,
    Rounding::Down,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

macro_rules! words {
    ($check:ident) => {
        $check!(Bid32, DECIMAL32);
        $check!(Dpd32, DECIMAL32);
        $check!(Bid64, DECIMAL64);
        $check!(Dpd64, DECIMAL64);
        $check!(Bid96, DECIMAL96);
        $check!(Dpd96, DECIMAL96);
        $check!(Bid128, DECIMAL128);
        $check!(Dpd128, DECIMAL128);
        $check!(Bid256, DECIMAL256);
        $check!(Dpd256, DECIMAL256);
    };
}

#[test]
fn const_extremes_and_preferred_exponents() -> Test {
    macro_rules! check {
        ($t:ty, $cx:ident) => {{
            const MAX: $t = <$t>::MAX;
            const TINY: $t = <$t>::MIN_POSITIVE_SUBNORMAL;
            const G: ($t, Status) = MAX.geometric_mean_round(MAX, Rounding::Floor);
            const H: ($t, Status) = MAX.harmonic_mean_round(MAX, Rounding::Ceiling);
            const SMALL: ($t, Status) = TINY.harmonic_mean_round(MAX, Rounding::Floor);
            assert_eq!(G, (MAX, Status::EMPTY));
            assert_eq!(H, (MAX, Status::EMPTY));
            assert_eq!(
                SMALL,
                (
                    TINY,
                    Status::UNDERFLOW | Status::SUBNORMAL | Status::INEXACT | Status::ROUNDED
                )
            );
            let (x, y): ($t, $t) = ("2.00".parse()?, "8.0".parse()?);
            assert_eq!(x.geometric_mean(y).to_string(), "4.00");
            assert_eq!(x.harmonic_mean(y).to_string(), "3.2");
            for mode in MODES {
                assert_eq!(
                    TINY.geometric_mean_round(TINY, mode),
                    (TINY, Status::SUBNORMAL)
                );
                assert_eq!(
                    TINY.harmonic_mean_round(TINY, mode),
                    (TINY, Status::SUBNORMAL)
                );
            }
        }};
    }
    words!(check);
    let (z, flags) = "4000000"
        .parse::<Bid32>()?
        .geometric_mean_round("2500000E1".parse()?, Rounding::HalfEven);
    assert_eq!(z.to_bits(), "1000000E1".parse::<Bid32>()?.to_bits());
    assert_eq!(flags, Status::ROUNDED);
    Ok(())
}

#[test]
fn exceptions_and_sign_of_zero() -> Test {
    macro_rules! check {
        ($t:ty, $cx:ident) => {{
            let neg: $t = "-0.00".parse()?;
            let q: $t = "NaN7".parse()?;
            let s: $t = "-sNaN5".parse()?;
            let invalid = Status::INVALID_OPERATION;
            for (x, y, expected, flags) in [
                (neg, neg, "0", Status::EMPTY),
                (<$t>::ONE, neg, "0", Status::EMPTY),
                (-<$t>::ONE, neg, "NaN", invalid),
                (neg, <$t>::INFINITY, "NaN", invalid),
                (<$t>::NEG_INFINITY, <$t>::ONE, "NaN", invalid),
                (q, -<$t>::ONE, "NaN7", Status::EMPTY),
                (<$t>::INFINITY, q, "NaN7", Status::EMPTY),
                (q, s, "-NaN5", invalid),
            ] {
                for (z, status) in [
                    x.geometric_mean_round(y, Rounding::Down),
                    x.harmonic_mean_round(y, Rounding::Down),
                ] {
                    assert_eq!(z.to_string(), expected);
                    assert_eq!(status, flags);
                }
            }
        }};
    }
    words!(check);
    Ok(())
}

#[test]
fn exact_midpoint_comparisons() -> Test {
    // Compare the exact answer with n + 1/2 using only integer arithmetic.
    // For G use 4xy against (2n+1)^2, for H use 4xy against (2n+1)(x+y).
    for x in 1_001_000_i64..1_001_040 {
        for (y, n, geometric) in [
            (x + 1, x, true),
            (x + 2002, x + 1000, true),
            (3 * x - 1, 3 * x / 2, false),
            (3 * x, 3 * x / 2, false),
            (3 * x + 1, 3 * x / 2, false),
        ] {
            if !geometric && x % 2 == 0 {
                continue;
            }
            let twice = 2 * n + 1;
            let delta = 4 * x * y - twice * if geometric { twice } else { x + y };
            let a = x.to_string().parse::<Bid32>()?;
            let b = y.to_string().parse::<Bid32>()?;
            for mode in MODES {
                let up = match mode {
                    Rounding::HalfEven => delta > 0 || (delta == 0 && n % 2 != 0),
                    Rounding::HalfUp | Rounding::HalfCeiling => delta >= 0,
                    Rounding::HalfDown | Rounding::HalfFloor => delta > 0,
                    Rounding::Floor | Rounding::Down => false,
                    Rounding::Ceiling | Rounding::Up => true,
                    Rounding::ZeroFiveUp => n % 5 == 0,
                };
                let actual = if geometric {
                    a.geometric_mean_round(b, mode)
                } else {
                    a.harmonic_mean_round(b, mode)
                };
                let want = (n + i64::from(up)).to_string().parse()?;
                assert_eq!(
                    actual,
                    (want, Status::INEXACT | Status::ROUNDED),
                    "{x} {y} {mode:?}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn strict_predecessor_across_a_decade() -> Test {
    let high = Dpd32::MAX;
    let flags = Status::INEXACT | Status::ROUNDED;
    for (x, down, up) in [
        ("5", "9.999999", "10.00000"),
        ("0.5000000", "0.9999999", "1.000000"),
        ("0.125", "0.2499999", "0.2500000"),
    ] {
        let a = x.parse::<Dpd32>()?;
        for mode in MODES {
            let expected = match mode {
                Rounding::Down | Rounding::Floor | Rounding::ZeroFiveUp => down,
                _ => up,
            };
            let (z, status) = high.harmonic_mean_round(a, mode);
            assert_eq!(
                z.to_bits(),
                expected.parse::<Dpd32>()?.to_bits(),
                "{x} {mode:?}"
            );
            assert_eq!(status, flags);
        }
    }
    Ok(())
}

#[cfg(feature = "apd")]
#[test]
fn decimal_values_quantum_and_status() -> Test {
    use numkit::Context;
    macro_rules! check {
        ($t:ty,$cx:ident) => {{
            let p = <$t>::DIGITS;
            let min = <$t>::MIN_POSITIVE;
            let tiny = <$t>::MIN_POSITIVE_SUBNORMAL;
            let high = <$t>::MAX;
            let full = "9".repeat(p);
            let mut pairs = vec![
                (high, tiny),
                (high, high.next_down()),
                (tiny, tiny.next_up()),
                (min, min.next_down()),
                (min.next_down(), high),
                ("2.00".parse()?, "8.0".parse()?),
                ("4000000".parse()?, "2500000E1".parse()?),
                ("2E-15".parse()?, "30".parse()?),
                ("1.00".parse()?, "1.00000".parse()?),
            ];
            for gap in [0, 1, p - 5, p - 4, p, p + 1, p + 2, p + 3] {
                pairs.push((full.parse()?, format!("{full}E{gap}").parse()?));
            }
            for (a, b) in pairs {
                for mode in MODES {
                    let mut cx = Context::$cx.with_rounding(mode);
                    let compare = |(z, flags): ($t, Status), expected, status| {
                        assert!(
                            z.to_decimal().total_cmp(&expected).is_eq(),
                            "{a}, {b}, {mode:?}: {z} vs {expected}"
                        );
                        assert_eq!(flags, status, "{a}, {b}, {mode:?}: {z}");
                    };
                    compare(
                        a.geometric_mean_round(b, mode),
                        cx.geometric_mean(&a, &b),
                        cx.clear_status(),
                    );
                    compare(
                        b.harmonic_mean_round(a, mode),
                        cx.harmonic_mean(&a, &b),
                        cx.clear_status(),
                    );
                }
            }
        }};
    }
    words!(check);
    Ok(())
}

#[cfg(all(feature = "apd", feature = "apr"))]
#[test]
fn wide_aligned_divisors_against_exact_fractions() -> Test {
    use numkit::Context;
    // A 70-digit coefficient at both ends of the alignment. Gaps 65 and
    // 66 straddle the 135-digit threshold for reducing the block length.
    let a = format!("{}3", "9".repeat(69)).parse::<Bid256>()?;
    for gap in 62..=74 {
        let b = format!("{}7E{gap}", "8".repeat(69)).parse::<Bid256>()?;
        let (x, y) = (a.to_decimal().to_rational()?, b.to_decimal().to_rational()?);
        let product = &x * &y;
        let h = (&product + &product).checked_div(&(&x + &y))?;
        for mode in MODES {
            let mut cx = Context::DECIMAL256.with_rounding(mode);
            let expected = h.to_decimal(&mut cx);
            let (z, flags) = a.harmonic_mean_round(b, mode);
            assert_eq!(z.to_decimal(), expected, "{gap} {mode:?}");
            assert_eq!(flags, Status::INEXACT | Status::ROUNDED);
        }
        let l = a.geometric_mean_round(b, Rounding::Floor).0;
        let u = b.geometric_mean_round(a, Rounding::Ceiling).0;
        assert_eq!(l.next_up(), u);
        let (l, u) = (l.to_decimal().to_rational()?, u.to_decimal().to_rational()?);
        assert!(&l * &l < product && &u * &u > product);
    }
    Ok(())
}

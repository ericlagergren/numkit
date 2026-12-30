//! In-place Hyndman–Fan quantiles against sorted exact fractions.
use core::{fmt::Debug, str::FromStr};

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, DotNetDecimal, Dpd32, Dpd64,
    Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, InterchangeContext, Math,
    Numeric, QuantileMethod, Rational128, Rounding, Scaled96, Scaled128, Scaled256, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;

const METHODS: [QuantileMethod; 9] = [
    QuantileMethod::Type1,
    QuantileMethod::Type2,
    QuantileMethod::Type3,
    QuantileMethod::Type4,
    QuantileMethod::Type5,
    QuantileMethod::Type6,
    QuantileMethod::Type7,
    QuantileMethod::Type8,
    QuantileMethod::Type9,
];

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Down,
    Rounding::Up,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

fn check<T: Math + Debug + FromStr<Err: std::error::Error + 'static>>() -> Test {
    let mut xs = ["4".parse::<T>()?, "-2".parse()?, "6".parse()?, "0".parse()?];
    assert_eq!(T::try_median_exact(&mut xs)?, "2".parse()?);
    assert_eq!(T::try_quantile_exact(&mut xs, 1, 4)?, "-0.50".parse()?);
    assert_eq!(T::try_quantile(&mut xs, 1, 3)?, "0".parse()?);
    let mut thirds = ["0".parse::<T>()?, "1".parse()?];
    let (_, flags) = T::try_quantile_round(&mut thirds, 1, 3, Rounding::Up)?;
    assert!(flags.contains(Status::INEXACT | Status::ROUNDED));
    assert_eq!(
        T::try_quantile_exact(&mut thirds, 1, 3),
        Err(ConversionError::Inexact)
    );
    let mut xs = ["144".parse()?, "48".parse()?, "0".parse()?, "96".parse()?];
    let mut rows = [("48".parse()?, 1), ("0".parse()?, 1), ("96".parse()?, 2)];
    for (method, expected) in METHODS
        .into_iter()
        .zip(["0", "24", "0", "0", "24", "12", "36", "20", "21"])
    {
        assert_eq!(
            T::try_quantile_with_exact(&mut xs, 1, 4, method)?,
            expected.parse()?,
            "{method:?}"
        );
        // Every convention here selects or interpolates in the first pair.
        assert_eq!(
            T::try_weighted_quantile_exact(&mut rows, 1, 4, method)?,
            expected.parse()?,
            "{method:?}"
        );
    }
    Ok(())
}

#[test]
fn every_format() -> Test {
    check::<Fixed32<2>>()?;
    check::<Fixed64<2>>()?;
    check::<Fixed96<2>>()?;
    check::<Fixed128<2>>()?;
    check::<Fixed256<2>>()?;
    check::<Numeric<6, 2>>()?;
    check::<Scaled96>()?;
    check::<Scaled128>()?;
    check::<Scaled256>()?;
    check::<Compact64>()?;
    check::<DotNetDecimal>()?;
    check::<Bid32>()?;
    check::<Bid64>()?;
    check::<Bid96>()?;
    check::<Bid128>()?;
    check::<Bid256>()?;
    check::<Dpd32>()?;
    check::<Dpd64>()?;
    check::<Dpd96>()?;
    check::<Dpd128>()?;
    check::<Dpd256>()?;
    #[cfg(feature = "alloc")]
    check::<numkit::Decimal>()?;
    Ok(())
}

type F = Fixed64<0>;

/// Use the original one-based definition with the full signed rational rank,
/// including rank −1/2 at probability zero for type 3. Small integer samples
/// keep this independent calculation within i128 even for u64::MAX.
fn reference(
    xs: &[i64],
    n: u64,
    d: u64,
    method: QuantileMethod,
) -> Result<Rational128, ConversionError> {
    let (n, d) = (i128::from(n), i128::from(d));
    let len = xs.len() as i128;
    let (h, divisor) = match method {
        QuantileMethod::Type1 | QuantileMethod::Type2 | QuantileMethod::Type4 => (len * n, d),
        QuantileMethod::Type3 => (2 * len * n - d, 2 * d),
        QuantileMethod::Type5 => (2 * len * n + d, 2 * d),
        QuantileMethod::Type6 => ((len + 1) * n, d),
        QuantileMethod::Type7 => ((len - 1) * n + d, d),
        QuantileMethod::Type8 => ((3 * len + 1) * n + d, 3 * d),
        QuantileMethod::Type9 => ((8 * len + 2) * n + 3 * d, 8 * d),
    };
    let (j, g) = (h.div_euclid(divisor), h.rem_euclid(divisor));
    let x = |rank: i128| i128::from(xs[(rank.clamp(1, len) - 1) as usize]);
    let (lo, hi) = (x(j), x(j + 1));
    let (num, den) = match method {
        QuantileMethod::Type1 if g == 0 => (lo, 1),
        QuantileMethod::Type2 if g == 0 => (lo + hi, 2),
        QuantileMethod::Type3 if g == 0 && j % 2 == 0 => (lo, 1),
        QuantileMethod::Type1 | QuantileMethod::Type2 | QuantileMethod::Type3 => (hi, 1),
        _ => (lo * divisor + (hi - lo) * g, divisor),
    };
    Rational128::new(num, den as u128)
}

#[test]
fn all_methods_against_sorted_ranks() -> Test {
    assert_eq!(QuantileMethod::default(), QuantileMethod::Type7);
    let sorted = [-42, -9, -9, 2, 8, 29, 64];
    let max = u64::MAX;
    for len in 1..=sorted.len() {
        let values = &sorted[..len];
        let mut xs = values
            .iter()
            .rev()
            .copied()
            .map(F::from_raw)
            .collect::<Vec<_>>();
        // Include every step and half-step, each side of 1/2, and the endpoints.
        let d = 2 * len as u64;
        for (n, d) in (0..=d).map(|n| (n, d)).chain([
            (1, max),
            (max / 2, max),
            (max / 2 + 1, max),
            (max - 1, max),
            // For type 9 with two values this needs the full 67-bit divisor.
            (max / 2, max - 2),
        ]) {
            for method in METHODS {
                let q = reference(values, n, d, method)?.widen();
                assert_eq!(
                    F::quantile_with_exact(&mut xs, n, d, method),
                    F::from_rational_exact(q)
                );
                for mode in MODES {
                    assert_eq!(
                        F::quantile_with_round(&mut xs, n, d, method, mode)?,
                        F::from_rational_round(q, mode)?,
                        "{values:?} {n}/{d} {method:?} {mode:?}"
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn large_weights_and_ties() -> Test {
    let d = u64::MAX;
    let tiny = Bid32::MIN_POSITIVE_SUBNORMAL;
    for method in [
        QuantileMethod::Type5,
        QuantileMethod::Type8,
        QuantileMethod::Type9,
    ] {
        let mut cx = InterchangeContext::default();
        let mut xs = [Bid32::ZERO, tiny];
        assert_eq!(cx.quantile_with(&mut xs, d / 2, d, method)?, Bid32::ZERO);
        assert_eq!(cx.quantile_with(&mut xs, d / 2 + 1, d, method)?, tiny);
        assert!(cx.status().contains(Status::UNDERFLOW | Status::INEXACT));
        type Z = Fixed256<0>;
        assert_eq!(
            Z::quantile_with_exact(&mut [Z::MAX; 2], d / 2, d, method)?,
            Z::MAX
        );
        assert_eq!(
            Z::quantile_with_exact(&mut [Z::MIN; 2], d / 2 + 1, d, method)?,
            Z::MIN
        );
    }
    let mut xs = [1, 2, 3, 4].map(F::from_raw);
    assert_eq!(
        F::quantile_with(&mut xs, 3, 8, QuantileMethod::Type3)?.raw(),
        2
    );
    assert_eq!(
        F::quantile_with(&mut xs, 5, 8, QuantileMethod::Type3)?.raw(),
        2
    );
    Ok(())
}

fn permutations(xs: &mut [F], start: usize, test: &impl Fn(&[F]) -> Test) -> Test {
    if xs.len() > 4 || start == xs.len() {
        return test(xs);
    }
    for i in start..xs.len() {
        xs.swap(start, i);
        permutations(xs, start + 1, test)?;
        xs.swap(start, i);
    }
    Ok(())
}

#[test]
fn python_fractions() -> Test {
    for row in include_str!("quantiles.txt").lines() {
        let fields: Vec<_> = row.split_whitespace().collect();
        let [n, d, nearest, floor, ceil, sample @ ..] = fields.as_slice() else {
            return Err("incomplete quantile vector".into());
        };
        let (n, d) = (n.parse()?, d.parse()?);
        let expected = F::from_raw(nearest.parse()?);
        let mut xs = sample
            .iter()
            .map(|x| x.parse().map(F::from_raw))
            .collect::<Result<Vec<_>, _>>()?;
        let mut sorted = xs.clone();
        sorted.sort_unstable();
        permutations(&mut xs, 0, &|input| {
            let mut xs = input.to_vec();
            assert_eq!(F::quantile(&mut xs, n, d)?, expected, "{row}");
            xs.sort_unstable();
            assert_eq!(xs, sorted);
            for (mode, want) in [(Rounding::Floor, floor), (Rounding::Ceiling, ceil)] {
                let (value, flags) = F::quantile_round(&mut xs, n, d, mode)?;
                assert_eq!(value.raw(), want.parse::<i64>()?, "{row}");
                assert_eq!(flags.contains(Status::INEXACT), floor != ceil);
            }
            let exact = if floor == ceil {
                Ok(expected)
            } else {
                Err(ConversionError::Inexact)
            };
            assert_eq!(F::quantile_exact(&mut xs, n, d), exact, "{row}");
            if (n, d) == (1, 2) {
                assert_eq!(F::median(&mut xs)?, expected);
                assert_eq!(F::median_exact(&mut xs), exact);
            }
            Ok(())
        })?;
    }
    Ok(())
}

#[test]
fn reject_before_mutation() {
    assert_eq!(Bid32::median(&mut []), Err(ConversionError::Invalid));
    for (n, d) in [(0, 0), (1, 0), (2, 1)] {
        let mut xs = [Bid32::MAX, Bid32::MIN, Bid32::ONE];
        let before = xs;
        assert_eq!(
            Bid32::quantile(&mut xs, n, d),
            Err(ConversionError::Invalid)
        );
        assert_eq!(xs, before);
    }
    for x in [Bid32::NAN, Bid32::SNAN, Bid32::INFINITY, -Bid32::INFINITY] {
        let mut xs = [Bid32::ONE, Bid32::ZERO, x];
        let before = xs.map(Bid32::to_bits);
        assert_eq!(
            Bid32::quantile(&mut xs, 0, 1),
            Err(ConversionError::NonFinite)
        );
        assert_eq!(xs.map(Bid32::to_bits), before);
    }
}

#[test]
fn order_signs_and_cohorts() -> Test {
    let minus = Dpd64::ZERO.with_sign(true);
    let mut xs = [Dpd64::ZERO, minus];
    assert!(Dpd64::quantile(&mut xs, 0, 1)?.is_sign_negative());
    assert!(!Dpd64::quantile(&mut xs, 1, 1)?.is_sign_negative());
    assert!(!Dpd64::median(&mut xs)?.is_sign_negative());
    assert!(
        Dpd64::median_round(&mut xs, Rounding::Floor)?
            .0
            .is_sign_negative()
    );
    assert!(Dpd64::median_exact(&mut [minus, minus])?.is_sign_negative());
    let scaled = "1.00".parse::<Dpd64>()?;
    let mut xs = [Dpd64::ONE, scaled, "1.0".parse()?];
    let mid = Dpd64::median(&mut xs)?;
    assert_eq!(mid.to_bits(), "1.0".parse::<Dpd64>()?.to_bits());
    assert_eq!(Dpd64::quantile(&mut xs, 0, 1)?.to_bits(), scaled.to_bits());
    Ok(())
}

#[test]
fn extremes_and_cancellation() -> Test {
    type Z = Fixed256<0>;
    let d = u64::MAX;
    assert_eq!(Z::quantile_exact(&mut [Z::MAX, Z::MAX], 1, d)?, Z::MAX);
    assert_eq!(Z::quantile_exact(&mut [Z::MIN, Z::MIN], d - 1, d)?, Z::MIN);
    assert_eq!(Z::median(&mut [Z::MAX, Z::MIN])?, Z::ZERO);
    assert_eq!(
        Z::median_round(&mut [Z::MAX, Z::MIN], Rounding::Floor)?.0,
        Z::from_i128(-1)
    );
    let a = Scaled128::new(2, i32::MIN);
    let b = Scaled128::new(1, i32::MAX);
    let (v, flags) = Scaled128::median_round(&mut [a, b], Rounding::Floor)?;
    assert_eq!(v, Scaled128::new(1, i32::MIN));
    assert!(flags.contains(Status::INEXACT));
    // MAX/2 is an exact tie. The distant negative term breaks it downward.
    let tiny = Bid32::MIN_POSITIVE_SUBNORMAL;
    assert_eq!(
        Bid32::median(&mut [Bid32::MAX, -tiny])?,
        "4.999999e96".parse()?
    );
    assert_eq!(Bid32::median(&mut [Bid32::MAX, tiny])?, "5e96".parse()?);
    Ok(())
}

#[test]
fn subnormal_half_plus_one_over_twice_the_denominator() -> Test {
    let d = u64::MAX;
    let tiny = Bid32::MIN_POSITIVE_SUBNORMAL;
    let mut xs = [Bid32::ZERO, tiny];
    let mut cx = InterchangeContext::default();
    assert_eq!(cx.quantile(&mut xs, d / 2 + 1, d)?, tiny);
    assert!(
        cx.status()
            .contains(Status::UNDERFLOW | Status::INEXACT | Status::SUBNORMAL)
    );
    assert_eq!(cx.median(&mut xs)?, Bid32::ZERO);
    assert_eq!(Bid32::quantile(&mut xs, d / 2, d)?, Bid32::ZERO);
    assert_eq!(Bid32::median_exact(&mut xs), Err(ConversionError::Inexact));
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn context_at_and_between_ranks() -> Test {
    use numkit::{Context, Decimal};
    let mut xs = ["2.501".parse::<Decimal>()?, "2.50".parse()?];
    let mut cx = Context::new(1)?;
    assert_eq!(cx.median(&mut xs)?, Decimal::from(3));
    assert!(cx.status().contains(Status::INEXACT));
    assert_eq!(cx.quantile(&mut xs, 0, 1)?, Decimal::from(2));
    assert_eq!(Decimal::median_exact(&mut xs)?, "2.5005".parse()?);
    let mut wide = [Decimal::ONE, Decimal::new(1, 10_000_001)];
    assert_eq!(cx.median(&mut wide)?, Decimal::new(5, 1));
    let sum = { Context::UNLIMITED }.add(&wide[0], &wide[1]);
    let half = { Context::UNLIMITED }.mul(&sum, &Decimal::new(5, 1));
    assert_eq!(Decimal::median_exact(&mut wide)?, half);
    assert_eq!(cx.quantile(&mut wide, 1, 1)?, Decimal::ONE);
    assert_eq!(
        cx.quantile_with(&mut xs, 1, 2, QuantileMethod::Type2)?,
        Decimal::from(3)
    );
    assert_eq!(
        cx.quantile_with(&mut xs, 1, 2, QuantileMethod::Type1)?,
        Decimal::from(2)
    );
    let mut thirds = [0, 1, 2, 3].map(Decimal::from);
    assert_eq!(
        Decimal::quantile_with_exact(&mut thirds, 1, 4, QuantileMethod::Type8),
        Err(ConversionError::Inexact)
    );
    let d = u64::MAX;
    // A one-digit context must distinguish inputs just below and above
    // the tie at 2.5 even when both probabilities round to 0.5.
    let mut xs = [Decimal::from(2), Decimal::from(3)];
    let mut cx = Context::new(1)?;
    assert_eq!(
        cx.quantile_with(&mut xs, d / 2, d, QuantileMethod::Type9)?,
        Decimal::from(2)
    );
    assert_eq!(
        cx.quantile_with(&mut xs, d / 2 + 1, d, QuantileMethod::Type9)?,
        Decimal::from(3)
    );
    assert!(cx.status().contains(Status::INEXACT));
    Ok(())
}

#[test]
fn frequencies_against_sorted_rational_ranks() -> Test {
    let max = u64::MAX;
    for counts in [
        [1, 0, 0, 0, 0, 0, 0],
        [0, 1, 0, 0, 0, 1, 0],
        [2, 0, 3, 1, 2, 1, 1],
        [1, 3, 0, 2, 1, 0, 2],
    ] {
        let mut rows = [7, -19, 0, -4, 7, 11, -9]
            .map(F::from_raw)
            .into_iter()
            .zip(counts)
            .collect::<Vec<_>>();
        let mut sorted = rows
            .iter()
            .flat_map(|(x, count)| core::iter::repeat_n(x.raw(), *count as usize))
            .collect::<Vec<_>>();
        sorted.sort_unstable();
        let mut original = rows.clone();
        let d = 2 * sorted.len() as u64;
        for (n, d) in (0..=d).map(|n| (n, d)).chain([
            (1, max),
            (max / 2, max),
            (max / 2 + 1, max),
            (max - 1, max),
        ]) {
            for method in METHODS {
                let q = reference(&sorted, n, d, method)?.widen();
                assert_eq!(
                    F::weighted_quantile_exact(&mut rows, n, d, method),
                    F::from_rational_exact(q)
                );
                for mode in MODES {
                    rows.rotate_left(1);
                    assert_eq!(
                        F::weighted_quantile_round(&mut rows, n, d, method, mode)?,
                        F::from_rational_round(q, mode)?,
                        "{rows:?} {n}/{d} {method:?} {mode:?}"
                    );
                }
            }
        }
        rows.sort_unstable();
        original.sort_unstable();
        assert_eq!(rows, original);
    }
    Ok(())
}

#[test]
fn frequency_successors_across_partitions() -> Test {
    // An unsorted slice larger than the small-sort cutoff, with a
    // concentration of weight at one end and gaps throughout the sample.
    let mut rows = (0..97)
        .map(|i| {
            let x = i * 37 % 97;
            (F::from_raw(2 * x), if x == 3 { 211 } else { x as u64 % 4 })
        })
        .collect::<Vec<_>>();
    let mut sorted = rows
        .iter()
        .flat_map(|(x, count)| core::iter::repeat_n(x.raw(), *count as usize))
        .collect::<Vec<_>>();
    sorted.sort_unstable();
    // Type 2 at n/N averages adjacent ranks n and n + 1.
    for (i, pair) in sorted.windows(2).enumerate() {
        rows.rotate_right(17);
        let got = F::weighted_quantile_exact(
            &mut rows,
            i as u64 + 1,
            sorted.len() as u64,
            QuantileMethod::Type2,
        )?;
        assert_eq!(got.raw(), pair.iter().sum::<i64>() / 2);
    }
    Ok(())
}

#[test]
fn maximum_frequency_and_denominator() -> Test {
    let max = u64::MAX;
    let k = max / 2;
    let one = F::from_raw(1);
    let mut rows = [(one, k + 1), (F::ZERO, k)];
    for method in METHODS {
        assert_eq!(
            F::weighted_quantile_exact(&mut rows, 0, max, method)?,
            F::ZERO
        );
        assert_eq!(
            F::weighted_quantile_exact(&mut rows, max, max, method)?,
            one
        );
        // Np = k exactly. Type 7 has fraction 1 - k/max, just above
        // halfway. The other conventions are at or below halfway.
        let expected = if method == QuantileMethod::Type7 {
            one
        } else {
            F::ZERO
        };
        assert_eq!(F::weighted_quantile(&mut rows, k, max, method)?, expected);
        assert_eq!(
            F::weighted_quantile_exact(&mut [(one, max)], max - 1, max, method)?,
            one
        );
    }
    // With zero-based target u64::MAX - 1 the next-rank test must still fit.
    let mut last = [(F::MAX, 1), (F::MIN, max - 1)];
    assert_eq!(
        F::weighted_quantile(&mut last, max, max, QuantileMethod::Type1)?,
        F::MAX
    );
    Ok(())
}

#[test]
fn reject_frequencies_before_mutation() {
    use ConversionError::{Invalid, NonFinite, Range};
    let method = QuantileMethod::Type7;
    assert_eq!(
        Bid32::weighted_quantile(&mut [], 1, 2, method),
        Err(Invalid)
    );
    for (n, d, x, counts, error) in [
        (0, 0, Bid32::ONE, [1, 2, 3], Invalid),
        (2, 1, Bid32::ONE, [1, 2, 3], Invalid),
        (1, 2, Bid32::ONE, [0, 0, 0], Invalid),
        (1, 2, Bid32::ONE, [1, u64::MAX - 1, 1], Range),
        (1, 2, Bid32::INFINITY, [1, 0, 2], NonFinite),
        (1, 2, Bid32::SNAN, [1, 2, 3], NonFinite),
    ] {
        let [a, b, c] = counts;
        let mut rows = [(Bid32::MAX, a), (x, b), (Bid32::MIN, c)];
        let bits = |(x, count): (Bid32, u64)| (x.to_bits(), count);
        let before = rows.map(bits);
        assert_eq!(
            Bid32::weighted_quantile(&mut rows, n, d, method),
            Err(error)
        );
        assert_eq!(rows.map(bits), before);
    }
}

#[test]
fn frequencies_keep_signed_zeros_and_cohorts() -> Test {
    let neg = Dpd64::ZERO.with_sign(true);
    let pos = Dpd64::ZERO;
    let scaled = "1.00".parse::<Dpd64>()?;
    let mut rows = [
        (Dpd64::ONE, 2),
        (neg, 2),
        (scaled, 1),
        (pos, 1),
        (Dpd64::MIN, 0),
    ];
    let mut expanded = [pos, neg, neg, Dpd64::ONE, scaled, Dpd64::ONE];
    for method in METHODS {
        for n in 0..=12 {
            for mode in [Rounding::Floor, Rounding::HalfEven] {
                let (want, flags) = Dpd64::quantile_with_round(&mut expanded, n, 12, method, mode)?;
                let (got, status) = Dpd64::weighted_quantile_round(&mut rows, n, 12, method, mode)?;
                assert_eq!((got.to_bits(), status), (want.to_bits(), flags));
            }
        }
    }
    let mut cx = InterchangeContext::default();
    let mut tiny = [(Bid32::ZERO, 2), (Bid32::MIN_POSITIVE_SUBNORMAL, 2)];
    assert_eq!(
        cx.weighted_quantile(&mut tiny, 1, 2, QuantileMethod::Type2)?,
        Bid32::ZERO
    );
    assert!(cx.status().contains(Status::UNDERFLOW | Status::INEXACT));
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn decimal_frequency_context() -> Test {
    use numkit::{Context, Decimal};
    let mut rows = [("2.501".parse::<Decimal>()?, 2), ("2.50".parse()?, 2)];
    let mut cx = Context::new(1)?;
    assert_eq!(
        cx.weighted_quantile(&mut rows, 1, 2, QuantileMethod::Type2)?,
        Decimal::from(3)
    );
    assert!(cx.clear_status().contains(Status::INEXACT));
    assert_eq!(
        cx.weighted_quantile(&mut rows, 1, 2, QuantileMethod::Type1)?,
        Decimal::from(2)
    );
    assert!(cx.status().contains(Status::INEXACT));
    assert_eq!(
        Decimal::weighted_quantile_exact(&mut rows, 1, 2, QuantileMethod::Type7)?,
        "2.5005".parse()?
    );
    let mut thirds = [(Decimal::ZERO, 1), (Decimal::ONE, 1)];
    assert_eq!(
        Decimal::weighted_quantile_exact(&mut thirds, 1, 3, QuantileMethod::Type7),
        Err(ConversionError::Inexact)
    );
    Ok(())
}

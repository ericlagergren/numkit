//! In-place type 7 quantiles against sorted exact fractions.
use core::{fmt::Debug, str::FromStr};

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, ConversionError, DecimalMath, DotNetDecimal,
    Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256,
    InterchangeContext, Numeric, Rounding, Scaled96, Scaled128, Scaled256, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn check<T: DecimalMath + Debug + FromStr<Err: std::error::Error + 'static>>() -> Test {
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
    use numkit::{Context, Decimal, MAX_PRECISION};
    let mut xs = ["2.501".parse::<Decimal>()?, "2.50".parse()?];
    let mut cx = Context::new(1)?;
    assert_eq!(cx.median(&mut xs)?, Decimal::from(3));
    assert!(cx.status().contains(Status::INEXACT));
    assert_eq!(cx.quantile(&mut xs, 0, 1)?, Decimal::from(2));
    assert_eq!(Decimal::median_exact(&mut xs)?, "2.5005".parse()?);
    let mut wide = [Decimal::ONE, Decimal::new(1, MAX_PRECISION as i32)];
    assert_eq!(cx.median(&mut wide), Err(ConversionError::Range));
    assert_eq!(cx.quantile(&mut wide, 1, 1)?, Decimal::ONE);
    Ok(())
}

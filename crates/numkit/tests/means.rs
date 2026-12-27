//! Exact accumulation and one final quotient.
use core::{fmt::Debug, str::FromStr};

use numkit::{
    Bid32, Bid64, Bid128, Compact64, ConversionError, DecimalMath, DotNetDecimal, Dpd32, Dpd64,
    Dpd128, ExactSum, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, InterchangeContext, Rounding,
    Scaled96, Scaled128, Scaled256, Status,
};
type Result = core::result::Result<(), Box<dyn std::error::Error>>;
type Checked<T> = core::result::Result<T, ConversionError>;

fn common<T: DecimalMath + Debug + FromStr<Err: std::error::Error + 'static>>() -> Result {
    let xs = ["1.00".parse::<T>()?, "0".parse()?, "0".parse()?];
    assert_eq!(T::try_mean_exact(&xs), Err(ConversionError::Inexact));
    let (n, s) = T::try_mean_round(&xs, Rounding::HalfEven)?;
    assert_eq!(n, T::try_mean(&xs)?);
    assert!(s.contains(Status::ROUNDED | Status::INEXACT));
    assert_eq!(T::try_mean(&[]), Err(ConversionError::Invalid));
    assert_eq!(
        T::try_mean_exact(&["1.00".parse()?, "-0.50".parse()?])?,
        "0.25".parse()?
    );
    Ok(())
}

#[test]
fn parity() -> Result {
    macro_rules! check {
        ($($t:ty),+) => { $({
            const X:$t=<$t>::MAX;
            const M:Checked<$t>=<$t>::mean(&[X,X]);
            const E:Checked<$t>=<$t>::mean_exact(&[X,X,X]);
            const R:Checked<($t,Status)>=<$t>::mean_round(&[X,X],Rounding::Ceiling);
            assert_eq!(M?,X);
            assert_eq!(E?,X);
            assert_eq!(R?.0,X);
            common::<$t>()?;
        })+ };
    }
    check!(
        Bid32,
        Bid64,
        numkit::Bid96,
        Bid128,
        numkit::Bid256,
        Dpd32,
        Dpd64,
        numkit::Dpd96,
        Dpd128,
        numkit::Dpd256,
        numkit::Numeric<5, 2>,
        Fixed32<2>,
        Fixed64<2>,
        Fixed96<2>,
        Fixed128<2>,
        Fixed256<2>,
        Compact64,
        Scaled96,
        Scaled128,
        Scaled256,
        DotNetDecimal
    );
    #[cfg(feature = "alloc")]
    common::<numkit::Decimal>()?;
    Ok(())
}
#[test]
fn signs_and_ties() -> Result {
    type F = Fixed32<-2>;
    for (mode, pos, neg) in [
        (Rounding::HalfEven, 2, -2),
        (Rounding::HalfUp, 3, -3),
        (Rounding::HalfDown, 2, -2),
        (Rounding::HalfCeiling, 3, -2),
        (Rounding::HalfFloor, 2, -3),
        (Rounding::Down, 2, -2),
        (Rounding::Up, 3, -3),
        (Rounding::Floor, 2, -3),
        (Rounding::Ceiling, 3, -2),
        (Rounding::ZeroFiveUp, 2, -2),
    ] {
        for (sign, expected) in [(1, pos), (-1, neg)] {
            assert_eq!(
                F::mean_round(&[F::from_raw(2 * sign), F::from_raw(3 * sign)], mode)?
                    .0
                    .raw(),
                expected
            );
        }
    }
    let x = Bid64::ZERO.with_sign(true);
    assert!(Bid64::mean(&[x, x])?.is_sign_negative());
    assert!(
        Bid64::mean_round(&[x, Bid64::ZERO], Rounding::Floor)?
            .0
            .is_sign_negative()
    );
    assert_eq!(Bid64::mean(&[Bid64::NAN]), Err(ConversionError::NonFinite));
    let mut cx = InterchangeContext::default();
    let xs = [Bid64::ZERO, Bid64::MIN_POSITIVE_SUBNORMAL];
    assert!(cx.mean(&xs)?.is_zero());
    assert!(cx.status().contains(Status::UNDERFLOW | Status::INEXACT));
    Ok(())
}
#[cfg(feature = "alloc")]
#[test]
fn zero_keeps_sign_and_preferred_scale() -> Result {
    use numkit::Decimal;
    let zero = Decimal::new(0, 100_000).with_sign(true);
    let minus = Decimal::mean(core::slice::from_ref(&zero))?;
    assert!(minus.total_cmp(&zero).is_eq());
    let xs = [Decimal::ONE, -Decimal::ONE, zero.clone()];
    for (mode, neg) in [(Rounding::Floor, true), (Rounding::HalfEven, false)] {
        let (v, flags) = Decimal::mean_round(&xs, mode)?;
        assert!(v.total_cmp(&zero.clone().with_sign(neg)).is_eq());
        assert!(flags.is_empty());
    }
    Ok(())
}

#[test]
fn sparse_cancellation_and_merge() -> Result {
    let a = Scaled128::new(7, i32::MIN);
    let b = Scaled128::new(-7, i32::MIN);
    let c = Scaled128::new(3, i32::MAX);
    for xs in [[a, b, c], [c, a, b], [b, c, a]] {
        assert_eq!(Scaled128::mean_exact(&xs)?, Scaled128::new(1, i32::MAX));
    }
    let mut left = ExactSum::<Bid128>::new();
    let mut right = ExactSum::<Bid128>::new();
    assert_eq!(
        left.mean_round(Rounding::Down),
        Err(ConversionError::Invalid)
    );
    left.push(Bid128::MAX)?;
    right.push(Bid128::MIN)?;
    right.push("3".parse()?)?;
    left.merge(&right)?;
    assert_eq!(left.mean_round(Rounding::HalfEven)?.0, Bid128::ONE);
    let mut sum = ExactSum::<Fixed256<2>>::new();
    sum.push(Fixed256::MIN)?;
    for _ in 0..63 {
        sum.merge(&sum.clone())?;
    }
    assert_eq!(sum.mean_round(Rounding::HalfEven)?.0, Fixed256::MIN);
    Ok(())
}
#[cfg(feature = "alloc")]
#[test]
fn against_exact_integer_sum() -> Result {
    use numkit::{Context, Decimal};
    let mut state = 57u64;
    for _ in 0..128 {
        let xs: [Dpd64; 7] = core::array::from_fn(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            let x = Dpd64::from_bits(state);
            if x.is_finite() { x } else { Dpd64::ZERO }
        });
        let mut exact = Context::UNLIMITED;
        let total = xs.iter().fold(Decimal::ZERO, |a, x| exact.add(&a, x));
        for mode in [
            Rounding::HalfEven,
            Rounding::Ceiling,
            Rounding::Floor,
            Rounding::ZeroFiveUp,
        ] {
            let mut cx = Context::DECIMAL64.with_rounding(mode);
            let reference = cx.div(&total, &Decimal::from(7));
            assert_eq!(Dpd64::mean_round(&xs, mode)?.0.to_decimal(), reference);
        }
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn wide_means_match_streaming_in_every_order() -> Result {
    use numkit::Bid256 as B;
    let modes = [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::HalfCeiling,
        Rounding::HalfFloor,
        Rounding::Up,
        Rounding::Down,
        Rounding::Ceiling,
        Rounding::Floor,
        Rounding::ZeroFiveUp,
    ];
    let mut seed = 25u64;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed
    };
    for trial in 0..80 {
        let mut xs = Vec::new();
        for _ in 0..24 {
            let e = (next() % 8000) as i32 - 4000;
            let n = next();
            let x = format!("{n}e{e}").parse::<B>()?;
            xs.push(x.with_sign(trial % 3 != 0 && n % 2 == 1));
        }
        // Consecutive terms straddling the first window boundary.
        for e in [-5000, -4537, -4518, -4500] {
            xs.push(format!("{}e{e}", "9".repeat(70)).parse()?);
        }
        let top = "1e5000".parse::<B>()?;
        xs.push(top);
        if trial % 2 == 1 {
            xs.push(-top);
        }
        xs.rotate_left(7);
        let mut sum = ExactSum::<B>::new();
        for &v in &xs {
            sum.push(v)?;
        }
        for order in 0..3 {
            if order == 1 {
                xs.sort_by_key(|v| v.exponent());
            } else if order == 2 {
                xs.reverse();
            }
            for mode in modes {
                let (want, status) = sum.mean_round(mode)?;
                let (got, flags) = B::mean_round(&xs, mode)?;
                assert_eq!(
                    (got.to_bits(), flags),
                    (want.to_bits(), status),
                    "{trial} {order} {mode:?}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn multiple_cancelled_windows_preserve_low_terms() -> Result {
    use numkit::Bid256 as B;

    // The two pairs cancel across different bin boundaries. The final
    // coefficient has to keep the preferred exponent from the low zeros.
    let mut xs = [
        "1e3600", "-10e1799", "8", "-10e3599", "1e1800", "0.00", "-0", "0",
    ]
    .map(|s| B::parse_quantum(s).unwrap());
    let expected = B::parse_quantum("1.00")?;
    for _ in 0..xs.len() {
        let (got, status) = B::mean_round(&xs, Rounding::HalfEven)?;
        assert_eq!(got.to_bits(), expected.to_bits());
        assert!(status.is_empty());
        xs.rotate_left(1);
    }
    Ok(())
}

#[test]
fn same_scale_means_with_carries() -> Result {
    use numkit::Bid256 as B;

    // Both signs carry into a third limb, then a three-limb term ends the prefix.
    let x = B::parse_quantum("340282366920938463463374607431768211455")?;
    let y = B::parse_quantum("340282366920938463463374607431768211460")?;
    assert_eq!(B::mean_exact(&[x; 1024])?.to_bits(), x.to_bits());
    assert_eq!(B::mean_exact(&[-x; 1024])?.to_bits(), (-x).to_bits());
    assert_eq!(
        B::mean_exact(&[x, x, -x, -x, y])?.to_bits(),
        B::parse_quantum("68056473384187692692674921486353642292")?.to_bits()
    );

    // A cancelled prefix still sets the preferred exponent and zero sign.
    let z = B::parse_quantum("1.00")?;
    assert_eq!(
        B::mean_exact(&[z, -z, B::parse_quantum("3")?])?.to_bits(),
        z.to_bits()
    );
    let (zero, flags) = B::mean_round(&[z, -z], Rounding::Floor)?;
    assert_eq!(zero.to_bits(), B::parse_quantum("-0.00")?.to_bits());
    assert!(flags.is_empty());
    assert_eq!(B::mean(&[x, x, B::NAN]), Err(ConversionError::NonFinite));
    Ok(())
}

//! IEEE powr has a restricted domain and uses ordinary rounding conditions.
use core::fmt::Debug;

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, ConversionError, DecimalInterchange, Dpd32, Dpd64, Dpd96,
    Dpd128, Dpd256, InterchangeContext, Rounding, Status,
};

const NEAREST: Rounding = Rounding::HalfEven;

fn domain<T: DecimalInterchange + Debug>() -> Result<(), ConversionError> {
    let (zero, one, inf, ninf) = (T::ZERO, T::ONE, T::INFINITY, T::NEG_INFINITY);
    let minus_zero = T::parse_exact("-0.00")?;
    let minus_one = T::parse_exact("-1")?;
    let two = T::parse_exact("2")?;
    let half = T::parse_exact("0.5")?;
    let padded = T::parse_exact("1.000")?;
    let invalid = |x: T, y: T| {
        let (z, flags) = x.powr_round(y, NEAREST);
        assert!(z.is_nan() && !z.is_signaling(), "{x:?}^{y:?}");
        assert_eq!(flags, Status::INVALID_OPERATION);
    };
    for x in [minus_one, T::MIN, ninf] {
        for y in [zero, minus_zero, one, two, half, ninf, inf] {
            invalid(x, y);
        }
    }
    for x in [zero, minus_zero, inf] {
        invalid(x, zero);
        invalid(x, minus_zero);
    }
    for x in [zero, minus_zero] {
        for y in [one, half, inf] {
            let (z, flags) = x.powr_round(y, NEAREST);
            assert_eq!((z, flags), (zero, Status::EMPTY));
            assert!(!z.is_sign_negative());
        }
        for y in [minus_one, T::MIN] {
            assert_eq!(x.powr_round(y, NEAREST), (inf, Status::DIVISION_BY_ZERO));
        }
        assert_eq!(x.powr_round(ninf, NEAREST), (inf, Status::EMPTY));
    }
    for y in [inf, ninf] {
        invalid(one, y);
        invalid(padded, y);
    }
    for (x, y, expected) in [
        (inf, minus_one, zero),
        (inf, half, inf),
        (inf, inf, inf),
        (inf, ninf, zero),
        (half, inf, zero),
        (half, ninf, inf),
        (two, inf, inf),
        (two, ninf, zero),
        (two, minus_zero, one),
        (padded, half, one),
        (padded, T::MAX, one),
    ] {
        let (z, flags) = x.powr_round(y, NEAREST);
        assert_eq!((z, flags), (expected, Status::EMPTY), "{x:?}^{y:?}");
        assert!(!z.is_sign_negative());
    }
    Ok(())
}

#[test]
fn all_encodings() -> Result<(), ConversionError> {
    domain::<Bid32>()?;
    domain::<Dpd32>()?;
    domain::<Bid64>()?;
    domain::<Dpd64>()?;
    domain::<Bid96>()?;
    domain::<Dpd96>()?;
    domain::<Bid128>()?;
    domain::<Dpd128>()?;
    domain::<Bid256>()?;
    domain::<Dpd256>()
}

#[test]
fn diagnostics_and_traps() -> Result<(), ConversionError> {
    let mut cx = InterchangeContext::new(Rounding::Ceiling);
    cx.traps = Status::INVALID_OPERATION | Status::DIVISION_BY_ZERO;
    let q = Dpd64::parse_exact("-NaN42")?;
    let s = Bid64::parse_exact("sNaN17")?;
    let quiet = Dpd64::parse_exact("NaN17")?;
    assert_eq!(cx.powr(q, Bid64::ZERO).to_bits(), q.to_bits());
    assert_eq!(cx.powr(-Dpd64::ONE, q).to_bits(), q.to_bits());
    assert_eq!(cx.powr(Dpd64::ONE, q).to_bits(), q.to_bits());
    assert_eq!(cx.status(), Status::EMPTY);
    assert_eq!(cx.powr(q, s).to_bits(), quiet.to_bits());
    assert_eq!(cx.check(), Err(Status::INVALID_OPERATION));
    assert_eq!(cx.powr(-Bid64::ZERO, -Dpd64::ONE), Bid64::INFINITY);
    assert_eq!(cx.check(), Err(cx.traps));
    assert_eq!(cx.clear_status(), cx.traps);
    let two = Bid64::parse_exact("2")?;
    let half = Dpd64::parse_exact("0.5")?;
    assert_eq!(cx.powr(two, half), two.sqrt_round(Rounding::Ceiling).0);
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn exact_and_range_boundaries() -> Result<(), ConversionError> {
    const WIDE: (Dpd256, Status) = Dpd256::MAX.powr_round(Dpd256::ZERO, NEAREST);
    assert_eq!(WIDE, (Dpd256::ONE, Status::EMPTY));
    let p = Bid32::parse_exact;
    for (x, y, expected) in [
        ("4", "0.5", "2"),
        ("4", "1.5", "8"),
        ("32", "-0.2", "0.5"),
        ("16", "-0.5", "0.25"),
        ("2", "-3.00", "0.125"),
    ] {
        let (z, flags) = p(x)?.powr_round(p(y)?, NEAREST);
        assert_eq!((z, flags), (p(expected)?, Status::EMPTY));
        assert_eq!(z.exponent(), p(expected)?.exponent());
    }
    let tiny = Bid32::MIN_POSITIVE_SUBNORMAL;
    assert_eq!(
        p("1e-50")?.powr_round(p("2")?, NEAREST),
        (p("1e-100")?, Status::SUBNORMAL)
    );
    let flags = Status::INEXACT | Status::ROUNDED;
    let two = p("2")?;
    assert_eq!(
        two.powr_round(tiny, Rounding::Up),
        (Bid32::ONE.next_up(), flags)
    );
    assert_eq!(
        two.powr_round(-tiny, Rounding::Down),
        (Bid32::ONE.next_down(), flags)
    );
    assert_eq!(
        two.powr_round(Bid32::MAX, Rounding::Down),
        (Bid32::MAX, flags | Status::OVERFLOW)
    );
    assert_eq!(
        two.powr_round(Bid32::MIN, Rounding::Up),
        (tiny, flags | Status::UNDERFLOW | Status::SUBNORMAL)
    );
    Ok(())
}

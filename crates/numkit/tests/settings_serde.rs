//! Stable representations of rounding policy and arithmetic conditions.
#![cfg(feature = "serde")]
use numkit::{Rounding, Status};
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn modes_and_masks() -> Test {
    let modes = [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::Down,
        Rounding::Up,
        Rounding::Ceiling,
        Rounding::Floor,
        Rounding::ZeroFiveUp,
        Rounding::HalfCeiling,
        Rounding::HalfFloor,
    ];
    for (code, mode) in modes.into_iter().enumerate() {
        let json = serde_json::to_string(&mode)?;
        assert_eq!(json, format!("\"{mode:?}\""));
        assert_eq!(serde_json::from_str::<Rounding>(&json)?, mode);
        let bytes = postcard::to_allocvec(&mode)?;
        assert_eq!(bytes, [code as u8]);
        assert_eq!(postcard::from_bytes::<Rounding>(&bytes)?, mode);
    }
    assert!(serde_json::from_str::<Rounding>("\"Nearest\"").is_err());
    assert!(postcard::from_bytes::<Rounding>(&[10]).is_err());
    for bits in [
        Status::EMPTY,
        Status::ALL,
        Status::INEXACT | Status::ROUNDED,
    ] {
        assert_eq!(
            serde_json::from_slice::<Status>(&serde_json::to_vec(&bits)?)?,
            bits
        );
        assert_eq!(
            postcard::from_bytes::<Status>(&postcard::to_allocvec(&bits)?)?,
            bits
        );
    }
    assert!(serde_json::from_str::<Status>("16384").is_err());
    assert!(postcard::from_bytes::<Status>(&postcard::to_allocvec(&u16::MAX)?).is_err());
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn snapshots() -> Test {
    use numkit::{Context, Decimal};
    let mut cx = Context::new(3)?
        .with_exponents(-3, 4)?
        .with_clamp(true)
        .with_traps(Status::INEXACT)
        .with_rounding(Rounding::Floor);
    cx.raise(Status::CLAMPED);
    let bytes = postcard::to_allocvec(&cx)?;
    assert_eq!(bytes, [1, 3, 5, 8, 1, 0, 6, 32, 1]);
    let json = serde_json::to_string(&cx)?;
    assert_eq!(json, r#"[1,3,-3,4,true,false,"Floor",32,1]"#);
    for mut decoded in [
        postcard::from_bytes::<Context>(&bytes)?,
        serde_json::from_str::<Context>(&json)?,
    ] {
        assert_eq!(postcard::to_allocvec(&decoded)?, bytes);
        assert_eq!(
            decoded.div(&Decimal::ONE, &Decimal::from(3)),
            Decimal::new(333, 3)
        );
        assert_eq!(decoded.check(), Err(Status::INEXACT));
        assert_eq!(
            decoded.clear_status(),
            Status::CLAMPED | Status::INEXACT | Status::ROUNDED
        );
        assert_eq!(
            decoded.round(&"1e4".parse::<Decimal>()?).to_string(),
            "1.00E+4"
        );
    }
    let exact = Context::UNLIMITED
        .with_exponents(-30, 30)?
        .with_rounding(Rounding::HalfFloor);
    let mut copy: Context = serde_json::from_str(&serde_json::to_string(&exact)?)?;
    assert!(copy.div(&Decimal::ONE, &Decimal::from(3)).is_nan());
    assert_eq!(copy.status(), Status::INVALID_OPERATION);
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn invalid_fields() -> Test {
    use numkit::Context;
    for (version, p, lo, hi, exact, traps, flags) in [
        (0u8, 3u32, -3i64, 4i64, false, 0u16, 0u16),
        (1, 0, -3, 4, false, 0, 0),
        (1, u32::MAX, -3, 4, false, 0, 0),
        (1, 3, 1, 4, false, 0, 0),
        (1, 3, -3, -1, false, 0, 0),
        (1, 3, i64::MIN, i64::MAX, false, 0, 0),
        (1, 3, -3, 4, true, 0, 0),
        (1, 3, -3, 4, false, 0x4000, 0),
        (1, 3, -3, 4, false, 0, 0x8000),
    ] {
        let fields = (
            version,
            p,
            lo,
            hi,
            false,
            exact,
            Rounding::Floor,
            traps,
            flags,
        );
        assert!(postcard::from_bytes::<Context>(&postcard::to_allocvec(&fields)?).is_err());
        assert!(serde_json::from_slice::<Context>(&serde_json::to_vec(&fields)?).is_err());
    }
    Ok(())
}

#[test]
fn fixed_status_bits() -> Test {
    for (flag, mask) in [
        (Status::CLAMPED, 1u16),
        (Status::CONVERSION_SYNTAX, 2u16),
        (Status::DIVISION_BY_ZERO, 4u16),
        (Status::DIVISION_IMPOSSIBLE, 8u16),
        (Status::DIVISION_UNDEFINED, 16u16),
        (Status::INEXACT, 32u16),
        (Status::INVALID_OPERATION, 64u16),
        (Status::OVERFLOW, 128u16),
        (Status::ROUNDED, 256u16),
        (Status::SUBNORMAL, 512u16),
        (Status::UNDERFLOW, 1024u16),
        (Status::INSUFFICIENT_STORAGE, 2048u16),
        (Status::INVALID_CONTEXT, 4096u16),
        (Status::LOST_DIGITS, 8192u16),
    ] {
        assert_eq!(postcard::to_allocvec(&flag)?, postcard::to_allocvec(&mask)?);
        assert_eq!(serde_json::to_string(&flag)?, mask.to_string());
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn extended_context_snapshot() -> Test {
    use numkit::{Context, MAX_PRECISION};
    for cx in [
        Context::new(MAX_PRECISION + 1)?,
        Context::UNLIMITED,
        Context::new(Context::MAX_PRECISION)?,
    ] {
        let json = serde_json::to_string(&cx)?;
        let raw = postcard::to_allocvec(&cx)?;
        for copy in [
            serde_json::from_str::<Context>(&json)?,
            postcard::from_bytes(&raw)?,
        ] {
            assert_eq!(copy.precision(), cx.precision());
            assert_eq!(serde_json::to_string(&copy)?, json);
        }
    }
    Ok(())
}

/// Version two stored a work limit after the precision. It is ignored.
#[cfg(feature = "alloc")]
#[test]
fn old_work_limits_are_ignored() -> Test {
    use numkit::Context;
    for limit in [None, Some(0u64), Some(42), Some(u64::MAX)] {
        let fields = (
            2u8,
            (10_000_001u64, limit),
            -3i64,
            4i64,
            true,
            false,
            Rounding::Floor,
            32u16,
            1u16,
        );
        for cx in [
            postcard::from_bytes::<Context>(&postcard::to_allocvec(&fields)?)?,
            serde_json::from_str(&serde_json::to_string(&fields)?)?,
        ] {
            assert_eq!(cx.precision(), 10_000_001);
            assert_eq!(cx.rounding, Rounding::Floor);
            assert_eq!(cx.status(), Status::CLAMPED);
            // Precision above ten million uses version three.
            assert!(serde_json::to_string(&cx)?.starts_with("[3,10000001,-3,4,"));
        }
    }
    Ok(())
}

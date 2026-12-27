//! Diagnostic digits are integers in both encodings.
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Bits96, Bits256, ConversionError, Dpd32, Dpd64, Dpd96,
    Dpd128, Dpd256, Rounding, Status,
};

#[test]
fn all_widths_and_kinds() -> Result<(), ConversionError> {
    macro_rules! check {
        ($t:ty, $zero:expr, $one:expr, $overflow:expr) => {{
            let max = <$t>::MAX_PAYLOAD;
            let (zero, one, overflow) = ($zero, $one, $overflow);
            for word in [<$t>::ZERO, <$t>::ONE, <$t>::INFINITY, <$t>::NEG_INFINITY] {
                assert_eq!(word.payload(), None);
                assert_eq!(word.with_payload(one), Err(ConversionError::Invalid));
            }
            for prefix in ["NaN", "sNaN", "-NaN", "-sNaN"] {
                let empty = <$t>::parse_exact(prefix)?;
                assert_eq!(empty.payload(), Some(zero));
                let text = format!("{prefix}{}", "9".repeat(<$t>::DIGITS - 1));
                let full = empty.with_payload(max)?;
                assert_eq!(full.to_bits(), <$t>::parse_exact(&text)?.to_bits());
                assert_eq!(full.payload(), Some(max));
                assert_eq!(full.is_sign_negative(), empty.is_sign_negative());
                assert_eq!(full.is_signaling(), empty.is_signaling());
                assert_eq!(full.with_payload(one)?.payload(), Some(one));
                assert_eq!(full.with_payload(zero)?.to_bits(), empty.to_bits());
                assert_eq!(full.with_payload(overflow), Err(ConversionError::Range));
                assert_eq!(<$t>::from_bid_bits(full.to_bid_bits()).payload(), Some(max));
                assert_eq!(<$t>::from_dpd_bits(full.to_dpd_bits()).payload(), Some(max));
                let (quiet, flags) = full.add_round(<$t>::ZERO, Rounding::HalfEven);
                assert_eq!(quiet.payload(), Some(max));
                assert!(!quiet.is_signaling());
                assert_eq!(
                    flags,
                    if full.is_signaling() {
                        Status::INVALID_OPERATION
                    } else {
                        Status::EMPTY
                    }
                );
                #[cfg(feature = "alloc")]
                assert_eq!(
                    full.to_decimal().payload().unwrap().to_string(),
                    "9".repeat(<$t>::DIGITS - 1)
                );
            }
        }};
    }
    macro_rules! both {
        ($bid:ty, $dpd:ty, $zero:expr, $one:expr, $overflow:expr) => {
            check!($bid, $zero, $one, $overflow);
            check!($dpd, $zero, $one, $overflow);
        };
    }
    both!(Bid32, Dpd32, 0, 1, 10u32.pow(6));
    both!(Bid64, Dpd64, 0, 1, 10u64.pow(15));
    both!(
        Bid96,
        Dpd96,
        Bits96::default(),
        Bits96::try_from(1u128)?,
        Bits96::try_from(10u128.pow(24))?
    );
    both!(Bid128, Dpd128, 0, 1, 10u128.pow(33));
    both!(
        Bid256,
        Dpd256,
        Bits256::ZERO,
        Bits256::ONE,
        Bits256::from(10u32).pow(Bits256::from(69u32))
    );
    Ok(())
}

#[test]
fn reserved_and_redundant_bits() -> Result<(), ConversionError> {
    let bid = Bid32::from_bits(Bid32::NAN.to_bits() | 0x01f0_0000 | 1_000_000);
    assert!(!bid.is_canonical());
    assert_eq!(bid.payload(), Some(0));
    assert_eq!(bid.with_payload(17)?.to_bits(), Bid32::NAN.to_bits() | 17);
    let dpd = Dpd32::from_bits((-Dpd32::SNAN).to_bits() | 0x01f0_03ff);
    assert!(!dpd.is_canonical());
    assert_eq!(dpd.payload(), Some(999));
    let changed = dpd.with_payload(999)?;
    assert_eq!(changed.to_bits(), dpd.canonical().to_bits());
    assert_eq!(changed.to_string(), "-sNaN999");
    Ok(())
}

#[test]
fn const_payload() -> Result<(), ConversionError> {
    const VALUE: Result<Dpd256, ConversionError> = Dpd256::SNAN.with_payload(Dpd256::MAX_PAYLOAD);
    const PAYLOAD: Option<Bits256> = match VALUE {
        Ok(word) => word.payload(),
        Err(_) => None,
    };
    assert_eq!(PAYLOAD, Some(Bid256::MAX_PAYLOAD));
    assert!(VALUE?.is_signaling());
    Ok(())
}

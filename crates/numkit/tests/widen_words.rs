//! All forty wider BID and DPD destinations, including cross-encoding pairs.
use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, DecimalConvert, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256,
};

#[test]
fn every_wider_word() -> Result<(), Box<dyn std::error::Error>> {
    macro_rules! check {
        ($src:ident => $($dst:ident),+) => {{
            let payload = "9".repeat($src::DIGITS - 1);
            for x in [
                $src::MIN, $src::MAX, $src::MIN_POSITIVE, $src::MIN_POSITIVE_SUBNORMAL,
                $src::INFINITY, $src::NEG_INFINITY, $src::SNAN, $src::NAN,
                "1.2300".parse()?, "-0.000".parse()?, "0e+4".parse()?,
                format!("-sNaN{payload}").parse()?, format!("NaN{payload}").parse()?,
            ] {
                $(
                    let y: $dst = x.into();
                    assert!(y.is_canonical());
                    assert_eq!(y.to_string(), x.to_string());
                    // A smaller subnormal can become normal on widening.
                    // Check the original quantum after the reverse conversion.
                    assert_eq!($src::try_from_exact(&y)?.to_bits(), x.to_bits());
                )+
            }
        }};
    }
    check!(Bid32 => Bid64, Dpd64, Bid96, Dpd96, Bid128, Dpd128, Bid256, Dpd256);
    check!(Dpd32 => Bid64, Dpd64, Bid96, Dpd96, Bid128, Dpd128, Bid256, Dpd256);
    check!(Bid64 => Bid96, Dpd96, Bid128, Dpd128, Bid256, Dpd256);
    check!(Dpd64 => Bid96, Dpd96, Bid128, Dpd128, Bid256, Dpd256);
    check!(Bid96 => Bid128, Dpd128, Bid256, Dpd256);
    check!(Dpd96 => Bid128, Dpd128, Bid256, Dpd256);
    check!(Bid128 => Bid256, Dpd256);
    check!(Dpd128 => Bid256, Dpd256);
    Ok(())
}

#[test]
fn canonicalize_redundant_fields() {
    let x = Dpd64::from_bits(Dpd64::ZERO.to_bits() | 0x3ff);
    assert!(!x.is_canonical());
    assert_eq!(Bid128::from(x).to_string(), "999");
    assert_eq!(
        Dpd256::from(x).to_bits(),
        Dpd256::from(x.canonical()).to_bits()
    );
    let y = Bid32::from_bits(Bid32::NEG_INFINITY.to_bits() | 42);
    assert!(!y.is_canonical());
    assert_eq!(Dpd96::from(y).to_bits(), Dpd96::NEG_INFINITY.to_bits());
}

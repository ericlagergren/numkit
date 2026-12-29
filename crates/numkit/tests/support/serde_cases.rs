//! Column selection for adapters reading the historical Serde corpus.

/// Look up a row by name so deleting or renaming a case fails the test.
pub(crate) fn fields(name: &str) -> Result<(&'static str, &'static str), &'static str> {
    include_str!("../serde_compat.tsv")
        .lines()
        .filter_map(|line| line.split_once('\t'))
        .find(|(label, _)| *label == name)
        .and_then(|(_, fields)| fields.split_once('\t'))
        .ok_or("missing historical Serde row")
}

// Both adapters handle numeric scalars. Modes, flags, contexts and
// composite records have different wire shapes and stay in serde_compat.
// The complex pair is also exercised separately as two scalar fields.
macro_rules! scalar_cases {
    ($check:ident) => {{
        $check::<numkit::Fixed64<2>>("fixed-cents", true)?;
        $check::<numkit::Fixed32<-128>>("fixed-exponent", true)?;
        $check::<numkit::Fixed256<37>>("fixed-wide", true)?;
        $check::<numkit::Scaled128>("scaled", true)?;
        $check::<numkit::Decimal>("decimal-zero", true)?;
        $check::<numkit::Decimal>("decimal-scale", true)?;
        $check::<numkit::Decimal>("decimal-diagnostic", true)?;
        $check::<numkit::Bid32>("bid-zero", true)?;
        $check::<numkit::Dpd64>("dpd-declet", true)?;
        $check::<numkit::Dpd64>("dpd-special", true)?;
        $check::<numkit::Rational32>("rational-small", true)?;
        $check::<numkit::Rational>("rational-count", true)?;
        $check::<numkit::Rational32>("negative-zero-rational", false)?;
        $check::<numkit::Rational>("bad-rational", false)?;
        $check::<numkit::Fixed64<2>>("bad-fixed", false)?;
    }};
}
pub(crate) use scalar_cases;

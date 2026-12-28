//! Exact BID columns to fixed-point coefficients of the same width.

use super::{
    Bid32, Bid64,
    kernel::{K32, K64, Layout},
};
use crate::{ConversionError, Fixed32, Fixed64, Kind, batch::BatchError};

/// The unsteered coefficients of BID32 and BID64 occupy 23 and 53 bits.
/// Each is canonical and fits the corresponding signed word with room
/// for either sign. Other widths need different coefficient checks.
macro_rules! columns {
    ($bid:ident, $fixed:ident, $int:ty, $layout:ty) => {
        impl $bid {
            /// Unsteered coefficient width and start of its biased exponent.
            const UNSTEERED_BITS: u32 = <$int>::BITS - 1 - <$layout as Layout<1>>::W;

            /// Coefficient field when the exponent begins below the sign.
            const COEFF_MASK: $int = (1 << Self::UNSTEERED_BITS) - 1;

            /// Exponent field of an unsteered coefficient.
            const EXP_MASK: $int = <$int>::MAX ^ Self::COEFF_MASK;

            /// Validate the quantum before constructing the exponent field.
            /// Valid biased exponents begin with 00, 01 or 10. Consequently
            /// the comparison also rejects every steering prefix and special.
            const fn fixed_header<const S: i16>() -> Option<$int> {
                let e = <$layout as Layout<1>>::BIAS - S as i64;
                if e < 0 || e > <$layout as Layout<1>>::TOP {
                    return None;
                }
                Some((e as $int) << Self::UNSTEERED_BITS)
            }

            /// Share the tail and rejected-block loop to avoid unrolling the
            /// general conversions for every lane at each destination scale.
            #[inline(never)]
            const fn fixed_rows<const S: i16>(
                mut index: usize,
                mut input: &[Self],
                mut out: &mut [$fixed<S>],
            ) -> Result<(), BatchError> {
                while let Some((&x, xs)) = input.split_first() {
                    let Some((slot, rest)) = out.split_first_mut() else {
                        return Err(BatchError::Length);
                    };
                    let bits = x.to_bits() as $int;
                    *slot = if let Some(header) = Self::fixed_header::<S>()
                        && bits & Self::EXP_MASK == header
                    {
                        let m = bits & Self::COEFF_MASK;
                        $fixed::from_raw(if bits < 0 { -m } else { m })
                    } else {
                        // Same finite check and exact scale fit as DecimalConvert.
                        let value = x.fields();
                        let result = match value.kind {
                            Kind::Finite => $fixed::fit(value.wide(), None),
                            _ => Err(ConversionError::NonFinite),
                        };
                        match result {
                            Ok(v) => v,
                            Err(error) => return Err(BatchError::Row { index, error }),
                        }
                    };
                    index += 1;
                    input = xs;
                    out = rest;
                }
                Ok(())
            }

            /// Convert each value exactly to the scale of `out`. This agrees
            /// with [`DecimalConvert::try_from_exact`](crate::DecimalConvert::try_from_exact),
            /// including converting both signed zeros and redundant finite
            /// encodings of zero to fixed-point zero.
            ///
            /// # Errors
            ///
            /// Unequal lengths leave `out` untouched. A nonfinite value, loss
            /// of fractional digits or overflow reports the first failing row
            /// and leaves that row and the following rows untouched.
            #[expect(clippy::indexing_slicing, reason = "both arrays contain eight rows")]
            pub const fn batch_to_fixed_exact<const S: i16>(
                mut input: &[Self],
                mut out: &mut [$fixed<S>],
            ) -> Result<(), BatchError> {
                if input.len() != out.len() {
                    return Err(BatchError::Length);
                }
                let mut index = 0;
                if let Some(header) = Self::fixed_header::<S>() {
                    while let Some((block, xs)) = input.split_first_chunk::<8>() {
                        let Some((dst, rest)) = out.split_first_chunk_mut::<8>() else {
                            return Err(BatchError::Length);
                        };
                        let mut result = [$fixed::ZERO; 8];
                        let mut mismatch = 0;
                        let mut i = 0;
                        while i < 8 {
                            let bits = block[i].to_bits() as $int;
                            mismatch |= (bits & Self::EXP_MASK) ^ header;
                            let sign = bits >> (<$int>::BITS - 1);
                            result[i] = $fixed::from_raw(((bits & Self::COEFF_MASK) ^ sign) - sign);
                            i += 1;
                        }
                        if mismatch == 0 {
                            *dst = result;
                        } else if let Err(error) = Self::fixed_rows(index, block, dst) {
                            return Err(error);
                        }
                        index += 8;
                        input = xs;
                        out = rest;
                    }
                }
                Self::fixed_rows(index, input, out)
            }
        }
    };
}

columns!(Bid32, Fixed32, i32, K32);
columns!(Bid64, Fixed64, i64, K64);

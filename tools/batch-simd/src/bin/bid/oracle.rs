//! Decode both BID coefficient layouts, then shift an exact integer by
//! whole powers of ten before checking the target width.

use numkit::{ConversionError, batch::BatchError};

use super::convert::Bid;

pub struct Layout {
    pub low_bits: u32,
    pub bias: i32,
    pub limit: u64,
}

pub fn layout<T: Bid>() -> Layout {
    match T::BITS {
        32 => Layout {
            low_bits: 23,
            bias: 101,
            limit: 10_000_000,
        },
        64 => Layout {
            low_bits: 53,
            bias: 398,
            limit: 10_000_000_000_000_000,
        },
        _ => unreachable!(),
    }
}

/// Generate an input word, including intentionally noncanonical coefficients.
pub fn finite<T: Bid>(negative: bool, coefficient: u64, quantum: i32) -> T {
    let layout = layout::<T>();
    let high = 1 << layout.low_bits;
    let sign = (negative as u64) << (T::BITS - 1);
    let biased = (quantum + layout.bias) as u64;
    let word = if coefficient < high {
        (biased << layout.low_bits) | coefficient
    } else {
        assert!(coefficient - high < high / 4);
        (3 << (T::BITS - 3)) | (biased << (layout.low_bits - 2)) | (coefficient - high)
    };
    T::word(sign | word)
}

fn reference<T: Bid>(value: T) -> Result<T::Out, ConversionError> {
    let layout = layout::<T>();
    let raw = value.bits();
    let combination = (raw >> (T::BITS - 6)) & 31;
    if combination >= 30 {
        return Err(ConversionError::NonFinite);
    }
    let negative = raw >> (T::BITS - 1) != 0;
    let exponent_bits = T::BITS - layout.low_bits - 1;
    let steered = combination >= 24;
    let tail = layout.low_bits - if steered { 2 } else { 0 };
    let biased = (raw >> tail) & ((1 << exponent_bits) - 1);
    let shift = biased as i32 - layout.bias + 2;
    let mut m = raw & ((1 << tail) - 1);
    if steered {
        m += 1 << layout.low_bits;
    }
    if m == 0 || m >= layout.limit {
        return Ok(T::narrow(0).unwrap());
    }
    let mut signed = if negative {
        -i128::from(m)
    } else {
        i128::from(m)
    };
    for _ in 0..shift {
        signed = signed.checked_mul(10).ok_or(ConversionError::Range)?;
    }
    for _ in 0..-shift {
        if signed % 10 != 0 {
            return Err(ConversionError::Inexact);
        }
        signed /= 10;
    }
    T::narrow(signed).ok_or(ConversionError::Range)
}

pub fn check<T: Bid>(a: &[T], out: &mut [T::Out]) -> Option<BatchError> {
    let saved = out.to_vec();
    let mut expected = saved.clone();
    let result = if a.len() != out.len() {
        Err(BatchError::Length)
    } else {
        a.iter()
            .zip(&mut expected)
            .enumerate()
            .try_for_each(|(index, (&value, dst))| {
                *dst = reference(value).map_err(|error| BatchError::Row { index, error })?;
                Ok(())
            })
    };
    for (i, method) in T::methods().iter().enumerate() {
        out.copy_from_slice(&saved);
        assert_eq!(method(a, out), result, "method {i}, {a:?}");
        assert_eq!(out, expected, "method {i}, {a:?}");
    }
    result.err()
}

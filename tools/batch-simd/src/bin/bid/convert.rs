//! Accept an entire block only for an unsteered exponent of -2.
//! On a miss every row in that block goes through the public conversion.

use std::fmt::Debug;

use numkit::{Bid32, Bid64, ConversionError, DecimalConvert, Fixed32, Fixed64, batch::BatchError};
use wide::{i32x8, i64x4};

type Outcome = Result<(), BatchError>;
type Kernel<T> = fn(&[T], &mut [<T as Bid>::Out]) -> Outcome;

pub trait Bid: Copy + Debug {
    type Out: Copy + Debug + Eq;
    const BITS: u32;
    fn bits(self) -> u64;
    fn word(raw: u64) -> Self;
    fn narrow(x: i128) -> Option<Self::Out>;
    fn convert(self) -> Result<Self::Out, ConversionError>;
    fn direct(self) -> Option<Self::Out>;
    fn methods() -> [Kernel<Self>; 4];
}

fn rows<T: Bid, const FAST: bool>(start: usize, a: &[T], out: &mut [T::Out]) -> Outcome {
    for (i, (&value, slot)) in a.iter().zip(out).enumerate() {
        if FAST && let Some(cents) = value.direct() {
            *slot = cents;
            continue;
        }
        *slot = value.convert().map_err(|error| BatchError::Row {
            index: start + i,
            error,
        })?;
    }
    Ok(())
}

fn scalar<T: Bid, const FAST: bool>(a: &[T], out: &mut [T::Out]) -> Outcome {
    if a.len() != out.len() {
        return Err(BatchError::Length);
    }
    rows::<T, FAST>(0, a, out)
}

#[inline(always)]
fn grouped<T: Bid, const N: usize>(
    a: &[T],
    out: &mut [T::Out],
    apply: impl Fn(&[T; N]) -> Option<[T::Out; N]>,
) -> Outcome {
    if a.len() != out.len() {
        return Err(BatchError::Length);
    }
    let (a, tail) = a.as_chunks::<N>();
    let (blocks, rest) = out.as_chunks_mut::<N>();
    for (i, (x, dst)) in a.iter().zip(blocks).enumerate() {
        if let Some(z) = apply(x) {
            *dst = z;
        } else {
            rows::<T, false>(i * N, x, dst)?;
        }
    }
    rows::<T, false>(a.len() * N, tail, rest)
}

macro_rules! columns {
    ($bid:ty, $fixed:ty, $int:ty, $vector:ty, $n:literal, $coeff:literal, $bias:literal) => {
        impl Bid for $bid {
            type Out = $fixed;
            const BITS: u32 = <$int>::BITS;

            fn bits(self) -> u64 {
                self.to_bits() as u64
            }

            fn word(raw: u64) -> Self {
                Self::from_bits(raw as _)
            }

            fn narrow(x: i128) -> Option<Self::Out> {
                <$int>::try_from(x).ok().map(<$fixed>::from_raw)
            }

            fn convert(self) -> Result<Self::Out, ConversionError> {
                <$fixed>::try_from_exact(&self)
            }

            fn direct(self) -> Option<Self::Out> {
                let value = self.to_bits() as $int;
                let magnitude = value & ((1 << $coeff) - 1);
                if (value & <$int>::MAX) >> $coeff != $bias - 2 {
                    return None;
                }
                Some(<$fixed>::from_raw(if value < 0 {
                    -magnitude
                } else {
                    magnitude
                }))
            }

            fn methods() -> [Kernel<Self>; 4] {
                type F = $fixed;
                type V = $vector;
                const LOW: $int = (1 << $coeff) - 1;
                const HIGH: $int = <$int>::MAX ^ LOW;
                const CENTS: $int = ($bias - 2) << $coeff;
                const SHIFT: u32 = <$int>::BITS - 1;
                fn plain(a: &[$bid], out: &mut [F]) -> Outcome {
                    grouped::<$bid, $n>(a, out, |x| {
                        let mut result = [F::ZERO; $n];
                        let mut diff = 0;
                        for (value, slot) in x.iter().zip(&mut result) {
                            let bits = value.to_bits() as $int;
                            diff |= (bits & HIGH) ^ CENTS;
                            let sign = bits >> SHIFT;
                            *slot = F::from_raw(((bits & LOW) ^ sign) - sign);
                        }
                        (diff == 0).then_some(result)
                    })
                }
                fn explicit(a: &[$bid], out: &mut [F]) -> Outcome {
                    grouped::<$bid, $n>(a, out, |x| {
                        let bits = V::from(x.map(|v| v.to_bits() as $int));
                        if !(bits & V::splat(HIGH)).simd_eq(V::splat(CENTS)).all() {
                            return None;
                        }
                        let sign = bits >> SHIFT;
                        let signed = ((bits & V::splat(LOW)) ^ sign) - sign;
                        Some(signed.to_array().map(F::from_raw))
                    })
                }
                [scalar::<Self, true>, scalar::<Self, false>, plain, explicit]
            }
        }
    };
}

columns!(Bid32, Fixed32<2>, i32, i32x8, 8, 23, 101);
columns!(Bid64, Fixed64<2>, i64, i64x4, 4, 53, 398);

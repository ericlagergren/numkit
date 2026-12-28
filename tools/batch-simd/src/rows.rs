//! Same-scale arithmetic only. All four call sites take fixed-point slices.

use std::fmt::Debug;

use numkit::{ConversionError, Fixed32, Fixed64, batch::BatchError};
use wide::{i32x8, i64x4};

pub type Outcome = Result<(), BatchError>;
pub type Kernel<T> = fn(&[T], &[T], &mut [T]) -> Outcome;

pub trait Word: Copy + Debug + Eq {
    const BITS: u32;
    fn widen(self) -> i128;
    fn narrow(x: i128) -> Option<Self>;
    fn checked<const SUB: bool>(self, y: Self) -> Result<Self, ConversionError>;
    fn methods<const SUB: bool>() -> [Kernel<Self>; 4];
}

fn replay<T: Word, const SUB: bool>(start: usize, a: &[T], b: &[T], out: &mut [T]) -> Outcome {
    for (i, ((&x, &y), dst)) in a.iter().zip(b).zip(out).enumerate() {
        *dst = x.checked::<SUB>(y).map_err(|error| BatchError::Row {
            index: start + i,
            error,
        })?;
    }
    Ok(())
}

fn scalar<T: Word, const SUB: bool>(a: &[T], b: &[T], out: &mut [T]) -> Outcome {
    if a.len() != out.len() || b.len() != out.len() {
        return Err(BatchError::Length);
    }
    replay::<T, SUB>(0, a, b, out)
}

// Isolate the effects of vector arithmetic from the choice of block size.
// Both candidates replay the first suspect block and handle the tail scalar.
#[inline(always)]
fn grouped<T: Word, const SUB: bool, const N: usize>(
    a: &[T],
    b: &[T],
    out: &mut [T],
    apply: impl Fn(&[T; N], &[T; N]) -> Option<[T; N]>,
) -> Outcome {
    if a.len() != out.len() || b.len() != out.len() {
        return Err(BatchError::Length);
    }
    let (a, ar) = a.as_chunks::<N>();
    let (b, br) = b.as_chunks::<N>();
    let (blocks, rest) = out.as_chunks_mut::<N>();
    for (i, ((x, y), dst)) in a.iter().zip(b).zip(blocks).enumerate() {
        if let Some(z) = apply(x, y) {
            *dst = z;
        } else {
            replay::<T, SUB>(i * N, x, y, dst)?;
        }
    }
    replay::<T, SUB>(a.len() * N, ar, br, rest)
}

macro_rules! kernels {
    ($fixed:ty, $int:ty, $vector:ty, $n:literal) => {
        impl Word for $fixed {
            const BITS: u32 = <$int>::BITS;

            fn widen(self) -> i128 {
                i128::from(self.raw())
            }

            fn narrow(x: i128) -> Option<Self> {
                <$int>::try_from(x).ok().map(Self::from_raw)
            }

            fn checked<const SUB: bool>(self, y: Self) -> Result<Self, ConversionError> {
                if SUB {
                    self.checked_sub(y)
                } else {
                    self.checked_add(y)
                }
            }

            fn methods<const SUB: bool>() -> [Kernel<Self>; 4] {
                type F = $fixed;
                fn plain<const SUB: bool>(a: &[F], b: &[F], out: &mut [F]) -> Outcome {
                    grouped::<F, SUB, $n>(a, b, out, |x, y| {
                        let mut result = [F::ZERO; $n];
                        let mut overflow = 0;
                        for i in 0..$n {
                            let (u, v) = (x[i].raw(), y[i].raw());
                            let w = if SUB {
                                u.wrapping_sub(v)
                            } else {
                                u.wrapping_add(v)
                            };
                            // The sign bit differs from both addends for add,
                            // or from x with unlike signs for subtract.
                            overflow |= (u ^ w) & if SUB { u ^ v } else { v ^ w };
                            result[i] = F::from_raw(w);
                        }
                        (overflow >= 0).then_some(result)
                    })
                }
                fn explicit<const SUB: bool>(a: &[F], b: &[F], out: &mut [F]) -> Outcome {
                    grouped::<F, SUB, $n>(a, b, out, |x, y| {
                        let x = <$vector>::from(x.map(F::raw));
                        let y = <$vector>::from(y.map(F::raw));
                        let (z, mask) = if SUB {
                            x.overflowing_sub(y)
                        } else {
                            x.overflowing_add(y)
                        };
                        (!mask.any()).then(|| z.to_array().map(F::from_raw))
                    })
                }
                [
                    scalar::<Self, SUB>,
                    if SUB {
                        Self::batch_sub
                    } else {
                        Self::batch_add
                    },
                    plain::<SUB>,
                    explicit::<SUB>,
                ]
            }
        }
    };
}

kernels!(Fixed32<2>, i32, i32x8, 8);
kernels!(Fixed64<2>, i64, i64x4, 4);

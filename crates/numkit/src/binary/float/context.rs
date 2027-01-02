//! Binary precision, exponent limits and final rounding.

use alloc::vec::Vec;
use core::cmp::Ordering;

use super::Float;
use crate::{BigUint, InvalidContext, MAX_EXPONENT, Rounding, Status};

/// Working precision in bits, normal exponent range and sticky conditions.
///
/// All arithmetic accepts exact operands and rounds once to this context.
/// The default uses 53 bits and wide exponents. [`Self::BINARY64`] also
/// applies the exponent range of `f64`, including gradual underflow.
/// [`Rounding::ZeroFiveUp`] rounds an inexact result away from zero when
/// the last retained binary digit is zero (round to odd).
#[derive(Clone, Copy, Debug)]
pub struct Context {
    /// Maximum number of significant bits.
    p: usize,
    /// Minimum adjusted exponent of normal values.
    emin: i64,
    /// Maximum adjusted exponent.
    emax: i64,
    /// Require representability without rounding.
    pub(crate) exact: bool,
    /// Rounding direction for inexact results.
    pub rounding: Rounding,
    /// Conditions reported by [`Self::check`].
    pub traps: Status,
    /// Conditions accumulated since the last reset.
    pub(super) flags: Status,
}

impl Default for Context {
    fn default() -> Self {
        Self::DEFAULT
    }
}

impl Context {
    /// Capacity bound leaving room for bit shifts and exponent arithmetic.
    pub const MAX_PRECISION: usize = crate::Context::MAX_PRECISION;

    /// 53 bits, nearest ties to even, wide exponents and no traps.
    pub const DEFAULT: Self = Self {
        p: 53,
        exact: false,
        emin: -MAX_EXPONENT,
        emax: MAX_EXPONENT,
        rounding: Rounding::HalfEven,
        traps: Status::EMPTY,
        flags: Status::EMPTY,
    };

    /// Exact arithmetic within the precision and exponent limits.
    /// A repeating quotient or irrational square root raises invalid
    /// operation. A result outside the storage limits raises insufficient
    /// storage. Both cases return a quiet NaN.
    pub const UNLIMITED: Self = Self {
        p: Self::MAX_PRECISION,
        exact: true,
        ..Self::DEFAULT
    };

    /// Exact products and sums of products can have twice the exponent
    /// range of their operands. Leave room for the sample count as well.
    pub(super) const ACCUMULATOR: Self = Self {
        emin: -3 * MAX_EXPONENT,
        emax: 3 * MAX_EXPONENT,
        ..Self::UNLIMITED
    };

    /// IEEE binary32 precision and exponent range.
    pub const BINARY32: Self = Self {
        p: 24,
        emin: -126,
        emax: 127,
        ..Self::DEFAULT
    };
    /// IEEE binary64 precision and exponent range.
    pub const BINARY64: Self = Self {
        p: 53,
        emin: -1022,
        emax: 1023,
        ..Self::DEFAULT
    };
    /// IEEE binary128 precision and exponent range.
    pub const BINARY128: Self = Self {
        p: 113,
        emin: -16382,
        emax: 16383,
        ..Self::DEFAULT
    };

    /// Set the maximum number of significant bits.
    ///
    /// # Errors
    ///
    /// Returns [`InvalidContext`] outside `1..=MAX_PRECISION`.
    pub const fn new(precision: usize) -> Result<Self, InvalidContext> {
        if precision == 0 || precision > Self::MAX_PRECISION {
            return Err(InvalidContext);
        }
        Ok(Self {
            p: precision,
            ..Self::DEFAULT
        })
    }

    /// Set the inclusive adjusted exponent range for normal results.
    ///
    /// # Errors
    ///
    /// Returns [`InvalidContext`] unless `min <= 0 <= max` and both
    /// magnitudes are at most [`MAX_EXPONENT`].
    pub const fn with_exponents(mut self, min: i64, max: i64) -> Result<Self, InvalidContext> {
        if min < -MAX_EXPONENT || min > 0 || max < 0 || max > MAX_EXPONENT {
            return Err(InvalidContext);
        }
        self.emin = min;
        self.emax = max;
        Ok(self)
    }

    /// Select a rounding mode.
    #[must_use]
    pub const fn with_rounding(mut self, rounding: Rounding) -> Self {
        self.rounding = rounding;
        self
    }

    /// Select the conditions reported by [`Self::check`].
    #[must_use]
    pub const fn with_traps(mut self, traps: Status) -> Self {
        self.traps = traps;
        self
    }

    /// Maximum number of significant bits in a result.
    pub const fn precision(&self) -> usize {
        self.p
    }

    /// Inclusive adjusted exponent range for normal results.
    pub const fn exponents(&self) -> (i64, i64) {
        (self.emin, self.emax)
    }

    /// Exponent of the smallest positive representable value.
    pub const fn etiny(&self) -> i64 {
        self.emin - self.p as i64 + 1
    }

    /// The radix of binary arithmetic.
    pub fn radix(&self) -> Float {
        Float::from(2)
    }

    /// Whether a finite, nonzero value reaches the minimum normal exponent.
    pub fn is_normal(&self, x: &Float) -> bool {
        x.is_finite() && !x.is_zero() && x.adjusted() >= self.emin
    }

    /// Whether a finite, nonzero value lies below the minimum normal exponent.
    pub fn is_subnormal(&self, x: &Float) -> bool {
        x.is_finite() && !x.is_zero() && x.adjusted() < self.emin
    }

    /// Conditions accumulated since the last reset.
    pub const fn status(&self) -> Status {
        self.flags
    }

    /// Return and clear the accumulated conditions.
    pub const fn clear_status(&mut self) -> Status {
        core::mem::replace(&mut self.flags, Status::EMPTY)
    }

    /// Check the sticky conditions against the trap mask.
    ///
    /// # Errors
    ///
    /// Returns the intersection with the mask when nonempty.
    pub const fn check(&self) -> Result<(), Status> {
        self.flags.check_traps(self.traps)
    }

    /// Large expansions are probed before allocating their full width.
    pub(super) const PROBE_BITS: i64 = 1 << 23;

    /// Probe the allocator before expanding a compact input into a wide
    /// integer. A successful reservation cannot rule out OS overcommit.
    pub(crate) fn fits_bits(bits: usize) -> bool {
        // Skip the probe for less than a megabyte, as for decimal limbs.
        // Leave space for the extra limbs a BigUint shift can reserve.
        bits < Self::PROBE_BITS as usize
            || Vec::<u64>::new()
                .try_reserve_exact(bits.div_ceil(64) + 2)
                .is_ok()
    }

    /// Check the width of an expanded integer before shifting it left.
    pub(crate) fn fits_shift(bits: u64, shift: i64) -> bool {
        debug_assert!(shift >= 0);
        shift == 0 || usize::try_from(bits + shift as u64).is_ok_and(Self::fits_bits)
    }

    /// A result or intermediate value would exceed the available storage.
    pub(super) fn storage(&mut self) -> Float {
        self.flags |= Status::INSUFFICIENT_STORAGE;
        Float::NAN
    }

    /// Return a quiet NaN and signal invalid operation.
    pub(super) fn invalid(&mut self) -> Float {
        self.flags |= Status::INVALID_OPERATION;
        Float::NAN
    }

    /// Propagate the first signaling NaN or otherwise the first quiet NaN.
    pub(crate) fn nan(&mut self, args: &[&Float]) -> Option<Float> {
        if let Some(x) = args.iter().find(|x| x.is_signaling()) {
            return Some(self.invalid().with_sign(x.neg));
        }
        args.iter()
            .find(|x| x.is_nan())
            .map(|x| Float::NAN.with_sign(x.neg))
    }

    /// Round a value to this context.
    pub fn round(&mut self, x: &Float) -> Float {
        if x.is_signaling() {
            self.invalid().with_sign(x.neg)
        } else if x.is_finite() {
            self.finish(x.neg, x.sig.clone(), x.exp, false)
        } else {
            x.clone()
        }
    }

    /// Largest finite magnitude, if the significand can be materialized.
    pub(super) fn max_finite(&mut self, neg: bool) -> Float {
        if !Self::fits_bits(self.p + 1) {
            return self.storage();
        }
        Float::finite(
            neg,
            (BigUint::ONE << self.p) - 1u8,
            self.emax - self.p as i64 + 1,
        )
    }

    /// Choose infinity or the largest finite value in the rounding direction.
    pub(super) fn overflow(&mut self, neg: bool) -> Float {
        let result = if self.rounding.increment(neg, 1, Ordering::Greater) {
            Float::INFINITY.with_sign(neg)
        } else {
            self.max_finite(neg)
        };
        if !result.is_nan() {
            self.flags |= Status::OVERFLOW | Status::INEXACT | Status::ROUNDED;
        }
        result
    }

    /// Round the magnitude (sig + fraction) × 2^exp. A nonzero fraction
    /// requires a guard bit in sig. Discard precision and subnormal bits
    /// together to avoid double rounding at the normal boundary.
    pub(super) fn finish(&mut self, neg: bool, sig: BigUint, exp: i64, tail: bool) -> Float {
        self.finish_at(neg, sig, exp, tail, self.etiny())
    }

    /// Apply an optional coarser quantum in the same rounding step.
    pub(super) fn finish_at(
        &mut self,
        neg: bool,
        mut sig: BigUint,
        mut exp: i64,
        tail: bool,
        quantum: i64,
    ) -> Float {
        let bits = sig.bits() as i64;
        if bits == 0 {
            return Float::ZERO.with_sign(neg);
        }
        let adjusted = exp + bits - 1;
        if self.exact {
            let result = Float::finite(neg, sig, exp);
            if tail
                || adjusted > self.emax
                || result.exp < self.etiny()
                || result.precision() > self.p
            {
                return self.storage();
            }
            if adjusted < self.emin {
                self.flags |= Status::SUBNORMAL;
            }
            return result;
        }
        if adjusted > self.emax {
            return self.overflow(neg);
        }
        let tiny = adjusted < self.emin;
        if tiny {
            self.flags |= Status::SUBNORMAL;
        }
        let cut = (bits - self.p as i64).max(self.etiny().max(quantum) - exp);
        debug_assert!(!tail || cut > 0);
        if cut > 0 {
            let cut = cut as u64;
            let guard = cut <= sig.bits() && sig.bit(cut - 1);
            let sticky = tail || sig.trailing_zeros().is_some_and(|n| n < cut - 1);
            if cut >= sig.bits() {
                sig = BigUint::ZERO;
            } else {
                sig >>= cut;
            }
            exp += cut as i64;
            if guard || sticky {
                self.flags |= Status::INEXACT | Status::ROUNDED;
                if tiny {
                    self.flags |= Status::UNDERFLOW;
                }
                let half = if guard {
                    if sticky {
                        Ordering::Greater
                    } else {
                        Ordering::Equal
                    }
                } else {
                    Ordering::Less
                };
                if self.rounding.increment(neg, u8::from(sig.bit(0)), half) {
                    sig += 1u8;
                }
                if sig != BigUint::ZERO && exp + sig.bits() as i64 - 1 > self.emax {
                    return self.overflow(neg);
                }
            }
        }
        Float::finite(neg, sig, exp)
    }
}

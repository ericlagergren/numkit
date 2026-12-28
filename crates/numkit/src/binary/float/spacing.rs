//! Grid spacing for the default binary context. There are 2^52 values
//! per normal binade. Even with the widest exponent limits, signed ranks
//! and their differences fit in i128.

use num_traits::ToPrimitive;

use super::{Context, Float};
use crate::{BigUint, ConversionError, MAX_EXPONENT, NumFloat, NumSpacing, Rounding, Ulps};

/// Stored fraction bits on the default grid.
const WIDTH: i64 = Context::DEFAULT.precision() as i64 - 1;
/// Number of positive finite values, including subnormals.
const LAST: i128 = ((2 * MAX_EXPONENT as i128 + 2) << WIDTH) - 1;

impl Float {
    /// Rank with both zeros at the origin.
    fn rank(&self) -> Result<i128, ConversionError> {
        if !self.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if self.is_zero() {
            return Ok(0);
        }
        if self.adjusted() > MAX_EXPONENT || self.adjusted() < Context::DEFAULT.etiny() {
            return Err(ConversionError::Range);
        }
        let e = self.adjusted().max(-MAX_EXPONENT);
        let shift = self.exp - e + WIDTH;
        if shift < 0 {
            return Err(ConversionError::Inexact);
        }
        let m = self.sig.to_i128().ok_or(ConversionError::Inexact)? << shift;
        let rank = (i128::from(e + MAX_EXPONENT) << WIDTH) + m;
        Ok(if self.neg { -rank } else { rank })
    }

    /// Recover a finite value, retaining the sign when landing on zero.
    fn at_rank(r: i128, neg_zero: bool) -> Self {
        let rank = r.unsigned_abs();
        let n = rank >> WIDTH;
        let m = rank - ((n.saturating_sub(1)) << WIDTH);
        let e = Context::DEFAULT.etiny() + n.saturating_sub(1) as i64;
        Self::finite(r < 0 || (r == 0 && neg_zero), m.into(), e)
    }

    /// Take a checked jump without looping over the intervening grid.
    fn jump(&self, n: Ulps, down: bool) -> Result<Self, ConversionError> {
        let r = self.rank()?;
        if n.bit_len() > 127 {
            return Err(ConversionError::Range);
        }
        let k = n.wrapping_to::<i128>();
        let target = r
            .checked_add(if down { -k } else { k })
            .ok_or(ConversionError::Range)?;
        if !(-LAST..=LAST).contains(&target) {
            return Err(ConversionError::Range);
        }
        Ok(Self::at_rank(target, self.neg))
    }
}

impl Context {
    /// Neighbor in the direction of positive infinity.
    pub fn next_plus(&mut self, x: &Float) -> Float {
        self.adjacent(x, false)
    }

    /// Neighbor in the direction of negative infinity.
    pub fn next_minus(&mut self, x: &Float) -> Float {
        self.adjacent(x, true)
    }

    /// Step toward the target, copying its sign on equality.
    pub fn next_toward(&mut self, x: &Float, y: &Float) -> Float {
        if let Some(z) = self.nan(&[x, y]) {
            return z;
        }
        if x == y {
            y.clone()
        } else {
            self.adjacent(x, x > y)
        }
    }

    /// Round off-grid values toward the requested side. On the grid,
    /// adding a fraction of the smallest subnormal steps by exactly one
    /// value in directed rounding, including at binade boundaries.
    fn adjacent(&mut self, x: &Float, down: bool) -> Float {
        if x.is_nan() {
            return self.round(x);
        }
        if x.is_infinite() {
            return if x.neg == down {
                x.clone()
            } else {
                Float::finite(
                    x.neg,
                    (BigUint::ONE << self.precision()) - 1u8,
                    self.exponents().1 - self.precision() as i64 + 1,
                )
            };
        }
        let mut c = self.with_rounding(if down {
            Rounding::Floor
        } else {
            Rounding::Ceiling
        });
        c.exact = false;
        let z = c.round(x);
        if z != *x {
            return z;
        }
        c.add(x, &Float::finite(down, BigUint::ONE, self.etiny() - 1))
    }
}

impl NumFloat for Float {
    fn next_up(&self) -> Self {
        Context::default().next_plus(self)
    }
    fn next_down(&self) -> Self {
        Context::default().next_minus(self)
    }
    fn next_toward(&self, b: &Self) -> Self {
        Context::default().next_toward(self, b)
    }
}

impl NumSpacing for Float {
    fn try_quantum(&self) -> Result<Self, ConversionError> {
        if !self.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        Ok(Self::finite(false, BigUint::ONE, self.exp))
    }
    fn try_ulp(&self) -> Result<Self, ConversionError> {
        self.rank()?;
        let e = if self.is_zero() {
            Context::DEFAULT.etiny()
        } else {
            self.adjusted().max(-MAX_EXPONENT) - WIDTH
        };
        Ok(Self::finite(false, BigUint::ONE, e))
    }
    fn try_spacing_up(&self) -> Result<Self, ConversionError> {
        Ok(self.try_next_up_by(1)? - self)
    }
    fn try_spacing_down(&self) -> Result<Self, ConversionError> {
        Ok(self - self.try_next_down_by(1)?)
    }
    fn try_ulp_distance(&self, b: &Self) -> Result<Ulps, ConversionError> {
        Ok(Ulps::from(self.rank()?.abs_diff(b.rank()?)))
    }
    fn try_next_up_by(&self, n: u128) -> Result<Self, ConversionError> {
        self.jump(Ulps::from(n), false)
    }
    fn try_next_down_by(&self, n: u128) -> Result<Self, ConversionError> {
        self.jump(Ulps::from(n), true)
    }
    fn try_next_up_by_wide(&self, n: Ulps) -> Result<Self, ConversionError> {
        self.jump(n, false)
    }
    fn try_next_down_by_wide(&self, n: Ulps) -> Result<Self, ConversionError> {
        self.jump(n, true)
    }
}

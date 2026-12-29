//! Indexed zeros of Ai and Bi on the negative real axis.

use super::{Context, Decimal, bounds, initial};
use crate::math::zeros;

/// Half-unit cells from the origin toward −32. In t = −x the
/// equation is y″ + t y = 0. Consecutive zeros in this range are
/// separated by at least π/√32, strictly more than half a unit.
fn grid() -> impl Iterator<Item = Decimal> {
    (0..=64).map(|i| Decimal::new(-5 * i, 1))
}

impl Context {
    /// The kth negative zero of [`Self::airy_ai`], counted from zero
    /// toward negative infinity. The index starts at one.
    ///
    /// Supports 1 ≤ k ≤ 38 and 1 through 34 requested digits.
    /// Index zero signals [`crate::Status::INVALID_OPERATION`].
    /// Exceeding a work limit or failing to certify a sign or rounding
    /// returns quiet NaN with [`crate::Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::Context;
    /// let mut cx = Context::new(10)?;
    /// assert_eq!(cx.airy_ai_zero(1).to_string(), "-2.338107410");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn airy_ai_zero(&mut self, k: u32) -> Decimal {
        self.airy_zero(k, false)
    }

    /// The kth negative zero of [`Self::airy_bi`] for 1 ≤ k ≤ 39. Other
    /// work limits match [`Self::airy_ai_zero`].
    ///
    /// ```
    /// use numkit::Context;
    /// let mut cx = Context::new(10)?;
    /// assert_eq!(cx.airy_bi_zero(1).to_string(), "-1.173713223");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn airy_bi_zero(&mut self, k: u32) -> Decimal {
        self.airy_zero(k, true)
    }

    /// Use one pair of initial bounds for all probes. Refine on
    /// negative arguments so directed rounding applies to the root.
    fn airy_zero(&mut self, k: u32, bi: bool) -> Decimal {
        if k == 0 {
            return self.invalid();
        }
        let last = if bi { 39 } else { 38 };
        if k > last || self.p > 34 || self.exact {
            return self.limit();
        }
        let Some(data) = initial(bi) else {
            return self.limit();
        };
        let sample = |x: &Decimal, p| zeros::signed(p, |q| bounds(x, bi, q, &data));
        let Some((y, flags)) = zeros::refine(self, k, grid(), sample) else {
            return self.limit();
        };
        self.raise(flags);
        y
    }
}

#[cfg(test)]
mod tests {
    use super::{Decimal, bounds, grid, initial, zeros};

    #[test]
    fn full_sign_grid() -> Result<(), &'static str> {
        for (bi, expected) in [(false, 38), (true, 39)] {
            let data = initial(bi).ok_or("initial data")?;
            let mut negative = false;
            let mut changes = 0;
            let mut last = Decimal::ZERO;
            for x in grid() {
                let y = zeros::signed(40, |p| bounds(&x, bi, p, &data)).ok_or("grid sign")?;
                if x.is_zero() {
                    assert!(!y.neg);
                } else {
                    assert!(x < last);
                }
                changes += i32::from(y.neg != negative);
                negative = y.neg;
                last = x;
            }
            assert_eq!(last, Decimal::from(-32));
            assert_eq!(changes, expected);
        }
        Ok(())
    }
}

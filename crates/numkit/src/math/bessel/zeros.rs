//! Positive zeros of integer-order Bessel J on the scalar series domain.

use super::{Context, Decimal, series};
use crate::math::zeros;

/// Undo the positive power-of-ten scaling for interpolation.
fn sample(x: &Decimal, m: u32, p: usize) -> Option<Decimal> {
    let mut y = zeros::signed(p, |p| {
        let (lo, hi, _) = series(x, m, false, p)?;
        Some((lo, hi))
    })?;
    y.exp += x.adjusted() * i64::from(m);
    Some(y)
}

/// Right ends of the cells, including the shorter final cell [63,64].
fn grid() -> impl Iterator<Item = i32> {
    (3..=63).step_by(2).chain([64])
}

impl Context {
    /// The kth strictly positive zero of [`Self::bessel_j`] of order n.
    /// Indices start at one. Zero at the origin is always excluded.
    /// Negative orders have the same positive zeros as positive orders.
    ///
    /// Requires |n| ≤ 8, 1 ≤ k ≤ 16 and 1 through 34 requested digits.
    /// Index zero signals [`crate::Status::INVALID_OPERATION`]. Unsupported
    /// sizes, unresolved signs or rounding and exhausted work return
    /// quiet NaN with [`crate::Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::Context;
    /// let mut cx = Context::new(10)?;
    /// assert_eq!(cx.bessel_j_zero(0, 1).to_string(), "2.404825558");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn bessel_j_zero(&mut self, n: i32, k: u32) -> Decimal {
        if k == 0 {
            return self.invalid();
        }
        let m = n.unsigned_abs();
        if m > 8 || k > 16 || self.p > 34 || self.exact {
            return self.limit();
        }
        let points = core::iter::once(Decimal::ONE).chain(grid().map(Decimal::from));
        let Some((y, flags)) = zeros::refine(self, k, points, |x, p| sample(x, m, p)) else {
            return self.limit();
        };
        self.raise(flags);
        y
    }
}

#[cfg(test)]
mod tests {
    use super::{Decimal, grid, sample};

    #[test]
    fn full_sign_grid() -> Result<(), &'static str> {
        let mut total = 0;
        for m in 0..=8 {
            let mut previous = sample(&Decimal::ONE, m, 40).ok_or("first sign")?;
            assert!(!previous.neg);
            let mut count = 0;
            let mut last = 1;
            for x in grid() {
                let right = sample(&Decimal::from(x), m, 40).ok_or("grid sign")?;
                let change = previous.neg != right.neg;
                if x == 64 {
                    assert_eq!(change, m % 2 == 1);
                }
                count += u32::from(change);
                last = x;
                previous = right;
            }
            assert_eq!(last, 64);
            assert_eq!(count, 20 - m / 2);
            total += count;
        }
        assert_eq!(total, 164);
        Ok(())
    }
}

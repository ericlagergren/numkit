//! Positive zeros of integer-order Bessel J on the scalar series domain.

use super::{Context, Decimal, series};
use crate::math::zeros;

/// Undo the positive power-of-ten scaling for interpolation.
fn sample(x: &Decimal, m: u32, p: usize) -> Option<Decimal> {
    let mut y = zeros::signed(p, |p| {
        let (lo, hi, _) = series(x, m, false, 64, p)?;
        Some((lo, hi))
    })?;
    y.exp += x.adjusted() * i64::from(m);
    Some(y)
}

/// Largest |n| for each one-based index on (0,64]. Checked against
/// the full grid without skipping any initial cells in the unit test.
const LAST_ORDER: [u32; 20] = [
    56, 51, 46, 42, 39, 35, 32, 29, 26, 24, 21, 19, 16, 14, 11, 9, 7, 5, 3, 1,
];

/// For m > 0, (x Jₘ′)′ = (m²/x − x) Jₘ keeps x Jₘ′ positive until
/// at least m. Start at the last odd point at or below m, or at 1.
fn grid(m: u32) -> impl Iterator<Item = u32> {
    let start = m.max(1);
    let odd = start - u32::from(start.is_multiple_of(2));
    (odd..=63).step_by(2).chain([64])
}

impl Context {
    /// The kth strictly positive zero of [`Self::bessel_j`] of order n.
    /// Indices start at one. Zero at the origin is always excluded.
    /// Negative orders have the same positive zeros as positive orders.
    ///
    /// Supports the zeros in (0,64] at 1 through 34 requested digits.
    /// For k = 1 through 20, the largest supported |n| is respectively
    /// 56, 51, 46, 42, 39, 35, 32, 29, 26, 24, 21, 19, 16, 14, 11, 9, 7, 5, 3, 1.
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
        let last = usize::try_from(k - 1).ok().and_then(|i| LAST_ORDER.get(i));
        if last.is_none_or(|&max| m > max) || self.p > 34 || self.exact {
            return self.limit();
        }
        let points = grid(m).map(Decimal::from);
        let Some((y, flags)) = zeros::refine(self, k, points, |x, p| sample(x, m, p)) else {
            return self.limit();
        };
        self.raise(flags);
        y
    }
}

#[cfg(test)]
mod tests {
    use super::{Decimal, LAST_ORDER, grid, sample};

    #[test]
    fn full_sign_grid() -> Result<(), &'static str> {
        let mut total = 0;
        for m in 0..=64 {
            let mut previous = sample(&Decimal::ONE, m, 40).ok_or("first sign")?;
            assert!(!previous.neg);
            let mut count = 0;
            let first = grid(m).next().ok_or("first point")?;
            assert!(first <= m.max(1));
            let mut last = 1;
            for x in grid(0).skip(1) {
                let right = sample(&Decimal::from(x), m, 40).ok_or("grid sign")?;
                let change = previous.neg != right.neg;
                if x <= m {
                    assert!(!right.neg);
                }
                if x == 64 && m <= 8 {
                    assert_eq!(change, m % 2 == 1);
                }
                count += u32::from(change);
                last = x;
                previous = right;
            }
            assert_eq!(last, 64);
            assert!(count <= LAST_ORDER.len() as u32);
            for (i, &last_order) in LAST_ORDER.iter().enumerate() {
                assert_eq!(i < count as usize, m <= last_order, "m={m} k={}", i + 1);
            }
            total += count;
        }
        assert_eq!(total, 506);
        Ok(())
    }
}

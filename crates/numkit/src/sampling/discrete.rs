//! Categorical draws and sampling without replacement.

use super::{ConversionError, Pcg32};

/// A distribution over indices, with probabilities proportional to
/// nonnegative integer weights. Each draw samples with replacement.
///
/// Construction stores inclusive cumulative weights in caller-owned
/// scratch. It takes O(n) time. A draw uses one bounded random draw
/// followed by O(log n) comparisons. No heap storage is needed.
///
/// ```
/// use numkit::sampling::{Categorical, Pcg32};
/// let mut rng = Pcg32::new(42, 54)?;
/// let mut scratch = [0; 3];
/// let distribution = Categorical::new(&[2, 0, 3], &mut scratch)?;
/// assert_eq!(distribution.total_weight(), 5);
/// for _ in 0..100 {
///     assert!(matches!(distribution.draw(&mut rng), 0 | 2));
/// }
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Clone, Debug)]
pub struct Categorical<'a> {
    /// Inclusive sums, ending at total.
    cumulative: &'a [u32],
    /// The positive sum of all weights.
    total: u32,
}

impl<'a> Categorical<'a> {
    /// Reserve one scratch slot per weight. Extra slots are untouched.
    /// The input weights can be discarded after construction.
    ///
    /// # Errors
    ///
    /// An empty slice or all-zero weights give [`ConversionError::Invalid`].
    /// A total greater than [`u32::MAX`] or a short scratch buffer gives
    /// [`ConversionError::Range`]. All errors leave scratch untouched.
    pub fn new(weights: &[u32], scratch: &'a mut [u32]) -> Result<Self, ConversionError> {
        let cumulative = scratch
            .get_mut(..weights.len())
            .ok_or(ConversionError::Range)?;
        let total = weights
            .iter()
            .try_fold(0u32, |sum, &w| sum.checked_add(w))
            .ok_or(ConversionError::Range)?;
        if total == 0 {
            return Err(ConversionError::Invalid);
        }
        let mut sum = 0;
        for (slot, &weight) in cumulative.iter_mut().zip(weights) {
            // All weights are nonnegative, so no prefix exceeds total.
            sum += weight;
            *slot = sum;
        }
        Ok(Self { cumulative, total })
    }

    /// Sum of all weights, also the exclusive bound on the random draw.
    pub const fn total_weight(&self) -> u32 {
        self.total
    }

    /// Sample an index using one bounded draw with the original total.
    /// This also applies when only one weight is positive. Zero-weight
    /// entries are never returned.
    pub fn draw(&self, rng: &mut Pcg32) -> usize {
        // Skip every prefix at or below the ticket. Equal consecutive
        // prefixes therefore give no tickets to zero-weight categories.
        let ticket = rng.draw_below(self.total);
        self.cumulative.partition_point(|&end| end <= ticket)
    }
}

impl Pcg32 {
    /// Select `count` distinct positions in uniformly random order under
    /// the independent uniform word model. Returns the selected prefix and
    /// the remainder, both borrowing `values`. Equal values at different
    /// positions are distinct candidates. The remainder keeps every
    /// unselected element but may change their order.
    ///
    /// Partial Fisher–Yates takes constant auxiliary space and at most
    /// `count` swaps. Each step uses one bounded draw from the remaining
    /// positions, except that a final singleton requires no draw.
    ///
    /// ```
    /// use numkit::sampling::Pcg32;
    /// let mut rng = Pcg32::new(42, 54)?;
    /// let mut values = ['a', 'b', 'c', 'd'];
    /// let (selected, remaining) = rng.sample_without_replacement(&mut values, 2)?;
    /// assert_eq!(selected.len(), 2);
    /// assert!(selected.iter().all(|x| !remaining.contains(x)));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// A count above the length gives [`ConversionError::Invalid`].
    /// A length above [`u32::MAX`] gives [`ConversionError::Range`].
    /// Neither the stream nor the input slice changes on error.
    pub fn sample_without_replacement<'a, T>(
        &mut self,
        values: &'a mut [T],
        count: usize,
    ) -> Result<(&'a mut [T], &'a mut [T]), ConversionError> {
        let n = values.len();
        if count > n {
            return Err(ConversionError::Invalid);
        }
        if n > u32::MAX as usize {
            return Err(ConversionError::Range);
        }
        for i in 0..count.min(n.saturating_sub(1)) {
            // 2 ≤ n−i ≤ u32::MAX, hence i ≤ j < n.
            let j = i + self.draw_below((n - i) as u32) as usize;
            values.swap(i, j);
        }
        Ok(values.split_at_mut(count))
    }
}

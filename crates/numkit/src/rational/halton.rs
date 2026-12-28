//! Reproducible Halton points using exact radical inverses.

use core::{iter::FusedIterator, slice};

use super::{ConversionError, Rational128};

/// The first 64 primes, in coordinate order.
const BASES: [u16; 64] = [
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
    101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193,
    197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307,
    311,
];

/// An unscrambled Halton sequence for quasi-Monte Carlo sampling.
///
/// Points have one to 64 coordinates in [0, 1). Each coordinate uses
/// the next prime base starting with two. Index zero gives the origin.
/// Start at one to omit the origin. The last index is [`u64::MAX`].
/// Each [`HaltonPoint`] lazily yields exact [`Rational128`] coordinates.
/// Neither iterator allocates.
///
/// Higher prime bases can exhibit strong correlations for short prefixes.
/// The sequence is deterministic and provides no independent sampling or
/// statistical error estimate.
///
/// ```
/// use numkit::{Halton,Rational128 as R};
/// let mut sequence = Halton::new(2, 1)?;
/// let mut first = sequence.next().ok_or("sequence exhausted")?;
/// assert_eq!(first.index(),1);
/// assert_eq!(first.next(),Some(R::new(1,2)?));
/// assert_eq!(first.next(),Some(R::new(1,3)?));
/// // Random access does not move the stream.
/// assert_eq!(sequence.point_at(4).next(),Some(R::new(1,8)?));
/// assert_eq!(sequence.next().map(|p|p.index()),Some(2));
/// # Ok::<(),Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Debug)]
pub struct Halton {
    /// Nonempty prefix of the prime table.
    bases: &'static [u16],
    /// Absolute next index, absent after the final point.
    next: Option<u64>,
}

impl Halton {
    /// Number of available prime bases.
    pub const MAX_DIMENSION: usize = BASES.len();

    /// Start with the point at absolute index `start`.
    ///
    /// # Errors
    ///
    /// A zero dimension count gives [`ConversionError::Invalid`]. More than
    /// [`Self::MAX_DIMENSION`] gives [`ConversionError::Range`].
    pub const fn new(dimensions: usize, start: u64) -> Result<Self, ConversionError> {
        if dimensions == 0 {
            return Err(ConversionError::Invalid);
        }
        let Some((bases, _)) = BASES.split_at_checked(dimensions) else {
            return Err(ConversionError::Range);
        };
        Ok(Self {
            bases,
            next: Some(start),
        })
    }

    /// Number of coordinates in each point.
    pub const fn dimensions(&self) -> usize {
        self.bases.len()
    }

    /// Read a point at any absolute index without advancing the stream,
    /// even after exhaustion. No earlier points are evaluated.
    pub fn point_at(&self, index: u64) -> HaltonPoint {
        HaltonPoint {
            index,
            bases: self.bases.iter(),
        }
    }
}

impl Iterator for Halton {
    type Item = HaltonPoint;

    fn next(&mut self) -> Option<Self::Item> {
        let index = self.next?;
        self.next = index.checked_add(1);
        Some(self.point_at(index))
    }

    fn nth(&mut self, n: usize) -> Option<Self::Item> {
        let index = self.next.take()?;
        self.next = index.checked_add(u64::try_from(n).ok()?);
        self.next()
    }

    fn last(self) -> Option<Self::Item> {
        self.next.map(|_| self.point_at(u64::MAX))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let Some(next) = self.next else {
            return (0, Some(0));
        };
        // The complete stream contains 2^64 points, one more than
        // usize::MAX on 64-bit systems.
        let remaining = u128::from(u64::MAX - next) + 1;
        match usize::try_from(remaining) {
            Ok(count) => (count, Some(count)),
            Err(_) => (usize::MAX, None),
        }
    }
}

impl FusedIterator for Halton {}

/// Coordinates of a single point in a [`Halton`] sequence.
///
/// The first coordinate is the radical inverse in base two, the second
/// in base three, then five, seven and so on. A coordinate takes at most
/// 64 base digits to compute. Skipping dimensions omits their computation.
#[derive(Clone, Debug)]
pub struct HaltonPoint {
    /// Absolute index of this point in the sequence.
    index: u64,
    /// Remaining coordinates, represented by their bases.
    bases: slice::Iter<'static, u16>,
}

impl HaltonPoint {
    /// Absolute point index, independent of the remaining coordinates.
    pub const fn index(&self) -> u64 {
        self.index
    }
}

impl Iterator for HaltonPoint {
    type Item = Rational128;

    fn next(&mut self) -> Option<Self::Item> {
        self.bases
            .next()
            .map(|&base| radical_inverse(self.index, base))
    }

    fn nth(&mut self, n: usize) -> Option<Self::Item> {
        self.bases
            .nth(n)
            .map(|&base| radical_inverse(self.index, base))
    }

    fn last(mut self) -> Option<Self::Item> {
        self.next_back()
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        self.bases.size_hint()
    }
}

impl DoubleEndedIterator for HaltonPoint {
    fn next_back(&mut self) -> Option<Self::Item> {
        self.bases
            .next_back()
            .map(|&base| radical_inverse(self.index, base))
    }

    fn nth_back(&mut self, n: usize) -> Option<Self::Item> {
        self.bases
            .nth_back(n)
            .map(|&base| radical_inverse(self.index, base))
    }
}

impl ExactSizeIterator for HaltonPoint {}
impl FusedIterator for HaltonPoint {}

/// Reverse the base-b digits across the radix point. For a positive
/// k-digit index i, the denominator b^k ≤ b·i < 2^73. The numerator
/// is smaller. Its last digit is the nonzero leading digit of i, so
/// it is coprime to b^k for a prime b. Index zero gives 0/1 directly.
const fn radical_inverse(mut index: u64, base: u16) -> Rational128 {
    let mut n = 0i128;
    let mut d = 1u128;
    let b = base as u64;
    while index != 0 {
        n = n * b as i128 + (index % b) as i128;
        d *= b as u128;
        index /= b;
    }
    Rational128 { n, d }
}

//! Reproducible Halton points using exact radical inverses.

use core::iter::FusedIterator;

use super::{ConversionError, Rational128};

/// The first 64 primes, in coordinate order.
const BASES: [u16; 64] = [
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
    101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193,
    197, 199, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307,
    311,
];

/// Exact number of primes representable in `u64`, π(2⁶⁴) (OEIS A007053).
const MAX_U64_PRIMES: u64 = 425_656_284_035_217_743;

/// An unscrambled Halton sequence for quasi-Monte Carlo sampling.
///
/// Points have one or more coordinates in [0, 1). Each coordinate uses
/// the next prime base starting with two, using the built-in 64-prime table
/// first and generating higher primes dynamically. Index zero gives the origin.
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
    /// Positive number of coordinates per point.
    dimensions: usize,
    /// Absolute next index, absent after the final point.
    next: Option<u64>,
}

impl Halton {
    /// Former dimension limit, retained for source compatibility.
    /// [`Self::new`] accepts larger dimensions.
    pub const MAX_DIMENSION: usize = BASES.len();

    /// Start with the point at absolute index `start`.
    ///
    /// # Errors
    ///
    /// A zero dimension count gives [`ConversionError::Invalid`]. A dimension
    /// count whose prime base exceeds `u64` gives [`ConversionError::Range`].
    pub const fn new(dimensions: usize, start: u64) -> Result<Self, ConversionError> {
        if dimensions == 0 {
            return Err(ConversionError::Invalid);
        }
        if dimensions as u128 > MAX_U64_PRIMES as u128 {
            return Err(ConversionError::Range);
        }
        Ok(Self {
            dimensions,
            next: Some(start),
        })
    }

    /// Number of coordinates in each point.
    pub const fn dimensions(&self) -> usize {
        self.dimensions
    }

    /// Read a point at any absolute index without advancing the stream,
    /// even after exhaustion. No earlier points are evaluated.
    pub const fn point_at(&self, index: u64) -> HaltonPoint {
        HaltonPoint {
            index,
            front: 0,
            back: self.dimensions,
            front_prime: 0,
            back_prime: 0,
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
    /// Next 0-based coordinate index from the front.
    front: usize,
    /// Exclusive 0-based coordinate index at the back.
    back: usize,
    /// Prime base at `front - 1` once `front > BASES.len()`, else 0.
    front_prime: u64,
    /// Prime base at `back` once initialized for `back >= BASES.len()`, else 0.
    back_prime: u64,
}

impl HaltonPoint {
    /// Absolute point index, independent of the remaining coordinates.
    pub const fn index(&self) -> u64 {
        self.index
    }

    /// Prime at 0-based `target` using the table when possible or stepping
    /// forward from `front_prime` / the end of `BASES`.
    fn prime_forward(&mut self, target: usize) -> Option<u64> {
        if let Some(&base) = BASES.get(target) {
            self.front = target + 1;
            return Some(u64::from(base));
        }
        let (mut steps, mut p) = if self.front <= BASES.len() {
            (target - (BASES.len() - 1), u64::from(*BASES.last()?))
        } else {
            (target - (self.front - 1), self.front_prime)
        };
        while steps > 0 {
            p = next_prime(p)?;
            steps -= 1;
        }
        self.front = target + 1;
        self.front_prime = p;
        Some(p)
    }
}

impl Iterator for HaltonPoint {
    type Item = Rational128;

    fn next(&mut self) -> Option<Self::Item> {
        if self.front >= self.back {
            return None;
        }
        let target = self.front;
        let base = self.prime_forward(target)?;
        Some(radical_inverse(self.index, base))
    }

    fn nth(&mut self, n: usize) -> Option<Self::Item> {
        let remaining = self.back - self.front;
        if n >= remaining {
            self.front = self.back;
            return None;
        }
        let target = self.front + n;
        let base = self.prime_forward(target)?;
        Some(radical_inverse(self.index, base))
    }

    fn last(mut self) -> Option<Self::Item> {
        self.next_back()
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let remaining = self.back - self.front;
        (remaining, Some(remaining))
    }
}

impl DoubleEndedIterator for HaltonPoint {
    fn next_back(&mut self) -> Option<Self::Item> {
        self.nth_back(0)
    }

    fn nth_back(&mut self, n: usize) -> Option<Self::Item> {
        let remaining = self.back - self.front;
        if n >= remaining {
            self.back = self.front;
            return None;
        }
        let target = self.back - 1 - n;
        if let Some(&base) = BASES.get(target) {
            self.back = target;
            return Some(radical_inverse(self.index, u64::from(base)));
        }
        let p = if self.back_prime == 0 {
            let (start_pos, mut p) = if self.front > BASES.len() {
                (self.front - 1, self.front_prime)
            } else {
                (BASES.len() - 1, u64::from(*BASES.last()?))
            };
            for _ in start_pos..target {
                p = next_prime(p)?;
            }
            p
        } else {
            let mut p = self.back_prime;
            for _ in 0..=n {
                p = prev_prime(p);
            }
            p
        };
        self.back = target;
        self.back_prime = p;
        Some(radical_inverse(self.index, p))
    }
}

impl ExactSizeIterator for HaltonPoint {}
impl FusedIterator for HaltonPoint {}

/// Modular exponentiation `(base^exp) % modulus` for `modulus >= 2`.
const fn mod_pow(base: u64, mut exp: u64, modulus: u64) -> u64 {
    let m = modulus as u128;
    let mut res = 1u128;
    let mut b = (base as u128) % m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = (res * b) % m;
        }
        b = (b * b) % m;
        exp >>= 1;
    }
    res as u64
}

/// Miller-Rabin witness test for odd `n > 2` with `n - 1 = d * 2^s`.
const fn mr_witness(a: u64, n: u64, d: u64, s: u32) -> bool {
    if a.is_multiple_of(n) {
        return true;
    }
    let mut x = mod_pow(a, d, n);
    if x == 1 || x == n - 1 {
        return true;
    }
    let m = n as u128;
    let mut r = 1u32;
    while r < s {
        x = ((x as u128 * x as u128) % m) as u64;
        if x == n - 1 {
            return true;
        }
        r += 1;
    }
    false
}

/// Deterministic primality test for all `u64` using small prime divisors and
/// the 7-base Miller-Rabin witness set exact below 2⁶⁴.
const fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2
        || n == 3
        || n == 5
        || n == 7
        || n == 11
        || n == 13
        || n == 17
        || n == 19
        || n == 23
        || n == 29
        || n == 31
        || n == 37
    {
        return true;
    }
    if n.is_multiple_of(2)
        || n.is_multiple_of(3)
        || n.is_multiple_of(5)
        || n.is_multiple_of(7)
        || n.is_multiple_of(11)
        || n.is_multiple_of(13)
        || n.is_multiple_of(17)
        || n.is_multiple_of(19)
        || n.is_multiple_of(23)
        || n.is_multiple_of(29)
        || n.is_multiple_of(31)
        || n.is_multiple_of(37)
    {
        return false;
    }
    if n < 41 * 41 {
        return true;
    }
    let s = (n - 1).trailing_zeros();
    let d = (n - 1) >> s;
    mr_witness(2, n, d, s)
        && mr_witness(325, n, d, s)
        && mr_witness(9375, n, d, s)
        && mr_witness(28178, n, d, s)
        && mr_witness(450775, n, d, s)
        && mr_witness(9780504, n, d, s)
        && mr_witness(1795265022, n, d, s)
}

/// Next prime strictly above `p` for `p >= 5`.
const fn next_prime(mut p: u64) -> Option<u64> {
    let mut step = if p % 6 == 1 { 4 } else { 2 };
    loop {
        let Some(candidate) = p.checked_add(step) else {
            return None;
        };
        p = candidate;
        if is_prime(p) {
            return Some(p);
        }
        step = 6 - step;
    }
}

/// Previous prime strictly below `p` for `p > 311`.
const fn prev_prime(mut p: u64) -> u64 {
    let mut step = if p % 6 == 1 { 2 } else { 4 };
    loop {
        p -= step;
        if is_prime(p) {
            return p;
        }
        step = 6 - step;
    }
}

/// Reverse the base-b digits across the radix point. For a positive
/// k-digit index i, the denominator b^k ≤ b·i < 2¹²⁸ and the numerator
/// fits in `i128` (< 2¹²⁶) for every `u64` prime b. Its last digit is the
/// nonzero leading digit of i, so it is coprime to b^k for a prime b.
/// Index zero gives 0/1 directly.
const fn radical_inverse(mut index: u64, base: u64) -> Rational128 {
    let mut n = 0i128;
    let mut d = 1u128;
    while index != 0 {
        n = n * base as i128 + (index % base) as i128;
        d *= base as u128;
        index /= base;
    }
    Rational128 { n, d }
}

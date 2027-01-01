//! Deterministic pseudorandom sampling for simulation.
//!
//! The [`Pcg32`] word stream and discrete draws need no allocation
//! or platform entropy. The `alloc` feature adds continuous variates.
//! Reproduce simulations with explicit seeds and streams. Never use
//! this generator for security-sensitive randomness.

use crate::{ConversionError, Rational64};

#[cfg(feature = "stats")]
mod continuous;
mod discrete;
pub use discrete::Categorical;

/// Multiplier of the PCG 64-bit linear congruential transition.
const MULTIPLIER: u64 = 6364136223846793005;

/// A reproducible PCG XSH RR 64/32 generator for simulations.
///
/// Each step uses the previous 64-bit state to emit a 32-bit word via a
/// variable rotation. The odd increment selects one of 2⁶³ streams. Each
/// has period 2⁶⁴ steps. Distinct stream selectors do not guarantee
/// statistical independence. Cloning copies the exact stream position.
///
/// The [PCG reference example](https://www.pcg-random.org/using-pcg-c-basic.html)
/// uses seed 42 and stream 54. Its first words are
///
/// ```
/// use numkit::sampling::Pcg32;
/// let mut rng = Pcg32::new(42, 54)?;
/// assert_eq!(rng.next_u32(), 0xa15c_02b7);
/// assert_eq!(rng.next_u32(), 0x7b47_f409);
/// assert_eq!(rng.next_u32(), 0xba1d_3330);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// With the `rand` feature this also implements `rand::TryRng` with
/// infallible methods. Its reproducibility guarantees cover these raw
/// words and the sampling methods here. External distributions may change
/// how many words they consume.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Pcg32 {
    /// Current state immediately before the next word.
    state: u64,
    /// Twice the stream selector plus one.
    increment: u64,
}

impl Pcg32 {
    /// Initialize with a 64-bit seed and 63-bit stream selector.
    /// Start by stepping from zero, then add the seed
    /// modulo 2⁶⁴ and step again. Discard both initialization outputs.
    ///
    /// # Errors
    ///
    /// A stream selector above 2⁶³ − 1 gives [`ConversionError::Range`].
    pub const fn new(seed: u64, stream: u64) -> Result<Self, ConversionError> {
        if stream > u64::MAX / 2 {
            return Err(ConversionError::Range);
        }
        let increment = 2 * stream + 1;
        let mut rng = Self {
            state: increment.wrapping_add(seed),
            increment,
        };
        rng.step();
        Ok(rng)
    }

    /// Return the stream selector supplied at construction.
    pub const fn stream(&self) -> u64 {
        self.increment >> 1
    }

    /// Apply one affine state transition modulo 2⁶⁴.
    const fn step(&mut self) {
        self.state = self
            .state
            .wrapping_mul(MULTIPLIER)
            .wrapping_add(self.increment);
    }

    /// Return one 32-bit output word and advance one step.
    pub const fn next_u32(&mut self) -> u32 {
        let x = self.state;
        self.step();
        let word = (((x >> 18) ^ x) >> 27) as u32;
        word.rotate_right((x >> 59) as u32)
    }

    /// Return two consecutive words, least significant word first.
    pub const fn next_u64(&mut self) -> u64 {
        let low = self.next_u32() as u64;
        low | ((self.next_u32() as u64) << 32)
    }

    /// Write consecutive words in little-endian order, dropping the
    /// unused bytes of a partial final word. An empty fill consumes none.
    pub fn fill_bytes(&mut self, bytes: &mut [u8]) {
        for block in bytes.chunks_mut(4) {
            for (slot, byte) in block.iter_mut().zip(self.next_u32().to_le_bytes()) {
                *slot = byte;
            }
        }
    }

    /// Skip exactly `delta` raw 32-bit words in at most 64 iterations.
    /// Count every rejected word when replaying bounded draws.
    pub const fn advance(&mut self, mut delta: u64) {
        let mut multiplier = MULTIPLIER;
        let mut increment = self.increment;
        while delta != 0 {
            if delta & 1 != 0 {
                self.state = multiplier.wrapping_mul(self.state).wrapping_add(increment);
            }
            // Squaring x ↦ mx + c gives m²x + (m+1)c.
            increment = increment.wrapping_mul(multiplier.wrapping_add(1));
            multiplier = multiplier.wrapping_mul(multiplier);
            delta >>= 1;
        }
    }

    /// Draw an exact value in [0, 1) from a grid of 2³² points.
    /// Consumes one word, returning that word divided by 2³².
    pub const fn unit(&mut self) -> Rational64 {
        Rational64::unit_word(self.next_u32())
    }

    /// Draw in `0..upper` without modulo bias for uniform source words.
    ///
    /// Reject words below 2³² mod upper. The remaining consecutive
    /// values contain the same count of every residue. This takes
    /// fewer than two words on average under the independent uniform
    /// model, with no fixed retry count. An upper bound of one consumes
    /// exactly one word.
    ///
    /// # Errors
    ///
    /// Zero gives [`ConversionError::Invalid`] without consuming a word.
    pub const fn sample_below(&mut self, upper: u32) -> Result<u32, ConversionError> {
        if upper == 0 {
            return Err(ConversionError::Invalid);
        }
        Ok(self.draw_below(upper))
    }

    /// Rejection sampling after the caller has checked a positive bound.
    const fn draw_below(&mut self, upper: u32) -> u32 {
        let threshold = upper.wrapping_neg() % upper;
        loop {
            let word = self.next_u32();
            if word >= threshold {
                return word % upper;
            }
        }
    }

    /// Return true with probability `numerator / denominator` under the
    /// independent uniform word model. Probabilities zero and one consume
    /// no words. Interior ratios use one call to [`Self::sample_below`]
    /// with the supplied denominator, without reducing the ratio.
    ///
    /// # Errors
    ///
    /// A zero denominator gives [`ConversionError::DivisionByZero`] and
    /// a numerator above the denominator gives [`ConversionError::Invalid`].
    /// Both leave the stream unchanged.
    pub const fn bernoulli(
        &mut self,
        numerator: u32,
        denominator: u32,
    ) -> Result<bool, ConversionError> {
        if denominator == 0 {
            return Err(ConversionError::DivisionByZero);
        }
        if numerator > denominator {
            return Err(ConversionError::Invalid);
        }
        if numerator == 0 || numerator == denominator {
            return Ok(numerator != 0);
        }
        Ok(self.draw_below(denominator) < numerator)
    }
}

#[cfg(feature = "rand")]
impl rand::TryRng for Pcg32 {
    type Error = core::convert::Infallible;

    fn try_next_u32(&mut self) -> Result<u32, Self::Error> {
        Ok(self.next_u32())
    }

    fn try_next_u64(&mut self) -> Result<u64, Self::Error> {
        Ok(self.next_u64())
    }

    fn try_fill_bytes(&mut self, dst: &mut [u8]) -> Result<(), Self::Error> {
        self.fill_bytes(dst);
        Ok(())
    }
}

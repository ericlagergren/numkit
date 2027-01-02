//! Exact streaming products with an inline accumulator for nearby exponents.

use super::{Bin, Context, ConversionError, Decimal, Limits, Small, Total};
use crate::{
    coeff,
    limbs::{self, Limbs, Tables},
    reduction::big::{bin_key, sum_zero},
};

/// Exact sum of products of borrowed finite decimals. Neither the
/// products nor partial sums are rounded before finalization.
#[derive(Clone, Debug)]
pub struct DecimalDot {
    /// Exact partial sum and input metadata.
    state: State,
}

/// The backing accumulator before or after migration to sparse bins.
#[derive(Clone, Debug)]
enum State {
    /// One bin of inline coefficients at nearby exponents.
    Inline(Inline),
    /// Explicitly bounded streams and streams that outgrow the inline bin.
    Sparse {
        /// Partial coefficients and rounding metadata.
        total: Total,
        /// Resource limits on the accepted pairs.
        limits: Limits,
    },
}

impl Default for DecimalDot {
    fn default() -> Self {
        Self::new()
    }
}

impl DecimalDot {
    /// Start empty without limits. See [`Self::with_limits`] for
    /// untrusted inputs.
    pub const fn new() -> Self {
        Self {
            state: State::Inline(Inline::EMPTY),
        }
    }

    /// Bound the input span and the number of nonzero bins. The span
    /// runs from the finest exponent to the highest adjusted exponent,
    /// inclusive, counting zeros and canceled terms. Each bin groups
    /// 1,024 consecutive exponents, with the first centered on zero.
    /// Products count as one input at their exact exponent and precision.
    ///
    /// # Errors
    /// Rejects zero limits.
    pub const fn with_limits(max_digits: usize, max_bins: usize) -> Result<Self, ConversionError> {
        match Limits::new(max_digits, max_bins) {
            Ok(limits) => Ok(Self {
                state: State::Sparse {
                    total: Total::new(),
                    limits,
                },
            }),
            Err(err) => Err(err),
        }
    }

    /// Accepted pairs, including zeros.
    pub const fn len(&self) -> u64 {
        match &self.state {
            State::Inline(state) => state.count,
            State::Sparse { total, .. } => total.count,
        }
    }

    /// Whether the next input would be the first.
    pub const fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Number of exponent bins holding nonzero coefficients.
    pub fn occupied_bins(&self) -> usize {
        match &self.state {
            State::Inline(state) => usize::from(state.banks[0] != state.banks[1]),
            State::Sparse { total, .. } => total.occupied(),
        }
    }

    /// Add the exact product of two finite values.
    ///
    /// # Errors
    /// Rejects nonfinite inputs, count overflow and resource exhaustion without mutation.
    #[inline]
    pub fn add_product(&mut self, a: &Decimal, b: &Decimal) -> Result<(), ConversionError> {
        if !a.is_finite() || !b.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if let State::Inline(state) = &mut self.state
            && state.try_add(a, b)?
        {
            return Ok(());
        }
        self.add_sparse(a, b)
    }

    /// Add a finite pair to sparse bins, migrating after successful insertion.
    fn add_sparse(&mut self, a: &Decimal, b: &Decimal) -> Result<(), ConversionError> {
        /// Check the minimum product length before multiplying.
        fn add(
            total: &mut Total,
            limits: Limits,
            a: &Decimal,
            b: &Decimal,
        ) -> Result<(), ConversionError> {
            // A nonzero product has at least m+n-1 digits.
            if !a.is_zero()
                && !b.is_zero()
                && (a.precision() as u64).saturating_add((b.precision() - 1) as u64) > limits.digits
            {
                return Err(ConversionError::Range);
            }
            let term = Decimal::raw(a.neg ^ b.neg, a.coeff.mul(&b.coeff), a.exp + b.exp);
            total.insert(&term, limits.digits, limits.capacity)
        }

        match &mut self.state {
            State::Inline(state) => {
                let mut total = state.total();
                let limits = Limits::UNBOUNDED;
                add(&mut total, limits, a, b)?;
                self.state = State::Sparse { total, limits };
                Ok(())
            }
            State::Sparse { total, limits } => add(total, *limits, a, b),
        }
    }

    /// Combine partial results exactly, leaving the source intact.
    ///
    /// # Errors
    /// Returns [`ConversionError::Range`] without mutation for count
    /// overflow or if the combined input span or union of occupied
    /// bins before cancellation exceeds the receiver's limits.
    pub fn merge(&mut self, other: &Self) -> Result<(), ConversionError> {
        if other.is_empty() {
            return Ok(());
        }
        let inline;
        let rhs = match &other.state {
            State::Inline(state) => {
                inline = state.total();
                &inline
            }
            State::Sparse { total, .. } => total,
        };
        match &mut self.state {
            State::Inline(state) => {
                let mut total = state.total();
                let limits = Limits::UNBOUNDED;
                total.merge(rhs, limits)?;
                self.state = State::Sparse { total, limits };
                Ok(())
            }
            State::Sparse { total, limits } => total.merge(rhs, *limits),
        }
    }

    /// Round once and update the context's status. The empty result
    /// is positive zero. The accumulator remains available for reuse.
    pub fn finish_round(&self, cx: &mut Context) -> Decimal {
        if let State::Inline(state) = &self.state {
            let (mag, neg) = state.difference();
            if limbs::is_zero(&mag) {
                let zero = if state.count == 0 {
                    Decimal::ZERO
                } else {
                    sum_zero(state.signs, state.low, cx.rounding)
                };
                return cx.finish(zero, false);
            }
            if state.exp == state.low {
                return cx.finish_dot_limbs(neg, mag, state.exp);
            }
        }
        self.total().round(cx)
    }

    /// Quantize directly to a signed scale with [`Context::quantize`],
    /// including its precision checks and status flags.
    pub fn finish_to(&self, scale: i64, cx: &mut Context) -> Decimal {
        self.total().quantize(scale, cx)
    }

    /// Copy or materialize the total for a reusable finalization.
    fn total(&self) -> Total {
        match &self.state {
            State::Inline(state) => state.total(),
            State::Sparse { total, .. } => total.clone(),
        }
    }
}

/// One logical bin, with separate positive and negative magnitudes.
/// Even with u64::MAX terms, each side is < 2^64 * 2^256 * 10^19 < 2^384.
#[derive(Clone, Debug)]
struct Inline {
    /// Positive and negative magnitudes in little-endian order.
    banks: [[u64; 6]; 2],
    /// Finest exponent of the terms in the banks.
    exp: i64,
    /// Coarsest exponent of the terms in the banks.
    coarsest: i64,
    /// Greatest adjusted exponent of any nonzero term in this bin.
    bin_high: i64,
    /// Finest exponent of all inputs, including zeros.
    low: i64,
    /// Greatest adjusted exponent of all inputs, including zeros.
    high: i64,
    /// Number of pairs accepted.
    count: u64,
    /// Signs of all inputs, including zeros.
    signs: u8,
}

impl Inline {
    /// Before accepting the first pair.
    const EMPTY: Self = Self {
        banks: [[0; 6]; 2],
        exp: 0,
        coarsest: 0,
        bin_high: i64::MIN,
        low: i64::MAX,
        high: i64::MIN,
        count: 0,
        signs: 0,
    };

    /// Accept a finite pair, or decline a pair requiring the sparse path.
    #[expect(
        clippy::indexing_slicing,
        reason = "successful alignment bounds the power index, and a bool indexes the two banks"
    )]
    #[inline]
    fn try_add(&mut self, a: &Decimal, b: &Decimal) -> Result<bool, ConversionError> {
        // The span of finite product exponents fits in u64.
        let count = self.count.checked_add(1).ok_or(ConversionError::Range)?;
        let neg = a.neg ^ b.neg;
        let exp = a.exp + b.exp;
        let high = match (&a.coeff, &b.coeff) {
            (Small(0), _) | (_, Small(0)) => exp,
            (Small(a), Small(b)) => {
                if !self.align(exp) {
                    return Ok(false);
                }
                let product = limbs::mul(limbs::unpair(*a), limbs::unpair(*b));
                let high = exp + limbs::digits(product, <Limbs as Tables<2>>::TEN) as i64 - 1;
                let ([a, b], [c, d]) = product;
                let (words, carry) = if exp == self.exp {
                    ([a, b, c, d], 0)
                } else {
                    limbs::scale([a, b, c, d], limbs::TEN[(exp - self.exp) as usize], 0)
                };
                let [a, b, c, d] = words;
                let bank = &mut self.banks[usize::from(neg)];
                let (sum, overflow) = limbs::add(*bank, [a, b, c, d, carry, 0], false);
                debug_assert!(!overflow);
                *bank = sum;
                self.bin_high = self.bin_high.max(high);
                high
            }
            _ => return Ok(false),
        };
        self.low = self.low.min(exp);
        self.high = self.high.max(high);
        self.count = count;
        self.signs |= 1 << u8::from(neg);
        Ok(true)
    }

    /// Align the banks for a term in this bin, or decline without mutation.
    #[expect(
        clippy::indexing_slicing,
        reason = "the span check bounds the exponent difference below TEN.len()"
    )]
    #[inline]
    fn align(&mut self, exp: i64) -> bool {
        if exp == self.exp {
            return true;
        }
        if self.bin_high != i64::MIN && bin_key(exp) != bin_key(self.exp) {
            return false;
        }
        // Bin::add starts a new coefficient after exact cancellation.
        if self.banks[0] == self.banks[1] {
            self.banks = [[0; 6]; 2];
            self.exp = exp;
            self.coarsest = exp;
            return true;
        }
        let coarsest = self.coarsest.max(exp);
        if coarsest - self.exp.min(exp) >= limbs::TEN.len() as i64 {
            return false;
        }
        self.coarsest = coarsest;
        if exp < self.exp {
            let factor = limbs::TEN[(self.exp - exp) as usize];
            for bank in &mut self.banks {
                let (scaled, carry) = limbs::scale(*bank, factor, 0);
                debug_assert_eq!(carry, 0);
                *bank = scaled;
            }
            self.exp = exp;
        }
        true
    }

    /// The exact sign and magnitude before accounting for zero inputs.
    const fn difference(&self) -> ([u64; 6], bool) {
        let [positive, negative] = self.banks;
        let (mag, neg) = limbs::sub(positive, negative, false);
        let mag = if neg {
            limbs::sub(negative, positive, false).0
        } else {
            mag
        };
        (mag, neg)
    }

    /// Materialize the exact occupied bin and all metadata without replay.
    fn total(&self) -> Total {
        let mut total = Total::new();
        total.e = self.low;
        total.high = self.high;
        total.count = self.count;
        total.signs = self.signs;
        if self.bin_high != i64::MIN {
            let (mag, neg) = self.difference();
            total.key = bin_key(self.exp);
            total.near = Bin {
                n: coeff::leaf(&mag),
                neg,
                e: self.exp,
                high: self.bin_high,
            };
        }
        total
    }
}

#[cfg(test)]
mod tests {
    //! Boundary checks for the inline representation.

    use super::{Context, ConversionError, Decimal, DecimalDot, Small, State};
    use crate::{MAX_EXPONENT, Rounding, Status};

    /// Reject overflowing updates upon reaching the inline count limit.
    #[test]
    fn inline_count_overflow_is_atomic() -> Result<(), &'static str> {
        let mut dot = DecimalDot::new();
        let State::Inline(inline) = &mut dot.state else {
            return Err("an empty unbounded dot should be inline");
        };
        // This state can be reached with u64::MAX - 1 positive zeros.
        inline.count = u64::MAX - 1;
        inline.low = 0;
        inline.high = 0;
        inline.signs = 1;
        let one = &Decimal::ONE;
        assert_eq!(dot.add_product(one, one), Ok(()));
        assert_eq!(
            dot.add_product(&Decimal::new(-10, 100), one),
            Err(ConversionError::Range)
        );

        let mut rhs = DecimalDot::new();
        assert_eq!(rhs.add_product(&Decimal::new(-10, 100), one), Ok(()));
        assert_eq!(dot.merge(&rhs), Err(ConversionError::Range));
        assert_eq!(
            dot.add_product(&Decimal::INFINITY, one),
            Err(ConversionError::NonFinite)
        );
        assert_eq!(dot.len(), u64::MAX);
        assert_eq!(dot.occupied_bins(), 1);
        assert!(matches!(dot.state, State::Inline(_)));
        let mut cx = Context::UNLIMITED;
        assert_eq!(dot.finish_round(&mut cx), *one);
        Ok(())
    }

    /// Compare binary-bank finalization with the former sparse-total path.
    #[test]
    fn finish_inline_rounding() -> Result<(), Box<dyn std::error::Error>> {
        let modes = [
            Rounding::HalfEven,
            Rounding::HalfUp,
            Rounding::HalfDown,
            Rounding::HalfCeiling,
            Rounding::HalfFloor,
            Rounding::Down,
            Rounding::Up,
            Rounding::Ceiling,
            Rounding::Floor,
            Rounding::ZeroFiveUp,
        ];
        let mut state = 1u128;
        let mut next = || {
            state = state
                .wrapping_mul(0x2360_ed05_1fc6_5da4_4385_df64_9fcc_f645)
                .wrapping_add(1);
            state
        };
        let mut streams = vec![DecimalDot::new()];
        for (exp, spread, n) in [
            (0, 0, 1),
            (-34, 0, 12),
            (-34, 5, 12),
            (-45, 19, 12),
            (-115, 19, 12),
            (MAX_EXPONENT, 0, 5),
            (-MAX_EXPONENT, 0, 5),
        ] {
            for width in [16, 19, 34, 39] {
                let mut dot = DecimalDot::new();
                for i in 0..n {
                    let limit = 10u128.checked_pow(width).unwrap_or(u128::MAX);
                    let left = Decimal::raw(i % 3 == 0, Small(next() % limit), exp);
                    let right = Decimal::raw(i % 4 == 0, Small(next() % limit), i % (spread + 1));
                    dot.add_product(&left, &right)?;
                }
                assert!(matches!(dot.state, State::Inline(_)));
                streams.push(dot);
            }
        }
        for (a, b) in [
            ("-0.000", "-0"),
            ("1.23450", "-1.2345"),
            ("-1.23500e-80", "0e-1000"),
            ("12345678901234567890123456789012345000", "0"),
            ("12345678901234567890123456789012345000", "0.00000"),
            ("99999999999999999999999999999999999999", "1"),
        ] {
            let mut dot = DecimalDot::new();
            dot.add_product(&a.parse()?, &Decimal::ONE)?;
            dot.add_product(&b.parse()?, &Decimal::ONE)?;
            streams.push(dot);
        }
        for dot in streams {
            for mode in modes {
                for p in [1, 16, 34, 38, 39, 70, 71] {
                    for mut cx in [
                        Context::UNLIMITED,
                        Context::new(p)?,
                        Context::new(p)?.with_exponents(-7, 7)?.with_clamp(true),
                    ] {
                        cx.rounding = mode;
                        cx.raise(Status::DIVISION_BY_ZERO);
                        let mut reference = cx;
                        let expected = dot.total().round(&mut reference);
                        let actual = dot.finish_round(&mut cx);
                        assert!(
                            actual.total_cmp(&expected).is_eq(),
                            "{actual:?} vs {expected:?}"
                        );
                        assert_eq!(cx.status(), reference.status());
                    }
                }
            }
        }
        Ok(())
    }
}

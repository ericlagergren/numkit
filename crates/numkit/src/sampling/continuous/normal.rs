//! Enclose a normal transform of saved words until its rounding is certain.

use alloc::collections::BTreeMap;

use super::{Context, ConversionError, Decimal, midpoint};
use crate::DecimalDot;

/// Each lower-half word identifies one exact standard score across rows.
#[derive(Default)]
pub(super) struct Scores(BTreeMap<u64, Score>);

/// The current row's signed coefficient and the best verified enclosure.
#[derive(Default)]
struct Score {
    /// Sum of factors for the word minus those for its complement.
    weight: Decimal,
    /// Seed digits used to obtain the cached bounds.
    digits: usize,
    /// Signed lower-half quantile endpoints, absent before verification.
    bounds: Option<(Decimal, Decimal)>,
}

impl Scores {
    /// Fold equal and opposite scores before taking interval products.
    /// In particular, an exactly constant row can lie on a rounding tie.
    pub(super) fn project<'a>(
        &mut self,
        mean: &Decimal,
        terms: impl IntoIterator<Item = (u64, &'a Decimal)>,
        out: &mut Context,
        limit: usize,
    ) -> Result<Decimal, ConversionError> {
        if out.precision() > limit {
            return Err(ConversionError::Range);
        }
        for score in self.0.values_mut() {
            score.weight = Decimal::ZERO;
        }
        let mut exact = Context::UNLIMITED;
        for (word, factor) in terms {
            if factor.is_zero() {
                continue;
            }
            // U(!w) = 1 − U(w), so the inverse changes sign exactly.
            let key = word.min(!word);
            let score = self.0.entry(key).or_default();
            score.weight = if word == key {
                exact.add(&score.weight, factor)
            } else {
                exact.sub(&score.weight, factor)
            };
            if !score.weight.is_finite() {
                return Err(ConversionError::Range);
            }
        }

        let mut digits = (out.precision() + 16).min(limit);
        loop {
            if let Some(value) = self.attempt(mean, out, digits)? {
                return Ok(value);
            }
            if digits == limit {
                return Err(ConversionError::Range);
            }
            // Double the full forward grid 2(d + 48). Doubling only
            // the seed can leave a nearly resolved row one trial short.
            digits = (2 * digits + 48).min(limit);
        }
    }

    /// Exact products and sums preserve the enclosing inequalities even
    /// through cancellation. Nearest-even rounding is monotone, so equal
    /// rounded endpoints certify every value between them.
    fn attempt(
        &mut self,
        mean: &Decimal,
        out: &mut Context,
        digits: usize,
    ) -> Result<Option<Decimal>, ConversionError> {
        let mut lo = DecimalDot::new();
        let mut hi = DecimalDot::new();
        if !mean.is_zero() {
            lo.add_product(mean, &Decimal::ONE)?;
            hi.add_product(mean, &Decimal::ONE)?;
        }
        for (&word, score) in &mut self.0 {
            let factor = &score.weight;
            if factor.is_zero() {
                continue;
            }
            if score.digits < digits {
                let Some(bounds) = Context::lower_normal_bracket(&midpoint(word), digits) else {
                    return Ok(None);
                };
                score.bounds = Some(bounds);
                score.digits = digits;
            }
            let (a, b) = score.bounds.as_ref().ok_or(ConversionError::Range)?;
            let (a, b) = if factor.neg { (b, a) } else { (a, b) };
            lo.add_product(factor, a)?;
            hi.add_product(factor, b)?;
        }
        let a = lo.finish_round(out);
        let b = hi.finish_round(out);
        if !a.is_finite() || !b.is_finite() {
            return Err(ConversionError::Range);
        }
        Ok(a.total_cmp(&b).is_eq().then_some(a))
    }
}

#[cfg(test)]
mod tests {
    use super::{Context, Decimal as D, Scores};

    #[test]
    fn exact_cancellation_and_ties() -> Result<(), Box<dyn std::error::Error>> {
        let mut scores = Scores::default();
        let mut out = Context::new(2)?;
        let word = 0x7b47_f409_a15c_02b7;
        // Both duplicates and complements must fold before interval
        // products. No finite-width independent brackets can settle this tie.
        let two = D::from(2);
        for (mean, expected) in [(125, D::new(12, 1)), (135, D::new(14, 1)), (0, D::ZERO)] {
            let terms = [(word, &D::ONE), (!word, &two), (word, &D::ONE)];
            let value = scores.project(&D::new(mean, 2), terms, &mut out, 2)?;
            assert!(value.total_cmp(&expected).is_eq());
        }
        Ok(())
    }
}

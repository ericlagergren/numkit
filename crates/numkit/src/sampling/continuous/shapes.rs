//! Gamma and beta draws with guarded inverse tails.

use super::{Context, ConversionError, Decimal, Pcg32, input, midpoint};

/// Require the same bounded shape range for both distributions.
pub(super) fn check_shape(x: &Decimal) -> Result<(), ConversionError> {
    input(x, true)?;
    if *x < Decimal::new(1, 16) || *x > Decimal::from(1_000_000) {
        return Err(ConversionError::Range);
    }
    Ok(())
}

/// The two families share a smaller-tail reduction and validation of the
/// numerical inverse. Gamma takes a shape and scale, beta takes two shapes.
#[derive(Clone, Copy)]
enum Law {
    /// Positive real support.
    Gamma,
    /// Open unit interval before rounding.
    Beta,
}

impl Law {
    /// Compute U(w) or its complement exactly before selecting an inverse.
    fn quantile(
        self,
        word: u64,
        a: &Decimal,
        b: &Decimal,
        out: &mut Context,
    ) -> Result<Decimal, ConversionError> {
        let p = midpoint(word.min(!word));
        let value = match (self, word > !word) {
            (Self::Gamma, false) => out.gamma_inv(&p, a, b),
            (Self::Gamma, true) => out.gamma_isf(&p, a, b),
            (Self::Beta, false) => out.beta_inv(&p, a, b),
            (Self::Beta, true) => out.beta_isf(&p, a, b),
        };
        if !value.is_finite()
            || value <= Decimal::ZERO
            || (matches!(self, Self::Beta) && value > Decimal::ONE)
        {
            return Err(ConversionError::Range);
        }
        Ok(value)
    }
}

/// Gamma and beta quantiles of the discrete [`Self::unit_open`] grid.
/// Each uses the smaller of U and 1−U before rounding. The guarded
/// inverses use nearest-even rounding of an approximation at 1–96
/// significant digits. Correct rounding is not guaranteed.
///
/// A successful draw consumes two raw words. Failure consumes none.
/// Retrying unchanged parameters at the same stream position repeats
/// the same failure because the probability and work limits are fixed.
///
/// ```
/// use numkit::{Decimal as D, sampling::Pcg32};
/// let mut stream = Pcg32::new(42, 54)?;
/// let mut replay = stream.clone();
/// let waiting = stream.gamma(&D::from(2), &D::from(3), 16)?;
/// let fraction = stream.beta(&D::from(2), &D::from(3), 16)?;
/// assert!(waiting > D::ZERO);
/// assert!(fraction > D::ZERO && fraction <= D::ONE);
/// replay.advance(4);
/// assert_eq!(stream, replay);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
impl Pcg32 {
    /// Draw a gamma variate with positive shape and **scale**.
    /// The continuous law has mean shape × scale. This uses
    /// [`Context::gamma_inv`] or [`Context::gamma_isf`].
    ///
    /// # Errors
    ///
    /// Nonfinite inputs give [`ConversionError::NonFinite`], nonpositive
    /// ones [`ConversionError::Invalid`]. Use 1–96 output digits, shape
    /// in [10⁻¹⁶, 10⁶], scale with absolute adjusted exponent at most 128
    /// and at most 128 digits per parameter. A limit or an unresolved
    /// inverse gives [`ConversionError::Range`] without advancing the stream.
    pub fn gamma(
        &mut self,
        shape: &Decimal,
        scale: &Decimal,
        precision: usize,
    ) -> Result<Decimal, ConversionError> {
        check_shape(shape)?;
        input(scale, true)?;
        self.draw(precision, |word, out| {
            Law::Gamma.quantile(word, shape, scale, out)
        })
    }

    /// Draw a beta variate with positive shapes a and b. This uses
    /// [`Context::beta_inv`] or [`Context::beta_isf`]. The rounded
    /// result can equal one even though U is strictly below one.
    ///
    /// # Errors
    ///
    /// Nonfinite inputs give [`ConversionError::NonFinite`], nonpositive
    /// ones [`ConversionError::Invalid`]. Use 1–96 output digits and
    /// shapes in [10⁻¹⁶, 10⁶] with at most 128 digits each. A limit or
    /// an unresolved inverse gives [`ConversionError::Range`] without
    /// advancing the stream. This includes quantiles beyond the
    /// [endpoint search limit](Context::regularized_beta_inv).
    pub fn beta(
        &mut self,
        a: &Decimal,
        b: &Decimal,
        precision: usize,
    ) -> Result<Decimal, ConversionError> {
        check_shape(a)?;
        check_shape(b)?;
        self.draw(precision, |word, out| Law::Beta.quantile(word, a, b, out))
    }
}

#[cfg(test)]
mod tests {
    use super::{Context, Decimal, Law};

    #[test]
    fn extreme_tails() -> Result<(), Box<dyn std::error::Error>> {
        let mut out = Context::new(96)?;
        // Independent incomplete integral bisections at 188 and 235 digits.
        for (word, gamma, beta) in [
            (
                0,
                "0.0000000542042222349909589090509204652956498635347811206348159532571687528949263519738489405316773112820777936617674",
                "0.00000000999700318000113234902774055487837374531915200176543058589327373349998002908399143135734462656054147537005881",
            ),
            (
                u64::MAX,
                "114.047679784533319249603464271436862365689383177275155134005403898773873821346894964804199738760828659474188",
                "0.999999999996961024438613705960285862344302179579532182665963123688379884798896752706859267174892770526495567",
            ),
        ] {
            let a = Decimal::new(25, 1);
            assert_eq!(
                Law::Gamma.quantile(word, &a, &Decimal::new(225, 2), &mut out)?,
                out.round(&gamma.parse::<Decimal>()?)
            );
            assert_eq!(
                Law::Beta.quantile(word, &a, &Decimal::new(175, 2), &mut out)?,
                out.round(&beta.parse::<Decimal>()?)
            );
        }
        Ok(())
    }
}

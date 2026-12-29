//! Midpoint-grid variates using two simulation words per component.

use super::{ConversionError, Pcg32};
use crate::{BigUint, Context, Decimal};

mod dirichlet;
mod shapes;

/// (2w+1)/2^65 = ((2w+1)·5^65)·10^-65. The odd numerator
/// prevents either endpoint and every coefficient fits in 65 digits.
fn midpoint(word: u64) -> Decimal {
    let odd = 2 * u128::from(word) + 1;
    let coefficient = BigUint::from(5u8).pow(65) * odd;
    Decimal::raw(false, coefficient.into(), -65)
}

/// Keep input storage and cancellation budgets independent of exponents.
fn input(x: &Decimal, positive: bool) -> Result<(), ConversionError> {
    if !x.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    if positive && x <= &Decimal::ZERO {
        return Err(ConversionError::Invalid);
    }
    if !x.is_zero() && (x.precision() > 128 || x.adjusted().unsigned_abs() > 128) {
        return Err(ConversionError::Range);
    }
    Ok(())
}

/// Isolated nearest-even context for a single draw.
fn context(precision: usize) -> Result<Context, ConversionError> {
    Context::new(precision).map_err(|_| ConversionError::Range)
}

/// Both scalar and vector projections revisit the same words at most twice.
const NORMAL_GUARDS: [usize; 3] = [24, 80, 160];

/// Reflect at one half before inversion so complementary words give
/// exactly opposite standard scores.
fn score(word: u64, work: &mut Context) -> Option<Decimal> {
    let lower = word.min(!word);
    let z = work.normal_inv(&midpoint(lower));
    if !z.is_finite() || z.is_zero() {
        return None;
    }
    Some(if word == lower { z } else { -z })
}

/// Retry cancellation against μ without consuming further words.
/// This guard is an accuracy heuristic.
fn normal(
    word: u64,
    mean: &Decimal,
    sigma: &Decimal,
    out: &mut Context,
) -> Result<Decimal, ConversionError> {
    let zero = Decimal::ZERO;
    let location = if mean.is_zero() { &zero } else { mean };
    for guard in NORMAL_GUARDS {
        let mut work = context(out.precision() + guard)?;
        let Some(z) = score(word, &mut work) else {
            continue;
        };
        let projected = out.fma(sigma, &z, location);
        let top = sigma.adjusted() + z.adjusted() + 1;
        if projected.is_finite()
            && !projected.is_zero()
            && top - projected.adjusted() <= guard as i64 - 8
        {
            return Ok(projected);
        }
    }
    Err(ConversionError::Range)
}

/// The complement of U(w) is U(!w), computed exactly before the log.
fn exponential(word: u64, rate: &Decimal, out: &mut Context) -> Result<Decimal, ConversionError> {
    let mut work = context(out.precision() + 24)?;
    let loss = -work.ln(&midpoint(!word));
    let value = out.div(&loss, rate);
    if value.is_finite() && value > Decimal::ZERO {
        Ok(value)
    } else {
        Err(ConversionError::Range)
    }
}

/// Scalar continuous-law simulation with the `alloc` feature. Each successful
/// call uses exactly two consecutive raw words, least significant first.
/// An error consumes none. The source is a discrete midpoint grid with
/// finite tails. Increasing the arithmetic precision does not add random
/// bits. The state period for a sequence of two-word draws is 2⁶³.
///
/// ```
/// use numkit::{Decimal as D,sampling::Pcg32};
/// let mut rng=Pcg32::new(42,54)?;
/// let mut replay=rng.clone();
/// let z=rng.normal(&D::ZERO,&D::ONE,16)?;
/// assert!(z<D::ZERO);
/// let waiting_time=rng.exponential(&D::from(2),16)?;
/// assert!(waiting_time>D::ZERO);
/// replay.advance(4);
/// assert_eq!(rng,replay);
/// # Ok::<(),numkit::ConversionError>(())
/// ```
impl Pcg32 {
    /// Return the exact Decimal (2w+1)/2⁶⁵ in (0,1), using one
    /// [`Self::next_u64`] draw w. This excludes one half as well.
    pub fn unit_open(&mut self) -> Decimal {
        midpoint(self.next_u64())
    }

    /// Draw a normal variate with mean μ and positive standard
    /// deviation σ. Apply μ+σΦ⁻¹(U) with U from [`Self::unit_open`].
    /// The final fused multiply-add rounds the guarded approximation
    /// to nearest, ties to even. Correct rounding is not guaranteed.
    ///
    /// # Errors
    ///
    /// Nonfinite inputs give [`ConversionError::NonFinite`]. A
    /// nonpositive deviation gives [`ConversionError::Invalid`].
    /// Use positive precision. The normal inverse must support at
    /// least 24 extra guard digits. Nonzero parameters have at most
    /// 128 digits and absolute adjusted exponent at most 128. Exceeding
    /// a limit or unresolved cancellation gives [`ConversionError::Range`].
    pub fn normal(
        &mut self,
        mean: &Decimal,
        std_dev: &Decimal,
        precision: usize,
    ) -> Result<Decimal, ConversionError> {
        input(mean, false)?;
        input(std_dev, true)?;
        self.draw(precision, |word, out| normal(word, mean, std_dev, out))
    }

    /// Draw an exponential variate with a positive rate (mean 1/rate).
    /// Compute −ln(1−U)/rate with an exact complement of [`Self::unit_open`].
    /// The final division rounds the guarded approximation to nearest,
    /// ties to even. Correct rounding is not guaranteed.
    ///
    /// # Errors
    ///
    /// A nonfinite rate gives [`ConversionError::NonFinite`]. A
    /// nonpositive rate gives [`ConversionError::Invalid`]. Use positive
    /// precision with room for 24 guard digits and a rate with at most
    /// 128 digits and absolute adjusted exponent at most 128.
    /// Size or arithmetic limits give [`ConversionError::Range`].
    pub fn exponential(
        &mut self,
        rate: &Decimal,
        precision: usize,
    ) -> Result<Decimal, ConversionError> {
        input(rate, true)?;
        self.draw(precision, |word, out| exponential(word, rate, out))
    }

    /// Commit only after the transform succeeds. Inverse distributions
    /// check the working precision in their respective solvers.
    fn draw(
        &mut self,
        precision: usize,
        transform: impl FnOnce(u64, &mut Context) -> Result<Decimal, ConversionError>,
    ) -> Result<Decimal, ConversionError> {
        let mut out = context(precision)?;
        let mut trial = self.clone();
        let result = transform(trial.next_u64(), &mut out)?;
        *self = trial;
        Ok(result)
    }
}

mod multivariate;

#[cfg(test)]
mod tests {
    use super::{Decimal, context, exponential, midpoint, normal};

    #[test]
    fn midpoint_edges_and_antithetic_symmetry() -> Result<(), Box<dyn std::error::Error>> {
        // At 96 digits this checks both extreme tails and both sides
        // of 1/2 using a direct 370-digit inverse erf and logarithm.
        let mut c = context(96)?;
        for (word, z, waiting) in [
            (
                0x0000_0000_0000_0000u64,
                "-9.15529377268607254599648374237358364921717046551551283006131728030275774981580951805599641100394028475177569",
                "0.0000000000000000000271050543121376108505536620063805076318913993008450036588060882616156495003587224316542192440554966585757023",
            ),
            (
                0x0000_0000_0000_0001u64,
                "-9.035918848571937971830195607200422265374167403590093883823733881412201052653852022497956125326560903640164",
                "0.0000000000000000000813151629364128325538650379269333119732748881009399668500416760739979051388520790675399437889779109959815001",
            ),
            (
                0x7fff_ffff_ffff_ffffu64,
                "-0.0000000000000000000679422955242130596248516456999801510466685191372627254124766536028455538160922613486827476810719008131967854",
                "0.693147180559945309363022012833901346376596862255286027934298764601217013991069243914041619615941176644115022",
            ),
            (
                0x8000_0000_0000_0000u64,
                "0.0000000000000000000679422955242130596248516456999801510466685191372627254124766536028455538160922613486827476810719008131967854",
                "0.693147180559945309471442230082451789777342142342280199076983095728625844142871169273892800402980770881515384",
            ),
            (
                0xffff_ffff_ffff_fffeu64,
                "9.035918848571937971830195607200422265374167403590093883823733881412201052653852022497956125326560903640164",
                "43.9559544477283354207248426578589512202600181755938420661095062834330911348115475475075004999534826014421262",
            ),
            (
                0xffff_ffff_ffff_ffffu64,
                "9.15529377268607254599648374237358364921717046551551283006131728030275774981580951805599641100394028475177569",
                "45.0545667363964451121200878947814769249075087334165915178442006170705854280301565143811162547672146902300963",
            ),
        ] {
            let u = midpoint(word);
            assert!(u > Decimal::ZERO && u < Decimal::ONE);
            assert_eq!(u.exponent(), -65);
            assert_eq!(u + midpoint(!word), Decimal::ONE);
            let value = normal(word, &Decimal::ZERO, &Decimal::ONE, &mut c)?;
            assert_eq!(value, c.round(&z.parse::<Decimal>()?));
            assert_eq!(
                value,
                -normal(!word, &Decimal::ZERO, &Decimal::ONE, &mut c)?
            );
            assert_eq!(
                exponential(word, &Decimal::ONE, &mut c)?,
                c.round(&waiting.parse::<Decimal>()?)
            );
        }
        Ok(())
    }
}

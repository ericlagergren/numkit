//! Midpoint-grid variates using two simulation words per component.

use super::{ConversionError, Pcg32};
use crate::{
    BigUint, Context, Decimal, DecimalDot, Interval, Rounding, Status, coeff, interval::directed,
};

mod dirichlet;
mod shapes;

/// (2w+1)/2^65 = ((2w+1)·5^65)·10^-65. The odd numerator
/// prevents either endpoint and every coefficient fits in 65 digits.
fn midpoint(word: u64) -> Decimal {
    let odd = 2 * u128::from(word) + 1;
    let coefficient = BigUint::from(5u8).pow(65) * odd;
    Decimal::raw(false, coefficient.into(), -65)
}

/// Validate finiteness and positivity without arbitrary width or exponent caps.
fn input(x: &Decimal, positive: bool) -> Result<(), ConversionError> {
    if !x.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    if positive && x <= &Decimal::ZERO {
        return Err(ConversionError::Invalid);
    }
    Ok(())
}

/// Isolated nearest-even context for a single draw.
fn context(precision: usize) -> Result<Context, ConversionError> {
    Context::new(precision).map_err(|_| ConversionError::Range)
}

/// Initial working precision for directed enclosures.
fn start_precision(precision: usize) -> Result<usize, ConversionError> {
    let work = precision
        .checked_add(24)
        .unwrap_or(Context::MAX_PRECISION)
        .min(Context::MAX_PRECISION);
    if !coeff::fits(work as u64) {
        return Err(ConversionError::Range);
    }
    Ok(work)
}

/// Double working precision up to `Context::MAX_PRECISION` while storage fits.
fn next_precision(current: usize) -> Option<usize> {
    if current >= Context::MAX_PRECISION {
        return None;
    }
    let next = current.saturating_mul(2).min(Context::MAX_PRECISION);
    coeff::fits(next as u64).then_some(next)
}

/// Reflect at one half before inversion so complementary words give
/// exact negated enclosures of the standard normal score.
fn score_bounds(word: u64, work: &mut Context) -> Result<Interval<Decimal>, ConversionError> {
    let lower = word.min(!word);
    let p = midpoint(lower);
    let lo = directed(work, Rounding::Floor, |c| c.normal_inv_certified(&p))?;
    let hi = directed(work, Rounding::Ceiling, |c| c.normal_inv_certified(&p))?;
    if hi >= Decimal::ZERO {
        return Err(ConversionError::Inexact);
    }
    let bounds = Interval::new(lo, hi)?;
    Ok(if word == lower {
        bounds
    } else {
        bounds.reflected()
    })
}

/// Outcome of rounding a directed enclosure into the destination context.
enum Decision {
    /// Both endpoints prove the same finite rounded value.
    Exact(Decimal),
    /// The enclosure straddles a rounding cut, zero, or overflow; refine.
    Ambiguous,
    /// Both endpoints prove the value overflows or underflows out of range.
    OutOfRange,
}

/// Decide whether rounded lower and upper endpoints prove a destination draw.
fn decide_bounds(
    lo: Decimal,
    lo_status: Status,
    hi: Decimal,
    hi_status: Status,
    require_positive: bool,
) -> Result<Decision, ConversionError> {
    if lo.is_nan()
        || hi.is_nan()
        || lo_status.contains(Status::INSUFFICIENT_STORAGE)
        || hi_status.contains(Status::INSUFFICIENT_STORAGE)
    {
        return Err(ConversionError::Range);
    }
    if !lo.is_finite() || !hi.is_finite() {
        return Ok(
            if !lo.is_finite() && !hi.is_finite() && lo.is_sign_negative() == hi.is_sign_negative()
            {
                Decision::OutOfRange
            } else {
                Decision::Ambiguous
            },
        );
    }
    if require_positive {
        if hi <= Decimal::ZERO {
            return Ok(Decision::OutOfRange);
        }
        if lo <= Decimal::ZERO {
            return Ok(Decision::Ambiguous);
        }
    } else if lo.is_zero() && hi.is_zero() {
        return Ok(
            if lo.is_sign_negative() == hi.is_sign_negative()
                && lo_status.contains(Status::UNDERFLOW)
                && hi_status.contains(Status::UNDERFLOW)
            {
                Decision::OutOfRange
            } else {
                Decision::Ambiguous
            },
        );
    }
    if !lo.is_zero() && lo.total_cmp(&hi).is_eq() {
        Ok(Decision::Exact(lo))
    } else {
        Ok(Decision::Ambiguous)
    }
}

/// Enclose `location + sum_k factors[k] * scores[k]` using exact dot products
/// and test whether both endpoints prove the destination rounding.
fn project_bounds(
    location: &Decimal,
    factors: &[Decimal],
    scores: &[Option<Interval<Decimal>>],
    out: &Context,
    require_positive: bool,
) -> Result<Decision, ConversionError> {
    let mut lo_dot = DecimalDot::new();
    let mut hi_dot = DecimalDot::new();
    for (factor, score) in factors.iter().zip(scores) {
        if factor.is_zero() {
            continue;
        }
        let Some(score) = score else {
            return Ok(Decision::Ambiguous);
        };
        let (low, high) = score.as_bounds();
        let (lo_term, hi_term) = if factor.is_sign_negative() {
            (high, low)
        } else {
            (low, high)
        };
        let digits = (factor.precision() as u64)
            .saturating_add(lo_term.precision().max(hi_term.precision()) as u64);
        if !coeff::fits(digits) {
            return Err(ConversionError::Range);
        }
        lo_dot.add_product(factor, lo_term)?;
        hi_dot.add_product(factor, hi_term)?;
    }
    if !location.is_zero() {
        lo_dot.add_product(location, &Decimal::ONE)?;
        hi_dot.add_product(location, &Decimal::ONE)?;
    }
    let mut lo_cx = *out;
    lo_cx.clear_status();
    let mut hi_cx = *out;
    hi_cx.clear_status();
    let lo_val = lo_dot.finish_round(&mut lo_cx);
    let hi_val = hi_dot.finish_round(&mut hi_cx);
    decide_bounds(
        lo_val,
        lo_cx.status(),
        hi_val,
        hi_cx.status(),
        require_positive,
    )
}

/// Refine directed bounds on μ + σΦ⁻¹(U) without consuming further words.
fn normal(
    word: u64,
    mean: &Decimal,
    sigma: &Decimal,
    out: &mut Context,
) -> Result<Decimal, ConversionError> {
    if mean.is_zero() && *sigma == Decimal::ONE {
        let lower = word.min(!word);
        let p = midpoint(lower);
        let mut cx = *out;
        cx.clear_status();
        let z = cx.normal_inv_certified(&p);
        if !z.is_finite()
            || z >= Decimal::ZERO
            || cx
                .status()
                .intersects(Status::OVERFLOW | Status::INSUFFICIENT_STORAGE)
        {
            return Err(ConversionError::Range);
        }
        return Ok(if word == lower { z } else { -z });
    }
    let mut work_p = start_precision(out.precision())?;
    loop {
        let mut work = context(work_p)?;
        match score_bounds(word, &mut work) {
            Ok(z) => {
                let score = Some(z);
                match project_bounds(
                    mean,
                    core::slice::from_ref(sigma),
                    core::slice::from_ref(&score),
                    out,
                    false,
                )? {
                    Decision::Exact(value) => return Ok(value),
                    Decision::OutOfRange => return Err(ConversionError::Range),
                    Decision::Ambiguous => {}
                }
            }
            Err(ConversionError::Inexact) => {}
            Err(err) => return Err(err),
        }
        let Some(next) = next_precision(work_p) else {
            return Err(ConversionError::Range);
        };
        work_p = next;
    }
}

/// The complement of U(w) is U(!w), computed exactly before the log.
/// Enclose −ln(U(!w)) / rate and refine until destination rounding is proven.
fn exponential(word: u64, rate: &Decimal, out: &mut Context) -> Result<Decimal, ConversionError> {
    let complement = midpoint(!word);
    if *rate == Decimal::ONE {
        let mut cx = *out;
        cx.clear_status();
        let value = -cx.ln_certified(&complement);
        if !value.is_finite()
            || value <= Decimal::ZERO
            || cx
                .status()
                .intersects(Status::OVERFLOW | Status::INSUFFICIENT_STORAGE)
        {
            return Err(ConversionError::Range);
        }
        return Ok(value);
    }
    let mut work_p = start_precision(out.precision())?;
    let point = Interval::finite_point(complement);
    loop {
        let mut work = context(work_p)?;
        let loss = point.ln_with(&mut work)?.reflected();
        let (loss_lo, loss_hi) = loss.as_bounds();
        let mut lo_cx = *out;
        lo_cx.clear_status();
        let mut hi_cx = *out;
        hi_cx.clear_status();
        let lo_val = lo_cx.div(loss_lo, rate);
        let hi_val = hi_cx.div(loss_hi, rate);
        match decide_bounds(lo_val, lo_cx.status(), hi_val, hi_cx.status(), true)? {
            Decision::Exact(value) => return Ok(value),
            Decision::OutOfRange => return Err(ConversionError::Range),
            Decision::Ambiguous => {}
        }
        let Some(next) = next_precision(work_p) else {
            return Err(ConversionError::Range);
        };
        work_p = next;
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
    /// Directed bounds on the inverse and exact affine combination refine
    /// working precision until nearest-even rounding is proven.
    ///
    /// # Errors
    ///
    /// Nonfinite inputs give [`ConversionError::NonFinite`]. A
    /// nonpositive deviation gives [`ConversionError::Invalid`].
    /// Zero precision, precision above [`Context::MAX_PRECISION`],
    /// overflow, underflow to zero, or exhausted working storage give
    /// [`ConversionError::Range`].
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
    /// Directed logarithm bounds refine working precision until
    /// nearest-even rounding of the quotient is proven.
    ///
    /// # Errors
    ///
    /// A nonfinite rate gives [`ConversionError::NonFinite`]. A
    /// nonpositive rate gives [`ConversionError::Invalid`]. Zero
    /// precision, precision above [`Context::MAX_PRECISION`], overflow,
    /// underflow to zero, or exhausted working storage give
    /// [`ConversionError::Range`].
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

    #[test]
    fn complementary_symmetry_across_cancellation_boundaries()
    -> Result<(), Box<dyn std::error::Error>> {
        let mut wide = context(360)?;
        let mut out = context(34)?;
        for word in [0u64, 1, 0x7fff_ffff_ffff_ffff, 0x7b47_f409_a15c_02b7] {
            let u = midpoint(word);
            let z = wide.normal_inv_certified(&u);
            for cancel in [24usize, 80, 160, 240] {
                let mut trunc = context(cancel)?;
                let mean = -trunc.round(&z);
                let pos = normal(word, &mean, &Decimal::ONE, &mut out)?;
                let neg = normal(!word, &(-&mean), &Decimal::ONE, &mut out)?;
                assert_eq!(pos, -neg, "word={word:x} cancel={cancel}");
                let expected = out.fma(&Decimal::ONE, &z, &mean);
                assert_eq!(pos, expected, "word={word:x} cancel={cancel}");
            }
        }
        Ok(())
    }
}

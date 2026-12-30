//! Midpoint-grid variates using two simulation words per component.

use alloc::vec::Vec;

use super::{ConversionError, Pcg32};
use crate::{
    BigUint, Context, Decimal, DecimalDot, DecimalSum, Interval, Rounding, Status, coeff,
    interval::directed,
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

/// Refine the full forward grid, including one trial at the supplied limit.
fn next_score_precision(current: usize, limit: usize) -> Option<usize> {
    (current < limit).then(|| (2 * current + 48).min(limit))
}

/// Reflect verified lower-half brackets so complementary words have
/// exactly negated enclosures of the same standard normal score.
fn score_bounds(word: u64, digits: usize) -> Result<Interval<Decimal>, ConversionError> {
    if digits > Context::MAX_GAUSSIAN_SEED {
        return Err(ConversionError::Range);
    }
    let lower = word.min(!word);
    let (lo, hi) =
        Context::lower_normal_bracket(&midpoint(lower), digits).ok_or(ConversionError::Inexact)?;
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
        if !lo_status.contains(Status::INEXACT)
            && !hi_status.contains(Status::INEXACT)
            && lo.total_cmp(&hi).is_eq()
        {
            return Ok(Decision::Exact(lo));
        }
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

/// Check whether two nonzero normal terms share `w.min(!w)` (equal or complementary words).
fn has_duplicate_words(
    factors: &[Decimal],
    words: &[Option<u64>],
) -> Result<bool, ConversionError> {
    if factors.len() <= 1 {
        return Ok(false);
    }
    if factors.len() <= 16 {
        let mut keys = [0u64; 16];
        let mut count = 0usize;
        for (factor, word) in factors.iter().zip(words) {
            if factor.is_zero() {
                continue;
            }
            let Some(word) = *word else {
                continue;
            };
            let key = word.min(!word);
            if keys.get(..count).is_some_and(|seen| seen.contains(&key)) {
                return Ok(true);
            }
            if let Some(slot) = keys.get_mut(count) {
                *slot = key;
                count += 1;
            }
        }
        return Ok(false);
    }
    let mut keys = Vec::new();
    keys.try_reserve_exact(factors.len())
        .map_err(|_| ConversionError::Range)?;
    for (factor, word) in factors.iter().zip(words) {
        if !factor.is_zero()
            && let Some(word) = *word
        {
            keys.push(word.min(!word));
        }
    }
    keys.sort_unstable();
    Ok(keys.windows(2).any(|pair| pair.first() == pair.get(1)))
}

/// Exact sign of the net coefficient multiplying z(lower) across a shared-word group.
/// Returns `Ok(None)` when the signed factors cancel identically to zero.
fn group_net_sign(
    factors: &[Decimal],
    words: &[Option<u64>],
    run: &[(u64, usize)],
) -> Result<Option<bool>, ConversionError> {
    let mut sum = DecimalSum::new();
    for &(key, idx) in run {
        let factor = factors.get(idx).ok_or(ConversionError::Range)?;
        let word = words
            .get(idx)
            .copied()
            .flatten()
            .ok_or(ConversionError::Range)?;
        if word == key {
            sum.push(factor)?;
        } else {
            sum.push(&(-factor))?;
        }
    }
    let mut probe_cx = context(1)?;
    probe_cx.clear_status();
    let probe = sum.finish_round(&mut probe_cx);
    if probe.is_nan() || probe_cx.status().contains(Status::INSUFFICIENT_STORAGE) {
        return Err(ConversionError::Range);
    }
    if probe.is_zero() && !probe_cx.status().contains(Status::INEXACT) {
        return Ok(None);
    }
    Ok(Some(probe.is_sign_negative()))
}

/// Check storage and add one signed factor times a lower/upper bound pair.
fn push_term(
    lo_dot: &mut DecimalDot,
    hi_dot: &mut DecimalDot,
    factor: &Decimal,
    lo_term: &Decimal,
    hi_term: &Decimal,
) -> Result<(), ConversionError> {
    let digits = (factor.precision() as u64)
        .saturating_add(lo_term.precision().max(hi_term.precision()) as u64);
    if !coeff::fits(digits) {
        return Err(ConversionError::Range);
    }
    lo_dot.add_product(factor, lo_term)?;
    hi_dot.add_product(factor, hi_term)?;
    Ok(())
}

/// Collect `(w.min(!w), idx)` for active normal terms, sorted by `w.min(!w)`.
fn grouped_normal_terms(
    factors: &[Decimal],
    words: &[Option<u64>],
) -> Result<Vec<(u64, usize)>, ConversionError> {
    let mut grouped = Vec::new();
    grouped
        .try_reserve_exact(factors.len())
        .map_err(|_| ConversionError::Range)?;
    for (idx, (factor, word)) in factors.iter().zip(words).enumerate() {
        if !factor.is_zero()
            && let Some(word) = *word
        {
            grouped.push((word.min(!word), idx));
        }
    }
    grouped.sort_unstable_by_key(|&(key, _)| key);
    Ok(grouped)
}

/// Mark every column with a nonzero net contribution in an unresolved row.
fn mark_needed(
    factors: &[Decimal],
    words: &[Option<u64>],
    needed: &mut [bool],
) -> Result<(), ConversionError> {
    if !has_duplicate_words(factors, words)? {
        for (factor, flag) in factors.iter().zip(needed) {
            if !factor.is_zero() {
                *flag = true;
            }
        }
        return Ok(());
    }
    for ((factor, word), flag) in factors.iter().zip(words).zip(needed.iter_mut()) {
        if !factor.is_zero() && word.is_none() {
            *flag = true;
        }
    }
    let grouped = grouped_normal_terms(factors, words)?;
    for run in grouped.chunk_by(|a, b| a.0 == b.0) {
        if run.len() > 1 && group_net_sign(factors, words, run)?.is_none() {
            continue;
        }
        for &(_, idx) in run {
            if let Some(flag) = needed.get_mut(idx) {
                *flag = true;
            }
        }
    }
    Ok(())
}

/// Enclose `location + sum_k factors[k] * scores[k]` using exact dot products
/// and test whether both endpoints prove the destination rounding.
/// Equal or complementary normal words (`w.min(!w)`) are grouped before
/// picking interval endpoints so exact dependencies cancel without bloat.
fn project_bounds(
    location: &Decimal,
    factors: &[Decimal],
    scores: &[Option<Interval<Decimal>>],
    words: &[Option<u64>],
    out: &Context,
    require_positive: bool,
) -> Result<Decision, ConversionError> {
    let mut lo_dot = DecimalDot::new();
    let mut hi_dot = DecimalDot::new();
    if !has_duplicate_words(factors, words)? {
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
            push_term(&mut lo_dot, &mut hi_dot, factor, lo_term, hi_term)?;
        }
    } else {
        for ((factor, score), word) in factors.iter().zip(scores).zip(words) {
            if factor.is_zero() || word.is_some() {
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
            push_term(&mut lo_dot, &mut hi_dot, factor, lo_term, hi_term)?;
        }
        let grouped = grouped_normal_terms(factors, words)?;
        for run in grouped.chunk_by(|a, b| a.0 == b.0) {
            if let [(_, idx)] = *run {
                let factor = factors.get(idx).ok_or(ConversionError::Range)?;
                let Some(Some(score)) = scores.get(idx) else {
                    return Ok(Decision::Ambiguous);
                };
                let (low, high) = score.as_bounds();
                let (lo_term, hi_term) = if factor.is_sign_negative() {
                    (high, low)
                } else {
                    (low, high)
                };
                push_term(&mut lo_dot, &mut hi_dot, factor, lo_term, hi_term)?;
                continue;
            }
            let Some(neg) = group_net_sign(factors, words, run)? else {
                continue;
            };
            let Some(&(key, first_idx)) = run.first() else {
                continue;
            };
            if run
                .iter()
                .any(|&(_, idx)| scores.get(idx).is_none_or(Option::is_none))
            {
                return Ok(Decision::Ambiguous);
            }
            let Some(Some(first_score)) = scores.get(first_idx) else {
                return Ok(Decision::Ambiguous);
            };
            let first_word = words
                .get(first_idx)
                .copied()
                .flatten()
                .ok_or(ConversionError::Range)?;
            let base = if first_word == key {
                first_score.clone()
            } else {
                first_score.clone().reflected()
            };
            let (base_lo, base_hi) = base.as_bounds();
            let (lo_term, hi_term) = if neg {
                (base_hi, base_lo)
            } else {
                (base_lo, base_hi)
            };
            for &(_, idx) in run {
                let factor = factors.get(idx).ok_or(ConversionError::Range)?;
                let word = words
                    .get(idx)
                    .copied()
                    .flatten()
                    .ok_or(ConversionError::Range)?;
                if word == key {
                    push_term(&mut lo_dot, &mut hi_dot, factor, lo_term, hi_term)?;
                } else {
                    push_term(&mut lo_dot, &mut hi_dot, &(-factor), lo_term, hi_term)?;
                }
            }
        }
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
    let limit = Context::MAX_GAUSSIAN_SEED;
    if out.precision() > limit {
        return Err(ConversionError::Range);
    }
    let mut work_p = start_precision(out.precision())?.min(limit);
    loop {
        match score_bounds(word, work_p) {
            Ok(z) => {
                let score = Some(z);
                let tag = Some(word);
                match project_bounds(
                    mean,
                    core::slice::from_ref(sigma),
                    core::slice::from_ref(&score),
                    core::slice::from_ref(&tag),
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
        let Some(next) = next_score_precision(work_p, limit) else {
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
    use super::{
        Decimal, Decision, Interval, context, exponential, mark_needed, midpoint, normal,
        project_bounds, score_bounds,
    };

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
        let mut wide = context(320)?;
        let mut out = context(34)?;
        let cases: [(u64, &[usize]); 3] = [
            (0u64, &[24, 80, 160]),
            (0x7fff_ffff_ffff_ffff, &[24, 80, 160]),
            (0x7b47_f409_a15c_02b7, &[24, 80, 160, 240]),
        ];
        for (word, cancels) in cases {
            let u = midpoint(word);
            let z = wide.normal_inv_certified(&u);
            for &cancel in cancels {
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

    #[test]
    fn exact_cancellation_and_ties() -> Result<(), Box<dyn std::error::Error>> {
        let out = context(2)?;
        let word = 0x7b47_f409_a15c_02b7_u64;
        let terms = [Decimal::ONE, Decimal::from(2), Decimal::ONE];
        let words = [Some(word), Some(!word), Some(word)];
        // The row is constant even without any resolved score bounds.
        for (mean, expected) in [
            (125, Decimal::new(12, 1)),
            (135, Decimal::new(14, 1)),
            (0, Decimal::ZERO),
        ] {
            let mean = Decimal::new(mean, 2);
            match project_bounds(&mean, &terms, &[None, None, None], &words, &out, false)? {
                Decision::Exact(value) => assert!(value.total_cmp(&expected).is_eq()),
                _ => return Err("expected constant row".into()),
            }
        }
        Ok(())
    }

    #[test]
    fn dependent_normal_word_cancellation() -> Result<(), Box<dyn std::error::Error>> {
        let w = 0x7b47_f409_a15c_02b7u64;
        let z_w = score_bounds(w, 48)?;
        let z_c = score_bounds(!w, 48)?;
        let out_1 = context(1)?;
        let out_5 = context(5)?;
        let out_24 = context(24)?;

        // Equal words (w, w) with [-1, 1] and complementary words (w, !w) with [1, 1]
        // cancel identically to 0, onto a rounding tie (1.5 -> 2 at p = 1),
        // and onto an exact short decimal (1.2 with exp = -1 at p = 5).
        let pairs = [
            (
                [Decimal::from(-1), Decimal::ONE],
                [Some(z_w.clone()), Some(z_w.clone())],
                [Some(w), Some(w)],
            ),
            (
                [Decimal::ONE, Decimal::ONE],
                [Some(z_w.clone()), Some(z_c.clone())],
                [Some(w), Some(!w)],
            ),
        ];
        for (factors, scores, words) in pairs {
            match project_bounds(&Decimal::ZERO, &factors, &scores, &words, &out_24, false)? {
                Decision::Exact(val) => {
                    assert_eq!(val.total_cmp(&Decimal::ZERO), core::cmp::Ordering::Equal)
                }
                _ => return Err("expected exact zero".into()),
            }
            match project_bounds(
                &Decimal::new(15, 1),
                &factors,
                &scores,
                &words,
                &out_1,
                false,
            )? {
                Decision::Exact(val) => assert_eq!(val, Decimal::from(2)),
                _ => return Err("expected exact tie rounding to 2".into()),
            }
            let exact_short = Decimal::new(12, 1);
            match project_bounds(&exact_short, &factors, &scores, &words, &out_5, false)? {
                Decision::Exact(val) => {
                    assert_eq!(val, exact_short);
                    assert_eq!(val.exponent(), -1);
                }
                _ => return Err("expected exact short decimal 1.2".into()),
            }
            // mark_needed omits cancelled groups.
            let mut flags = [false; 2];
            mark_needed(&factors, &words, &mut flags)?;
            assert_eq!(flags, [false, false]);
        }

        // Exact cancellation and partial cancellation across a huge 10^500 exponent gap.
        let huge = Decimal::from_parts(false, 1u8.into(), 500)?;
        let neg_huge = -huge.clone();
        let gap_factors = [
            huge.clone(),
            Decimal::ONE,
            neg_huge.clone(),
            Decimal::from(-1),
        ];
        let gap_scores = [
            Some(z_w.clone()),
            Some(z_w.clone()),
            Some(z_w.clone()),
            Some(z_w.clone()),
        ];
        let gap_words = [Some(w), Some(w), Some(w), Some(w)];
        match project_bounds(
            &Decimal::ZERO,
            &gap_factors,
            &gap_scores,
            &gap_words,
            &out_24,
            false,
        )? {
            Decision::Exact(val) => assert!(val.is_zero()),
            _ => return Err("expected exact zero across 10^500 gap".into()),
        }

        // Partial cancellation: 3*z(w) + 1*z(!w) = 2*z(w), and 1e500*z(w) + 1*z(w) - 1e500*z(w) = z(w).
        let partial_factors = [Decimal::from(3), Decimal::ONE];
        let partial_scores = [Some(z_w.clone()), Some(z_c.clone())];
        let partial_words = [Some(w), Some(!w)];
        let mut wide = context(80)?;
        let z_ref = wide.normal_inv_certified(&midpoint(w));
        let expected_two = context(24)?.mul(&Decimal::from(2), &z_ref);
        match project_bounds(
            &Decimal::ZERO,
            &partial_factors,
            &partial_scores,
            &partial_words,
            &out_24,
            false,
        )? {
            Decision::Exact(val) => assert_eq!(val, expected_two),
            _ => return Err("expected exact 2*z(w)".into()),
        }
        let sparse_partial = [huge, Decimal::ONE, neg_huge];
        match project_bounds(
            &Decimal::ZERO,
            &sparse_partial,
            &gap_scores[..3],
            &gap_words[..3],
            &out_24,
            false,
        )? {
            Decision::Exact(val) => assert_eq!(val, context(24)?.round(&z_ref)),
            _ => return Err("expected exact z(w) across 10^500 partial cancellation".into()),
        }

        // Wishart-style mixed slice: unique diagonal chi (None) + cancelling normal pair.
        let chi = Interval::singleton(Decimal::from(5))?;
        let mixed_factors = [Decimal::from(2), Decimal::ONE, Decimal::ONE];
        let mixed_scores = [Some(chi), Some(z_w), Some(z_c)];
        let mixed_words = [None, Some(w), Some(!w)];
        match project_bounds(
            &Decimal::ZERO,
            &mixed_factors,
            &mixed_scores,
            &mixed_words,
            &out_24,
            false,
        )? {
            Decision::Exact(val) => assert_eq!(val, Decimal::from(10)),
            _ => return Err("expected exact 10 from chi term".into()),
        }
        let mut mixed_flags = [false; 3];
        mark_needed(&mixed_factors, &mixed_words, &mut mixed_flags)?;
        assert_eq!(mixed_flags, [true, false, false]);
        Ok(())
    }
}

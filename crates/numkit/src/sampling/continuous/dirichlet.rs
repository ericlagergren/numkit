//! Quantize normalized gamma draws onto a decimal simplex.

use alloc::vec::Vec;

use num_traits::ToPrimitive;

use super::{BigUint, ConversionError, Decimal, Pcg32, shapes::check_shape};

/// A shared denominator preserving all quota decisions. The grid unit has been
/// chosen so an active numerator is a coefficient times a power of ten.
struct Grid {
    /// Sum of weights in the aligned units, including any positive tail.
    total: BigUint,
    /// Lowest coefficient exponent included explicitly.
    cutoff: i64,
    /// Decimal places in the grid, plus a shift for the tail if present.
    shift: usize,
}

/// Build a single integer in descending exponent order. Across a gap
/// of g places below exponent e, the sum T of all lower terms satisfies
/// T < n 10^(m−g) 10^e for n weights of at most m digits. Stop where
/// that bound is below 10^e / (2N), with N = 10^places.
///
/// In units of 10^e, any comparison of floors or residues of the
/// retained weights has the form A − k T, with A integral and |k| ≤ N.
/// When A is nonzero its sign wins. Otherwise only the sign of k
/// matters. Replace T by 1/(10N) in those units, preserving both cases.
/// The discarded coordinates have zero floors and total ideal quota
/// below 1/2. Individually their quotas are below 1/n by the same gap
/// bound. They cannot win a unit (see apportion).
fn grid(weights: &[Decimal], places: usize) -> Result<Grid, ConversionError> {
    let digits = weights
        .iter()
        .map(Decimal::precision)
        .max()
        .ok_or(ConversionError::Invalid)?;
    let gap = digits
        .checked_add(places)
        .and_then(|n| n.checked_add(weights.len().ilog10() as usize))
        .and_then(|n| n.checked_add(2))
        .ok_or(ConversionError::Range)?;
    let mut ordered = Vec::new();
    ordered
        .try_reserve_exact(weights.len())
        .map_err(|_| ConversionError::Range)?;
    ordered.extend(weights.iter());
    ordered.sort_unstable_by_key(|weight| core::cmp::Reverse(weight.exponent()));
    let mut iter = ordered.into_iter();
    let first = iter.next().ok_or(ConversionError::Invalid)?;
    let mut total = first.coefficient();
    let mut cutoff = first.exponent();
    let mut shift = places;
    let ten = BigUint::from(10u8);
    for weight in iter {
        let delta = cutoff.abs_diff(weight.exponent());
        if delta >= gap as u64 {
            total *= num_traits::Pow::pow(&ten, places + 1);
            total += 1u8;
            shift += places + 1;
            break;
        }
        cutoff = weight.exponent();
        if delta != 0 {
            total *= num_traits::Pow::pow(&ten, delta as usize);
        }
        total += weight.coefficient();
    }
    Ok(Grid {
        total,
        cutoff,
        shift,
    })
}

/// Distribute N = 10^places units. If L units remain after flooring,
/// the remainders sum to L. The L-th largest remainder must be at least
/// 1/n. The first L−1 sum to at most L−1 and at most n terms remain.
/// Thus a quota below 1/n can be skipped even in the presence of ties.
/// Keep only the active rows and their floor counts. Recompute residues
/// during selection so a long chain of close exponents needs just one aligned
/// total and a constant number of equally wide temporaries.
fn apportion(weights: &[Decimal], places: usize) -> Result<Vec<Decimal>, ConversionError> {
    let Grid {
        total,
        cutoff,
        shift,
    } = grid(weights, places)?;
    let ten = BigUint::from(10u8);
    let mut left = num_traits::Pow::pow(&ten, places);
    let top = weights
        .iter()
        .map(Decimal::adjusted)
        .max()
        .ok_or(ConversionError::Invalid)?;
    let width = places
        .checked_add(weights.len().ilog10() as usize)
        .and_then(|n| n.checked_add(1))
        .ok_or(ConversionError::Range)?;
    let mut rows = Vec::new();
    let exponent = -(places as i64);
    let mut shares = Vec::new();
    shares
        .try_reserve_exact(weights.len())
        .map_err(|_| ConversionError::Range)?;
    shares.resize(
        weights.len(),
        Decimal::raw(false, crate::Small(0), exponent),
    );
    for (index, weight) in weights.iter().enumerate() {
        // W ≥ 10^top. Below this window N w_i/W < 10^(−digits(n)).
        if weight.exponent() < cutoff || top.abs_diff(weight.adjusted()) > width as u64 {
            continue;
        }
        let offset = usize::try_from(weight.exponent().abs_diff(cutoff))
            .ok()
            .and_then(|d| d.checked_add(shift))
            .ok_or(ConversionError::Range)?;
        let count = (weight.coefficient() * num_traits::Pow::pow(&ten, offset)) / &total;
        left -= &count;
        rows.try_reserve(1).map_err(|_| ConversionError::Range)?;
        rows.push((index, weight, offset, count));
    }
    let remaining = left.to_usize().ok_or(ConversionError::Range)?;
    if remaining > rows.len() {
        return Err(ConversionError::Invalid);
    }
    if remaining != 0 && remaining < rows.len() {
        let residue = |(_, weight, offset, count): &(usize, &Decimal, usize, BigUint)| {
            weight.coefficient() * num_traits::Pow::pow(&ten, *offset) - count * &total
        };
        // The winners need no ordering among themselves. Select the
        // first loser, using original indices for deterministic ties.
        rows.select_nth_unstable_by(remaining, |a, b| {
            residue(b).cmp(&residue(a)).then(a.0.cmp(&b.0))
        });
    }
    for (rank, (i, _, _, mut count)) in rows.into_iter().enumerate() {
        if rank < remaining {
            count += 1u8;
        }
        *shares.get_mut(i).ok_or(ConversionError::Invalid)? =
            Decimal::raw(false, count.into(), exponent);
    }
    Ok(shares)
}

impl Pcg32 {
    /// Draw a quantized Dirichlet variate with at least two positive shapes.
    ///
    /// The continuous construction normalizes independent unit-scale
    /// gamma variates. This simulation uses one [`Self::gamma`] draw
    /// per coordinate in input order, with `places + 24` significant
    /// digits. It inherits the finite midpoint grid and the inverse
    /// solver's accuracy.
    ///
    /// Choose the number of **fractional places** so that the gamma
    /// inverse supports `places + 24` digits. With zero places the
    /// largest weight gets the entire unit. The returned components
    /// have exponent `-places` and sum to one exactly. Largest remainders
    /// get the last units, with earlier indices winning ties. Each
    /// component differs from its exact share of the guarded draws by
    /// less than one grid unit. This bound covers quantization only.
    /// The guarded weights are positive, but quantization can produce
    /// zero coordinates or a coordinate equal to one.
    ///
    /// Success consumes two raw words per component. An error leaves
    /// the stream unchanged, so repeating the same call repeats the
    /// failure.
    ///
    /// # Errors
    ///
    /// Nonfinite parameters give [`ConversionError::NonFinite`].
    /// Fewer than two components or a nonpositive shape gives
    /// [`ConversionError::Invalid`]. [`ConversionError::Range`] covers
    /// unsupported places, an unresolved or underflowing gamma inverse,
    /// storage exhaustion, or alignment overflow.
    ///
    /// ```
    /// use numkit::{Decimal as D, sampling::Pcg32};
    /// let mut stream = Pcg32::new(42, 54)?;
    /// let mut replay = stream.clone();
    /// let alpha = [1, 2, 3].map(D::from);
    /// let shares = stream.dirichlet(&alpha, 6)?;
    /// assert!(shares.iter().all(|x| x.exponent() == -6));
    /// assert_eq!(shares.into_iter().sum::<D>(), D::ONE);
    /// replay.advance(6);
    /// assert_eq!(stream, replay);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn dirichlet(
        &mut self,
        shapes: &[Decimal],
        places: usize,
    ) -> Result<Vec<Decimal>, ConversionError> {
        if shapes.len() < 2 {
            return Err(ConversionError::Invalid);
        }
        for a in shapes {
            check_shape(a)?;
        }
        let precision = places.checked_add(24).ok_or(ConversionError::Range)?;
        let mut trial = self.clone();
        let mut weights = Vec::new();
        weights
            .try_reserve_exact(shapes.len())
            .map_err(|_| ConversionError::Range)?;
        for a in shapes {
            weights.push(trial.gamma(a, &Decimal::ONE, precision)?);
        }
        let shares = apportion(&weights, places)?;
        *self = trial;
        Ok(shares)
    }
}

#[cfg(test)]
mod tests {
    use alloc::vec::Vec;

    use super::{ConversionError, Decimal as D, apportion, grid};

    #[test]
    fn sparse_tail_preserves_ties_without_cumulative_shifts() -> Result<(), ConversionError> {
        // Every adjacent pair is a million places apart. A separate
        // dense coefficient per shifted term would need over a GiB.
        let mut weights: Vec<_> = (1..=32_768i64)
            .map(|i| D::from_parts(false, 1u8.into(), -i * 1_000_000))
            .collect::<Result<_, _>>()?;
        weights.extend([D::from(3), D::ONE]);
        let g = grid(&weights, 1)?;
        assert_eq!(g.cutoff, 0);
        assert_eq!(g.total, 401u32.into());
        let shares = apportion(&weights, 1)?;
        let (head, tail) = shares.split_at(32_768);
        assert!(head.iter().all(|x| x.is_zero() && x.exponent() == -1));
        assert_eq!(tail, [D::new(7, 1), D::new(3, 1)]);
        Ok(())
    }

    #[test]
    fn close_exponent_chain_keeps_a_small_decisive_remainder() -> Result<(), ConversionError> {
        // A dense run of powers below the leading pair has no large
        // gap. Its positive sum still breaks their half-unit tie.
        let mut weights = Vec::from([D::from(3), D::ONE]);
        weights.extend((2..=512).map(|i| D::new(1, i)));
        let shares = apportion(&weights, 1)?;
        let (pair, tail) = shares.split_at(2);
        assert_eq!(pair, [D::new(7, 1), D::new(3, 1)]);
        assert!(tail.iter().all(D::is_zero));
        Ok(())
    }

    #[test]
    fn ordered_ties_and_exponent_span() -> Result<(), ConversionError> {
        // Same numerical weights, three different coefficient exponents.
        let thirds = [D::ONE, D::new(100, 2), D::new(10, 1)];
        assert_eq!(apportion(&thirds, 1)?, [4, 3, 3].map(|x| D::new(x, 1)));
        let quarters = [D::ONE, D::ONE, D::ONE, D::ONE];
        assert_eq!(apportion(&quarters, 1)?, [3, 3, 2, 2].map(|x| D::new(x, 1)));
        assert_eq!(
            apportion(&quarters, 2)?,
            [25, 25, 25, 25].map(|x| D::new(x, 2))
        );
        let spread = [D::new(1, 4096), D::ONE];
        let pair = apportion(&spread, 72)?;
        assert_eq!(pair, [D::ZERO, D::ONE]);
        assert!(pair.iter().all(|x| x.exponent() == -72));
        // A positive tail breaks a half-unit tie in favor of the
        // lighter weight. Dropping it would award the unit to index 0.
        let tied = [D::from(3), D::ONE];
        assert_eq!(apportion(&tied, 1)?, [8, 2].map(|x| D::new(x, 1)));
        let tiny = D::from_parts(false, 1u8.into(), -crate::MAX_EXPONENT)?;
        let perturbed = [D::from(3), D::ONE, tiny, D::new(1, 4097)];
        assert_eq!(
            apportion(&perturbed, 1)?,
            [7, 3, 0, 0].map(|x| D::new(x, 1))
        );
        // An infinitesimal tail also changes the floors when both
        // ideal shares used to be integers. Both units are restored.
        let whole = [D::ONE, D::new(1, 4097), D::ONE];
        assert_eq!(apportion(&whole, 1)?, [5, 0, 5].map(|x| D::new(x, 1)));
        Ok(())
    }
}

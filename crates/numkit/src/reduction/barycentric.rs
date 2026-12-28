//! Global polynomial interpolation on a rational grid.

use alloc::vec::Vec;

#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, Global};
use crate::{Context, ConversionError, Decimal, Rational};

/// The unique polynomial of degree less than n through n distinct nodes.
///
/// Supply rational coordinates in any order. The table borrows the samples
/// and stores a sorted index and one exact barycentric weight per node.
/// Construction takes O(n²) rational operations. Finding a knot takes
/// O(log n) comparisons. Other evaluations take O(n) rational operations.
///
/// The query must be in the closed span of the nodes. The polynomial can
/// overshoot between nodes. For piecewise monotone interpolation, see
/// [`crate::PchipTable`].
///
/// ```
/// use numkit::{BarycentricTable, Rational as R};
///
/// let points = [(2, 4), (0, 0), (1, 1)].map(|(x, y)| (R::from_integer(x), R::from_integer(y)));
/// let table = BarycentricTable::new(&points)?;
/// let x = R::new(3, 2)?;
/// assert_eq!(table.at_with_derivative(&x)?, (R::new(9, 4)?, R::from_integer(3)));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Clone, Debug)]
pub struct BarycentricTable<'a, #[cfg(has_allocator_api)] A: Allocator = Global> {
    /// References to the original samples, ordered by increasing coordinate.
    #[cfg(not(has_allocator_api))]
    points: Vec<&'a (Rational, Rational)>,
    /// Storage allocated by the caller.
    #[cfg(has_allocator_api)]
    points: Vec<&'a (Rational, Rational), A>,
    /// Exact reciprocal products in increasing coordinate order.
    #[cfg(not(has_allocator_api))]
    weights: Vec<Rational>,
    /// Storage allocated by the caller.
    #[cfg(has_allocator_api)]
    weights: Vec<Rational, A>,
}

impl<'a> BarycentricTable<'a> {
    /// Maximum number of nodes, bounding construction to 130,816 distinct pairs.
    pub const MAX_NODES: usize = 512;

    /// Maximum bits in either reduced component of an input or intermediate.
    /// A single rational operation may use larger temporary integers.
    pub const MAX_COMPONENT_BITS: usize = 65_536;

    /// Precompute the reciprocal products for a nonempty grid. A singleton
    /// represents a constant polynomial on its one-point domain.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for an empty grid or repeated
    /// coordinate. Returns [`ConversionError::Range`] for more than
    /// [`Self::MAX_NODES`] points or an input or weight calculation
    /// exceeding [`BarycentricTable::MAX_COMPONENT_BITS`].
    pub fn new(samples: &'a [(Rational, Rational)]) -> Result<Self, ConversionError> {
        Self::build(
            samples,
            #[cfg(has_allocator_api)]
            Global,
        )
    }
}

impl<'a, #[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, BarycentricTable, 'a) {
    /// Allocate the table in `allocator` on Rust 1.100+. Rational values
    /// continue to own their components independently.
    ///
    /// # Errors
    ///
    /// The same input checks as [`BarycentricTable::new`] apply.
    #[cfg(has_allocator_api)]
    pub fn new_in(
        samples: &'a [(Rational, Rational)],
        allocator: A,
    ) -> Result<Self, ConversionError> {
        Self::build(samples, allocator)
    }

    /// Validate the samples and build the table in the selected storage.
    fn build(
        samples: &'a [(Rational, Rational)],
        #[cfg(has_allocator_api)] allocator: A,
    ) -> Result<Self, ConversionError> {
        if samples.is_empty() {
            return Err(ConversionError::Invalid);
        }
        if samples.len() > BarycentricTable::MAX_NODES {
            return Err(ConversionError::Range);
        }
        for (x, y) in samples {
            check(x)?;
            check(y)?;
        }
        let mut points = vec_in!(samples.len(), allocator.clone());
        points.extend(samples.iter());
        points.sort_unstable_by(|a, b| a.0.cmp(&b.0));
        if points
            .iter()
            .zip(points.iter().skip(1))
            .any(|(a, b)| a.0 == b.0)
        {
            return Err(ConversionError::Invalid);
        }

        // Visit each unordered pair once. Before inversion each entry is
        // the product of differences with all other nodes visited so far.
        let mut weights: allocated!(A, Vec, Rational) = vec_in!(points.len(), allocator);
        for (x, _) in &points {
            let mut product = Rational::ONE;
            for ((other, _), previous) in points.iter().zip(&mut weights) {
                let gap = bounded(x - other)?;
                product = bounded(product * &gap)?;
                *previous = bounded(&*previous * -gap)?;
            }
            weights.push(product);
        }
        for weight in &mut weights {
            *weight = weight.checked_recip()?;
        }
        Ok(Self { points, weights })
    }

    /// Exact weights `1 / ∏(xᵢ − xⱼ)` over all j ≠ i, in ascending x order.
    pub const fn weights(&self) -> &[Rational] {
        self.weights.as_slice()
    }

    /// Evaluate the polynomial exactly. A knot returns its original ordinate.
    ///
    /// # Errors
    ///
    /// Rejects extrapolation and inputs or intermediates exceeding
    /// [`BarycentricTable::MAX_COMPONENT_BITS`] with [`ConversionError::Range`].
    pub fn at(&self, x: &Rational) -> Result<Rational, ConversionError> {
        Ok(self.evaluate::<false>(x)?.0)
    }

    /// Return the exact value and derivative, including at knots.
    ///
    /// # Errors
    ///
    /// As for [`Self::at`]. Derivative terms can exceed the component limit
    /// even when the value fits.
    pub fn at_with_derivative(
        &self,
        x: &Rational,
    ) -> Result<(Rational, Rational), ConversionError> {
        self.evaluate::<true>(x)
    }

    /// Compute the exact interpolant, then round once in the supplied
    /// decimal context. The context records the final division flags.
    ///
    /// # Errors
    ///
    /// As for [`Self::at`]. An exact context also rejects nonterminating
    /// decimals with [`ConversionError::Inexact`].
    pub fn at_decimal(&self, x: &Rational, cx: &mut Context) -> Result<Decimal, ConversionError> {
        let (n, d) = self.at(x)?.into_parts();
        super::big::ratio(cx, Decimal::from(n), Decimal::from(d))
    }

    /// At a knot xᵢ use the limiting derivative of the barycentric ratio.
    /// Subtract the ordinate first so constant data contribute zero.
    fn knot_slope(&self, i: usize) -> Result<Rational, ConversionError> {
        let ((x, y), weight) = self
            .points
            .get(i)
            .zip(self.weights.get(i))
            .ok_or(ConversionError::Invalid)?;
        let mut sum = Rational::ZERO;
        for ((a, b), w) in self.points.iter().zip(&self.weights) {
            if x != a {
                let gap = bounded(x - a)?;
                let slope = ratio(&bounded(b - y)?, &gap)?;
                sum = bounded(sum + bounded(w * slope)?)?;
            }
        }
        ratio(&sum, weight)
    }

    /// Off the grid, use the second barycentric formula. Each term t in
    /// the denominator has derivative −t/(x − xᵢ). Accumulate both sums
    /// of negated derivatives only when a slope was requested.
    fn evaluate<const BOTH: bool>(
        &self,
        x: &Rational,
    ) -> Result<(Rational, Rational), ConversionError> {
        check(x)?;
        match self.points.binary_search_by(|point| point.0.cmp(x)) {
            Ok(i) => {
                let (_, y) = self.points.get(i).ok_or(ConversionError::Invalid)?;
                let slope = if BOTH {
                    self.knot_slope(i)?
                } else {
                    Rational::ZERO
                };
                return Ok((y.clone(), slope));
            }
            Err(i) if i == 0 || i == self.points.len() => return Err(ConversionError::Range),
            Err(_) => {}
        }
        let (mut n, mut d) = (Rational::ZERO, Rational::ZERO);
        let (mut dn, mut dd) = (Rational::ZERO, Rational::ZERO);
        for ((a, b), w) in self.points.iter().zip(&self.weights) {
            let gap = bounded(x - a)?;
            let term = ratio(w, &gap)?;
            n = bounded(n + bounded(&term * b)?)?;
            d = bounded(d + &term)?;
            if BOTH {
                let t = ratio(&term, &gap)?;
                dn = bounded(dn + bounded(&t * b)?)?;
                dd = bounded(dd + t)?;
            }
        }
        let value = ratio(&n, &d)?;
        let slope = if BOTH {
            let diff = bounded(bounded(&value * dd)? - dn)?;
            ratio(&diff, &d)?
        } else {
            Rational::ZERO
        };
        Ok((value, slope))
    }
}

/// Inspect the component widths without copying either magnitude.
pub(super) fn check(x: &Rational) -> Result<(), ConversionError> {
    let words = BarycentricTable::MAX_COMPONENT_BITS / 64;
    if x.numerator_limbs().len() > words || x.denominator_limbs().len() > words {
        return Err(ConversionError::Range);
    }
    Ok(())
}

/// Limit growth after reduction and before using the next operand.
pub(super) fn bounded(x: Rational) -> Result<Rational, ConversionError> {
    check(&x)?;
    Ok(x)
}

/// Divide exact terms within the same component budget.
fn ratio(n: &Rational, d: &Rational) -> Result<Rational, ConversionError> {
    bounded(n.checked_div(d)?)
}

//! Piecewise cubic Hermite interpolation on an exact rational grid.
use alloc::vec::Vec;

#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, Global};
use crate::{ConversionError, Rational};

mod spline;
pub use spline::CubicSpline;

/// A shape-preserving piecewise cubic Hermite interpolant (PCHIP).
///
/// The table borrows the points and stores one exact slope per knot. Each
/// piece is monotone between its endpoints and adjacent pieces share a first
/// derivative. The second derivative may jump at a knot. Two points give a
/// straight line.
///
/// Construction takes O(n) rational operations. A lookup uses O(log n)
/// comparisons and evaluates at most one cubic. The sizes of intermediate
/// numerators and denominators depend on the data and query.
///
/// ```
/// use numkit::{PchipTable, Rational as R};
///
/// let points = [(0, 0), (1, 1), (2, 4)].map(|(x, y)| (R::from_integer(x), R::from_integer(y)));
/// let table = PchipTable::new(&points)?;
/// assert_eq!(table.at(&R::new(1, 2)?)?, R::new(5, 16)?);
/// assert_eq!(table.at_with_derivative(&R::ONE)?, (R::ONE, R::new(3, 2)?));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Clone, Debug)]
pub struct PchipTable<'a, #[cfg(has_allocator_api)] A: Allocator = Global> {
    /// Samples in strictly increasing coordinate order.
    points: &'a [(Rational, Rational)],
    /// First derivatives in the same order as the samples.
    #[cfg(not(has_allocator_api))]
    slopes: Vec<Rational>,
    /// Storage allocated by the caller.
    #[cfg(has_allocator_api)]
    slopes: Vec<Rational, A>,
}

impl<'a> PchipTable<'a> {
    /// Validate the grid and compute shape-preserving slopes. Interior
    /// slopes use the Fritsch–Butland weighted harmonic mean, or zero at
    /// a sign change or a flat interval. The endpoints use limited
    /// one-sided three-point estimates.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for fewer than two points or
    /// coordinates that are not strictly increasing.
    pub fn new(points: &'a [(Rational, Rational)]) -> Result<Self, ConversionError> {
        Self::build(
            points,
            #[cfg(has_allocator_api)]
            Global,
        )
    }
}

impl<'a, #[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, PchipTable, 'a) {
    /// Allocate the table in `allocator` on Rust 1.100+. Rational values
    /// continue to own their components independently.
    ///
    /// # Errors
    ///
    /// The same input checks as [`PchipTable::new`] apply.
    #[cfg(has_allocator_api)]
    pub fn new_in(
        points: &'a [(Rational, Rational)],
        allocator: A,
    ) -> Result<Self, ConversionError> {
        Self::build(points, allocator)
    }

    /// Validate the samples and build the table in the selected storage.
    fn build(
        points: &'a [(Rational, Rational)],
        #[cfg(has_allocator_api)] allocator: A,
    ) -> Result<Self, ConversionError> {
        let [a, b, rest @ ..] = points else {
            return Err(ConversionError::Invalid);
        };
        let mut left = Secant::new(a, b)?;
        let mut slopes = vec_in!(points.len(), allocator);
        let [c, tail @ ..] = rest else {
            slopes.extend([left.slope.clone(), left.slope]);
            return Ok(Self { points, slopes });
        };
        let mut right = Secant::new(b, c)?;
        slopes.push(left.endpoint(&right));
        slopes.push(left.interior(&right));
        for (a, b) in rest.iter().zip(tail) {
            left = right;
            right = Secant::new(a, b)?;
            slopes.push(left.interior(&right));
        }
        slopes.push(right.endpoint(&left));
        Ok(Self { points, slopes })
    }

    /// Exact first derivatives at the knots in input order.
    pub const fn slopes(&self) -> &[Rational] {
        self.slopes.as_slice()
    }

    /// Evaluate on the closed domain. A knot returns its original ordinate.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] for queries outside the grid.
    pub fn at(&self, x: &Rational) -> Result<Rational, ConversionError> {
        Ok(evaluate::<false>(self.points, &self.slopes, x)?.0)
    }

    /// Return the exact value and first derivative, including the one-sided
    /// derivative at either endpoint.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] for queries outside the grid.
    pub fn at_with_derivative(
        &self,
        x: &Rational,
    ) -> Result<(Rational, Rational), ConversionError> {
        evaluate::<true>(self.points, &self.slopes, x)
    }
}

/// Evaluate the cubic in the local coordinate t = (x − x₀) / h.
/// The second Horner recurrence differentiates with respect to t.
fn evaluate<const BOTH: bool>(
    points: &[(Rational, Rational)],
    slopes: &[Rational],
    x: &Rational,
) -> Result<(Rational, Rational), ConversionError> {
    let i = points.partition_point(|p| p.0 < *x);
    let (before, after) = points.split_at(i);
    let (left, right) = slopes.split_at(i);
    let (b, m1) = after
        .first()
        .zip(right.first())
        .ok_or(ConversionError::Range)?;
    if b.0 == *x {
        return Ok((b.1.clone(), if BOTH { m1.clone() } else { Rational::ZERO }));
    }
    let (a, m0) = before
        .last()
        .zip(left.last())
        .ok_or(ConversionError::Range)?;
    if a.1 == b.1 && *m0 == Rational::ZERO && *m1 == Rational::ZERO {
        return Ok((a.1.clone(), Rational::ZERO));
    }

    let h = &b.0 - &a.0;
    let t = (x - &a.0) / &h;
    let delta = &b.1 - &a.1;
    let linear = &h * m0;
    let cubic = &h * m1 + &linear - &delta - &delta;
    let quadratic = delta - &linear - &cubic;
    let p = cubic.mul_add(&t, &quadratic);
    let q = p.mul_add(&t, &linear);
    let derivative = if BOTH {
        cubic.mul_add(&t, &p).mul_add(&t, &q) / h
    } else {
        Rational::ZERO
    };
    Ok((q.mul_add(&t, &a.1), derivative))
}

/// Only two successive intervals are needed to compute a knot slope.
struct Secant {
    /// Positive horizontal spacing h.
    width: Rational,
    /// Signed change in ordinate per unit of x.
    slope: Rational,
}

impl Secant {
    /// Validate the interval before dividing by its width.
    fn new(a: &(Rational, Rational), b: &(Rational, Rational)) -> Result<Self, ConversionError> {
        if a.0 >= b.0 {
            return Err(ConversionError::Invalid);
        }
        let width = &b.0 - &a.0;
        let slope = (&b.1 - &a.1) / &width;
        Ok(Self { width, slope })
    }

    /// Weight each reciprocal slope by the combined width plus the width
    /// of the opposite interval. Equal nonzero signs prevent cancellation.
    fn interior(&self, next: &Self) -> Rational {
        let a = &self.slope;
        let b = &next.slope;
        if *a == Rational::ZERO
            || *b == Rational::ZERO
            || (*a < Rational::ZERO) != (*b < Rational::ZERO)
        {
            return Rational::ZERO;
        }
        let span = &self.width + &next.width;
        let w1 = &span + &next.width;
        let w2 = span + &self.width;
        (&w1 + &w2) / (w1 / a + w2 / b)
    }

    /// Estimate the outer derivative from the two nearest secants. Limit
    /// it to the interval between zero and three times the outer secant.
    fn endpoint(&self, inner: &Self) -> Rational {
        let d = &self.slope;
        if *d == Rational::ZERO {
            return Rational::ZERO;
        }
        let estimate = d + &self.width * (d - &inner.slope) / (&self.width + &inner.width);
        let limit = Rational::from_integer(3) * d;
        if *d < Rational::ZERO {
            estimate.clamp(limit, Rational::ZERO)
        } else {
            estimate.clamp(Rational::ZERO, limit)
        }
    }
}

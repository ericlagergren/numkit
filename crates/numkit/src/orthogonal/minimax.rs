//! Uniform approximation of a finite Chebyshev series on [−1, 1].

use super::{ChebyshevSeries, ChebyshevTruncation};
use crate::Rational;

/// Bounds on the smallest possible uniform value error on [−1, 1]
/// among polynomials of at most the requested degree.
///
/// The upper bound is attained or improved by the returned truncation.
/// The lower bound applies even if real coefficients are allowed.
/// Both bounds refer to the supplied finite series. Approximation of
/// a separate target function requires its own error estimate.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ChebyshevMinimaxBounds<'a> {
    /// Truncated candidate and its uniform error bounds.
    truncation: ChebyshevTruncation<'a>,
    /// Largest absolute alternating average above the target degree.
    lower_bound: Rational,
    /// First degree giving a maximal nonzero average.
    witness_degree: Option<u32>,
}

impl<'a> ChebyshevMinimaxBounds<'a> {
    /// The retained series, including its value and derivative bounds.
    pub const fn truncation(&self) -> &ChebyshevTruncation<'a> {
        &self.truncation
    }

    /// A lower bound on the best possible uniform value error.
    pub const fn lower_bound(&self) -> &Rational {
        &self.lower_bound
    }

    /// An upper bound on the uniform value error of the truncation.
    pub const fn upper_bound(&self) -> &Rational {
        &self.truncation.value_error
    }

    /// The smallest j above the target degree whose alternating
    /// average gives the lower bound. Returns `None` for zero error.
    pub const fn witness_degree(&self) -> Option<u32> {
        self.witness_degree
    }

    /// Equal bounds prove the truncation minimizes the uniform value
    /// error. Unequal bounds leave optimality undecided.
    pub fn certifies_minimax(&self) -> bool {
        self.lower_bound() == self.upper_bound()
    }
}

impl<'a> ChebyshevSeries<'a> {
    /// Bound the best uniform approximation error on [−1, 1] for
    /// polynomials of degree at most `degree`.
    ///
    /// For each j above the target degree, take the alternating average
    /// at cos(rπ/j), r = 0,…,j, with half weight at the endpoints and
    /// total absolute weight one. This annihilates all degrees below j
    /// and selects the coefficients at j, 3j, 5j, … . The absolute
    /// value of their signed sum bounds the error from below.
    /// [Truncation](Self::truncate) supplies the upper bound.
    ///
    /// If the target degree covers the entire series, both bounds are
    /// zero. For degree n, the worst case takes O(n log n) rational
    /// operations and a constant number of rational temporaries. Bit
    /// lengths can grow with the inputs and degree.
    ///
    /// ```
    /// use numkit::{Rational as Q, orthogonal::ChebyshevSeries};
    ///
    /// // x³ = (T₃ + 3T₁)/4. The best quadratic approximation is 3x/4.
    /// let c = [Q::new(1, 4)?, Q::ZERO, Q::new(3, 4)?, Q::ZERO];
    /// let bounds = ChebyshevSeries::new(&c)?.minimax_bounds(2);
    /// assert!(bounds.certifies_minimax());
    /// assert_eq!(bounds.lower_bound(), &Q::new(1, 4)?);
    /// assert_eq!(bounds.witness_degree(), Some(3));
    /// assert_eq!(bounds.truncation().series.evaluate(&Q::ONE), Q::new(3, 4)?);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn minimax_bounds(&self, degree: u32) -> ChebyshevMinimaxBounds<'a> {
        let truncation = self.truncate(degree);
        // Retaining the constant ensures j >= 1. An empty series
        // produces an empty range. A slice of nonzero-sized elements
        // fits isize::MAX bytes, so doubling j fits usize. The series
        // constructor checks that every index fits u32.
        let retained = truncation.series.coefficients().len();
        let coefficients = self.coefficients();
        let mut lower_bound = Rational::ZERO;
        let mut witness_degree = None;
        for j in retained..coefficients.len() {
            let mut sum = Rational::ZERO;
            for c in coefficients.iter().rev().skip(j).step_by(2 * j) {
                sum += c;
            }
            let magnitude = if sum.is_sign_negative() { -sum } else { sum };
            if magnitude > lower_bound {
                lower_bound = magnitude;
                witness_degree = Some(j as u32);
            }
        }
        ChebyshevMinimaxBounds {
            truncation,
            lower_bound,
            witness_degree,
        }
    }
}

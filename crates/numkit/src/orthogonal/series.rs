//! First-kind Chebyshev series with exact rational coefficients.

mod enclose;

use crate::{ConversionError, Rational};

/// A finite sum of first-kind Chebyshev polynomials.
///
/// Coefficients come in descending order, with the full constant last,
/// as returned by [`RationalPolynomial::to_chebyshev`](crate::RationalPolynomial::to_chebyshev).
/// An empty slice represents zero. Clenshaw evaluation takes linear work
/// in rational operations and a constant number of rational temporaries.
/// Their bit lengths can grow with the degree and input sizes.
///
/// ```
/// use numkit::{Rational as Q, orthogonal::ChebyshevSeries};
/// // x² = (T₂ + T₀)/2
/// let c = [Q::new(1, 2)?, Q::ZERO, Q::new(1, 2)?];
/// let s = ChebyshevSeries::new(&c)?;
/// let x = Q::new(1, 3)?;
/// assert_eq!(s.evaluate_with_derivative(&x), (Q::new(1, 9)?, Q::new(2, 3)?));
/// let t = s.truncate(1);
/// assert_eq!(t.series.evaluate(&x), Q::new(1, 2)?);
/// assert_eq!(t.value_error, Q::new(1, 2)?);
/// assert_eq!(t.derivative_error, Q::from_integer(2));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ChebyshevSeries<'a> {
    /// Highest degree first, including any leading zeros.
    coefficients: &'a [Rational],
}

/// A truncated series and uniform absolute error bounds on [−1, 1].
///
/// Both bounds refer to the original finite series. Neither bounds the
/// error of approximating a separate target function by that series.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ChebyshevTruncation<'a> {
    /// The retained low-degree terms, borrowing the original coefficients.
    pub series: ChebyshevSeries<'a>,
    /// Sum of the absolute values of the discarded coefficients.
    pub value_error: Rational,
    /// Sum of k² times the absolute value of each discarded coefficient at degree k.
    pub derivative_error: Rational,
}

/// Every minimax witness must fit its public u32 degree. Count
/// leading zeros and avoid forming u32::MAX + 1 on 32-bit targets.
const fn degree_fits(len: usize) -> bool {
    len.saturating_sub(1) <= u32::MAX as usize
}

impl<'a> ChebyshevSeries<'a> {
    /// Borrow coefficients in descending degree order.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the degree including leading
    /// zeros exceeds `u32::MAX`. Limit lengths and rational component
    /// sizes for untrusted data. Evaluation can exhaust memory.
    pub const fn new(coefficients: &'a [Rational]) -> Result<Self, ConversionError> {
        if !degree_fits(coefficients.len()) {
            return Err(ConversionError::Range);
        }
        Ok(Self { coefficients })
    }

    /// The borrowed coefficients in descending degree order.
    pub const fn coefficients(&self) -> &'a [Rational] {
        self.coefficients
    }

    /// Evaluate exactly at any rational argument.
    pub fn evaluate(&self, x: &Rational) -> Rational {
        self.clenshaw::<false>(x).0
    }

    /// Evaluate the series and its first derivative in one pass.
    pub fn evaluate_with_derivative(&self, x: &Rational) -> (Rational, Rational) {
        self.clenshaw::<true>(x)
    }

    /// Differentiate bₖ = cₖ + 2x bₖ₊₁ − bₖ₊₂ alongside the value recurrence.
    fn clenshaw<const DERIVATIVE: bool>(&self, x: &Rational) -> (Rational, Rational) {
        let Some((constant, terms)) = self.coefficients.split_last() else {
            return (Rational::ZERO, Rational::ZERO);
        };
        let twice = x + x;
        let (mut b, mut next) = (Rational::ZERO, Rational::ZERO);
        let (mut d, mut next_d) = (Rational::ZERO, Rational::ZERO);
        for c in terms {
            if DERIVATIVE {
                let step = &b + &b + &twice * &d - next_d;
                next_d = d;
                d = step;
            }
            let step = c + &twice * &b - next;
            next = b;
            b = step;
        }
        // T₁(x) = x, so the final step uses x in place of 2x.
        let value = constant + x * &b - next;
        let derivative = if DERIVATIVE {
            b + x * d - next_d
        } else {
            Rational::ZERO
        };
        (value, derivative)
    }

    /// Keep degrees at most `degree` and bound the discarded terms on [−1, 1].
    ///
    /// On this interval |Tₖ| ≤ 1 and |T′ₖ| ≤ k². Summing these bounds
    /// weighted by |cₖ| gives uniform bounds even at the endpoints.
    /// A degree above the current degree keeps every term.
    pub fn truncate(&self, degree: u32) -> ChebyshevTruncation<'a> {
        let split = self
            .coefficients
            .len()
            .saturating_sub(1)
            .saturating_sub(degree as usize);
        let (discarded, coefficients) = self.coefficients.split_at(split);
        let mut value_error = Rational::ZERO;
        let mut derivative_error = Rational::ZERO;
        for (i, c) in discarded.iter().enumerate() {
            let k = (self.coefficients.len() - 1 - i) as i128;
            let magnitude = if c.is_sign_negative() { -c } else { c.clone() };
            derivative_error += Rational::from_integer(k * k) * &magnitude;
            value_error += magnitude;
        }
        ChebyshevTruncation {
            series: Self { coefficients },
            value_error,
            derivative_error,
        }
    }
}

/// Check the count boundary without allocating a coefficient slice.
#[cfg(all(test, target_pointer_width = "64"))]
#[test]
fn witness_degree_range() {
    let n = u32::MAX as usize;
    assert!(degree_fits(n + 1));
    assert!(!degree_fits(n + 2));
    assert!(!degree_fits(usize::MAX));
}

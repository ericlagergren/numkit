//! Hyperbolic pairs from exact quarter turns of Cartesian coefficients.
use super::{Coefficient, ComplexBallPolynomial, RealError, context};
use crate::{
    Decimal,
    real::complex_hyperbolic::{clockwise, counterclockwise},
};

impl ComplexBallPolynomial {
    /// Enclose the Taylor coefficients of sinh(P) and cosh(P), in that
    /// order, about zero through degree `order`. For a bound on omitted
    /// terms, use [`Self::truncated_sinh_cosh_on`].
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for orders above 64 or precision
    /// outside 1 through 4096 digits. Arithmetic and reduction limits
    /// of [`Self::sin_cos_series_at`] applied to iP propagate.
    pub fn sinh_cosh_series_at(
        &self,
        order: usize,
        precision: usize,
    ) -> Result<(Self, Self), RealError> {
        context(precision, order)?;
        let (sin, cos) = self
            .times_i_through(order)
            .sin_cos_series_at(order, precision)?;
        Ok((sin.times_neg_i(), cos))
    }

    /// Return the Taylor prefixes of sinh(P) and cosh(P) through degree
    /// `order`, followed by a uniform bound on their joint analytic tail.
    ///
    /// For each choice of coefficients of P and every z in `domain`,
    /// the bound covers sqrt(|sinh(P(z)) − S(z)|² + |cosh(P(z)) − C(z)|²)
    /// for the corresponding exact Taylor prefixes S and C. The first two
    /// results enclose the coefficients of S and C. Keep the domain and
    /// enlarge **both** components of either polynomial image on a sub-box
    /// by the full bound.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit::real::ComplexBallPolynomial;
    ///
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let one = Ball::new(Decimal::ONE, Decimal::ZERO)?;
    /// let unit = Complex::new(one, zero.clone());
    /// let z = ComplexBallPolynomial::new(&[unit.clone(), Complex::new(zero.clone(), zero)])?;
    /// let (s, c, tail) = z.truncated_sinh_cosh_on(2, &unit, 16)?;
    /// assert_eq!(s, z);
    /// assert!(c.evaluate_at(&unit, 16)?.re.contains(&Decimal::new(15, 1)));
    /// assert!(tail > Decimal::ZERO);
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As for [`Self::sinh_cosh_series_at`]. Uncertified exponentials
    /// and unrepresentable bounds from [`Self::truncated_sin_cos_on`]
    /// propagate.
    pub fn truncated_sinh_cosh_on(
        &self,
        order: usize,
        domain: &Coefficient,
        precision: usize,
    ) -> Result<(Self, Self, Decimal), RealError> {
        context(precision, order)?;
        // Rotate the whole input, including terms above the retained
        // order. Multiplying the first tail by −i preserves the norm.
        let (sin, cos, bound) = self
            .times_i_through(self.degree_bound())
            .truncated_sin_cos_on(order, domain, precision)?;
        Ok((sin.times_neg_i(), cos, bound))
    }

    /// Form iP modulo z^(degree + 1), skipping unused high terms.
    fn times_i_through(&self, degree: usize) -> Self {
        let skip = self.degree_bound().saturating_sub(degree);
        Self::normalized(
            self.coefficients
                .iter()
                .skip(skip)
                .map(counterclockwise)
                .collect(),
        )
    }

    /// Convert sin(iP) to sinh(P) without changing the degree.
    fn times_neg_i(self) -> Self {
        Self {
            coefficients: self.coefficients.into_iter().map(clockwise).collect(),
        }
    }
}

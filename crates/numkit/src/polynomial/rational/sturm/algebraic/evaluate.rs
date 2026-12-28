//! Exact evaluation at one algebraic root without introducing
//! independent copies of that root into the defining polynomial.

use super::{
    AlgebraicReal, ConversionError, Rational, RationalPolynomial,
    arithmetic::{Bounds, Operation},
};

/// Evaluate at a recognized rational point. Check both the product
/// and the sum even when a later step could cancel the large value.
fn point(coefficients: &[Rational], x: &Rational) -> Result<AlgebraicReal, ConversionError> {
    x.check_bits(AlgebraicReal::MAX_ENDPOINT_BITS)?;
    let mut y = Rational::ZERO;
    for c in coefficients {
        y *= x;
        y.check_bits(AlgebraicReal::MAX_ENDPOINT_BITS)?;
        y += c;
        y.check_bits(AlgebraicReal::MAX_ENDPOINT_BITS)?;
    }
    AlgebraicReal::try_from(y)
}

/// Horner enclosure on a closed interval of either sign. The exact
/// product extrema occur at corners. Both operations check the sizes
/// of their retained bounds before the next operation.
fn enclose(lead: &Rational, tail: &[Rational], source: &Bounds) -> Result<Bounds, ConversionError> {
    let mut y = (lead.clone(), lead.clone());
    for c in tail {
        let product = Operation::Product.image(&y, source)?;
        y = Operation::Sum.image(&product, &(c.clone(), c.clone()))?;
    }
    Ok(y)
}

impl RationalPolynomial {
    /// Evaluate at one selected real algebraic root. The result is
    /// exact and has defining degree at most the degree of the input
    /// root. A zero or constant polynomial gives a rational point.
    ///
    /// The initial closed image is computed by exact interval Horner
    /// evaluation. Allow up to `steps` bisections of the input to
    /// isolate a single result. `Ok(None)` means the image still
    /// contains more than one distinct candidate. The input is unchanged.
    ///
    /// ```
    /// use numkit::{AlgebraicReal as A, Rational as Q, RationalPolynomial as P};
    /// let n = Q::from_integer;
    /// let p = P::new([1, 0, 0, 0, 0, 0, -2].map(n));
    /// let x = A::new(p, n(1)..=n(2))?;
    /// let f = P::new([1, 1, 1].map(n));
    /// let y = f.evaluate_algebraic(&x, 8)?.unwrap();
    /// assert_eq!(y.polynomial().degree(), Some(6));
    /// assert!(y.try_cmp_rational(&n(3))?.is_gt());
    /// assert!(y.try_cmp_rational(&n(4))?.is_lt());
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] for excessive work or size.
    /// The polynomial being evaluated must satisfy the degree and
    /// coefficient limits of [`AlgebraicReal::new`]. Each retained
    /// Horner product and sum must fit [`AlgebraicReal::MAX_ENDPOINT_BITS`].
    /// The limits of [`AlgebraicReal::checked_add`] on samples, result
    /// coefficients and step budgets apply.
    pub fn evaluate_algebraic(
        &self,
        x: &AlgebraicReal,
        steps: u32,
    ) -> Result<Option<AlgebraicReal>, ConversionError> {
        if steps > AlgebraicReal::MAX_STEPS
            || self.degree().is_some_and(|d| d > AlgebraicReal::MAX_DEGREE)
        {
            return Err(ConversionError::Range);
        }
        AlgebraicReal::check_coefficients(self)?;
        let Some((lead, tail)) = self.coefficients().split_first() else {
            return AlgebraicReal::try_from(Rational::ZERO).map(Some);
        };
        if tail.is_empty() {
            return AlgebraicReal::try_from(lead.clone()).map(Some);
        }
        if let Some(q) = x.known_point()? {
            return point(self.coefficients(), &q).map(Some);
        }
        let mut source = (x.lower.clone(), x.upper.clone());
        let bounds = enclose(lead, tail, &source)?;
        if let [constant] = tail {
            return x.checked_affine(lead, constant).map(Some);
        }

        // For monic p, Res_z(p(z), t−f(z)) is the product of
        // t−f(α) over roots α of p, counted with multiplicity.
        let degree = x.polynomial.degree().ok_or(ConversionError::Invalid)?;
        let polynomial = x.resultant_image(degree, |t| Self::new([t.clone()]) - self)?;
        AlgebraicReal::isolate_image(polynomial, bounds, steps, |_, _| {
            x.bisect(&mut source)?;
            enclose(lead, tail, &source)
        })
    }
}

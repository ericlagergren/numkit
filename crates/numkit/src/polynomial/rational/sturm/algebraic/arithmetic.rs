//! Exact operations from resultants and image isolation.

use alloc::vec::Vec;
use core::ops::Bound::Included;

use super::{
    AlgebraicReal, BigInt, ConversionError, Rational, RationalPolynomial, common_denominator,
};

/// Binary resultants and p(tⁿ) multiply degrees.
pub(super) fn product_degree(m: usize, n: usize) -> Result<usize, ConversionError> {
    m.checked_mul(n).ok_or(ConversionError::Range)
}

/// A polynomial of degree d, or its interpolation grid, requires d+1 slots.
pub(super) fn buffer(degree: usize) -> Result<Vec<Rational>, ConversionError> {
    let len = degree.checked_add(1).ok_or(ConversionError::Range)?;
    let mut row = Vec::new();
    row.try_reserve_exact(len)
        .map_err(|_| ConversionError::Range)?;
    Ok(row)
}

/// At 0 ≤ t ≤ d the absolute value is below (d+1) max(1,d)^d 2^B,
/// where B bounds coefficient numerators. The denominator divides
/// the common denominator. Round the two logarithms up separately.
/// Saturation only weakens this early check, never the final limits.
fn sample_bits(degree: usize) -> u64 {
    let d = degree as u64;
    let terms = u64::from(u64::BITS - d.leading_zeros());
    let base = u64::from(u64::BITS - d.saturating_sub(1).leading_zeros());
    (AlgebraicReal::MAX_COEFFICIENT_BITS + AlgebraicReal::MAX_DENOMINATOR_BITS + terms)
        .saturating_add(d.saturating_mul(base))
}

/// Closed rational interval under refinement.
pub(super) type Bounds = (Rational, Rational);

/// Operations with a polynomial elimination formula. Division uses
/// multiplication after the checked change of variable y ↦ 1/y.
#[derive(Clone, Copy)]
pub(super) enum Operation {
    /// x + y.
    Sum,
    /// x − y.
    Difference,
    /// x · y.
    Product,
}

impl Operation {
    /// Substitute the second root in terms of the first root and the
    /// candidate output t. For products, clear x from the denominator:
    /// x^n q(t/x) has leading coefficient q(0) and constant term t^n
    /// for monic q. This formula also applies at x = 0.
    fn substitute(self, q: &RationalPolynomial, t: &Rational) -> RationalPolynomial {
        match self {
            Self::Sum => q.compose(&RationalPolynomial::new([-Rational::ONE, t.clone()])),
            Self::Difference => q.compose(&RationalPolynomial::new([Rational::ONE, -t])),
            Self::Product => {
                let mut power = Rational::ONE;
                let mut terms = Vec::with_capacity(q.coefficients().len());
                for c in q.coefficients().iter().rev() {
                    terms.push(c * &power);
                    power *= t;
                }
                RationalPolynomial::new(terms)
            }
        }
    }

    /// Enclose the image of the two current intervals by exact endpoint
    /// arithmetic. Only the retained bounds enter a Sturm query.
    pub(super) fn image(self, (a, b): &Bounds, (c, d): &Bounds) -> Result<Bounds, ConversionError> {
        let (lower, upper) = match self {
            Self::Sum => (a + c, b + d),
            Self::Difference => (a - d, b - c),
            Self::Product => {
                let mut corners = [a * c, a * d, b * c, b * d];
                corners.sort_unstable();
                let [lo, _, _, hi] = corners;
                (lo, hi)
            }
        };
        lower.check_bits(AlgebraicReal::MAX_ENDPOINT_BITS)?;
        upper.check_bits(AlgebraicReal::MAX_ENDPOINT_BITS)?;
        Ok((lower, upper))
    }
}

impl AlgebraicReal {
    /// The resultant for monic p is the product of the substituted
    /// polynomial over the roots of p, with multiplicity. The degree
    /// of the substituted polynomial may therefore drop at a sample
    /// without changing the scale. An identically zero sample gives zero.
    pub(super) fn resultant_image(
        &self,
        degree: usize,
        substitute: impl Fn(&Rational) -> RationalPolynomial,
    ) -> Result<RationalPolynomial, ConversionError> {
        let mut nodes = buffer(degree)?;
        let mut values = buffer(degree)?;
        let p = self.polynomial.clone().monic();
        let bits = sample_bits(degree);
        for i in 0..=degree {
            let t = Rational::from_integer(i as i128);
            let value = p.resultant(&substitute(&t));
            value.check_bits(bits)?;
            nodes.push(t);
            values.push(value);
        }
        let limit = AlgebraicReal::MAX_DENOMINATOR_BITS;
        if common_denominator(&values, limit).bits() > limit {
            return Err(ConversionError::Range);
        }
        // For differences the leading sign is (−1)^degree.
        let polynomial = RationalPolynomial::from_lagrange(&nodes, &values)?.monic();
        if polynomial.degree() != Some(degree) {
            return Err(ConversionError::Invalid);
        }
        Ok(polynomial)
    }

    /// Recognize exact points, zero and roots of a linear square-free
    /// factor. A positive-width interval alone does not imply irrationality.
    pub(super) fn known_point(&self) -> Result<Option<Rational>, ConversionError> {
        if self.lower == self.upper {
            return Ok(Some(self.lower.clone()));
        }
        if self.compare_at(&Rational::ZERO).is_eq() {
            return Ok(Some(Rational::ZERO));
        }
        if let [constant] = self.factor.tail.as_slice() {
            let numerator = if self.factor.lead < BigInt::ZERO {
                constant.clone()
            } else {
                -constant
            };
            return Rational::from_ratio(numerator, self.factor.lead.magnitude().clone()).map(Some);
        }
        Ok(None)
    }

    /// Reduce a known rational operand to a change of variable.
    fn with_point(&self, other: &Self, op: Operation) -> Result<Option<Self>, ConversionError> {
        let a = self.known_point()?;
        let b = other.known_point()?;
        let result = match (a, b) {
            (Some(a), Some(b)) => Self::try_from(match op {
                Operation::Sum => a + b,
                Operation::Difference => a - b,
                Operation::Product => a * b,
            })?,
            (Some(x), None) => match op {
                Operation::Sum => other.checked_affine(&Rational::ONE, &x)?,
                Operation::Difference => other.checked_affine(&-Rational::ONE, &x)?,
                Operation::Product => other.checked_affine(&x, &Rational::ZERO)?,
            },
            (None, Some(y)) => match op {
                Operation::Sum => self.checked_affine(&Rational::ONE, &y)?,
                Operation::Difference => self.checked_affine(&Rational::ONE, &-y)?,
                Operation::Product => self.checked_affine(&y, &Rational::ZERO)?,
            },
            (None, None) => return Ok(None),
        };
        Ok(Some(result))
    }

    /// Isolate one conjugate of the result. One step bisects one
    /// operand. Alternate while both have positive width, so neither
    /// operand can keep a false candidate in the image indefinitely.
    fn combine(
        &self,
        other: &Self,
        op: Operation,
        steps: u32,
    ) -> Result<Option<Self>, ConversionError> {
        if matches!(op, Operation::Difference) && self == other {
            return Self::try_from(Rational::ZERO).map(Some);
        }
        if let Some(point) = self.with_point(other, op)? {
            return Ok(Some(point));
        }
        let mut a = (self.lower.clone(), self.upper.clone());
        let mut b = (other.lower.clone(), other.upper.clone());
        let bounds = op.image(&a, &b)?;
        let q = other.polynomial.clone().monic();
        let degree = product_degree(
            self.polynomial.degree().ok_or(ConversionError::Invalid)?,
            q.degree().ok_or(ConversionError::Invalid)?,
        )?;
        let polynomial = self.resultant_image(degree, |t| op.substitute(&q, t))?;
        Self::isolate_image(polynomial, bounds, steps, |_, used| {
            if b.0 == b.1 || (a.0 != a.1 && used.is_multiple_of(2)) {
                self.bisect(&mut a)?;
            } else {
                other.bisect(&mut b)?;
            }
            op.image(&a, &b)
        })
    }

    /// Certify that an image contains a single distinct root. Each
    /// refinement must retain the selected root and check the new bounds.
    pub(super) fn isolate_image(
        polynomial: RationalPolynomial,
        mut bounds: Bounds,
        steps: u32,
        mut refine: impl FnMut(Bounds, u32) -> Result<Bounds, ConversionError>,
    ) -> Result<Option<Self>, ConversionError> {
        let counter = Self::checked_counter(&polynomial)?;
        let mut used = 0;
        loop {
            let (lo, hi) = bounds;
            let count = counter.count((Included(&lo), Included(&hi)));
            match count.distinct {
                0 => return Err(ConversionError::Invalid),
                1 => {
                    return Self::from_isolator(
                        polynomial,
                        counter,
                        lo,
                        hi,
                        count.with_multiplicity,
                    )
                    .map(Some);
                }
                _ if used == steps => return Ok(None),
                _ => {}
            }
            bounds = refine((lo, hi), used)?;
            used += 1;
        }
    }

    /// Return the exact sum when a unique result can be isolated.
    /// `steps` counts operand bisections, alternating sides. `Ok(None)`
    /// means that several distinct roots remain in the result interval.
    /// Neither input changes.
    ///
    /// ```
    /// use numkit::{AlgebraicReal as A, Rational as Q, RationalPolynomial as P};
    /// let span = Q::ONE..=Q::from_integer(2);
    /// let a = A::new(P::new([Q::ONE, Q::ZERO, Q::from_integer(-2)]), span.clone())?;
    /// let b = A::new(P::new([Q::ONE, Q::ZERO, Q::from_integer(-3)]), span)?;
    /// let sum = a.checked_add(&b, 8)?.unwrap();
    /// let polynomial = P::new([1, 0, -10, 0, 1].map(Q::from_integer));
    /// assert_eq!(sum, A::new(polynomial, Q::from_integer(3)..=Q::from_integer(4))?);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if image endpoints exceed
    /// [`Self::MAX_ENDPOINT_BITS`] or the polynomial exceeds the limits
    /// of [`Self::new`]. For two general operands the product
    /// of the defining degrees and the interpolation buffers must fit. Known
    /// rational operands use [`Self::checked_affine`] or a rational point.
    pub fn checked_add(&self, other: &Self, steps: u32) -> Result<Option<Self>, ConversionError> {
        self.combine(other, Operation::Sum, steps)
    }

    /// Isolate the exact difference. Equal roots give the point zero.
    ///
    /// # Errors
    ///
    /// The budgets and unresolved result of [`Self::checked_add`] apply.
    pub fn checked_sub(&self, other: &Self, steps: u32) -> Result<Option<Self>, ConversionError> {
        self.combine(other, Operation::Difference, steps)
    }

    /// Isolate the exact product using all four endpoint products.
    ///
    /// # Errors
    ///
    /// The budgets and unresolved result of [`Self::checked_add`] apply.
    pub fn checked_mul(&self, other: &Self, steps: u32) -> Result<Option<Self>, ConversionError> {
        self.combine(other, Operation::Product, steps)
    }

    /// Isolate the exact quotient. A nonzero divisor is allowed even if
    /// its isolating interval contains zero.
    ///
    /// # Errors
    ///
    /// A zero divisor gives [`ConversionError::DivisionByZero`]. The
    /// limits of [`Self::checked_recip`] and the budgets and unresolved
    /// result of [`Self::checked_mul`] apply.
    pub fn checked_div(&self, other: &Self, steps: u32) -> Result<Option<Self>, ConversionError> {
        if other.compare_at(&Rational::ZERO).is_eq() {
            return Err(ConversionError::DivisionByZero);
        }
        if self == other {
            return Self::try_from(Rational::ONE).map(Some);
        }
        if self.compare_at(&Rational::ZERO).is_eq() {
            return Self::try_from(Rational::ZERO).map(Some);
        }
        self.checked_mul(&other.checked_recip()?, steps)
    }
}

#[cfg(test)]
mod tests {
    use super::{ConversionError, buffer, product_degree, sample_bits};

    #[test]
    fn image_sizes_and_sample_bounds() {
        assert_eq!(product_degree(usize::MAX, 0), Ok(0));
        assert_eq!(product_degree(usize::MAX, 1), Ok(usize::MAX));
        assert_eq!(product_degree(usize::MAX, 2), Err(ConversionError::Range));
        assert_eq!(buffer(usize::MAX), Err(ConversionError::Range));
        assert_eq!(buffer(isize::MAX as usize), Err(ConversionError::Range));
        assert_eq!(sample_bits(0), 1536);
        assert_eq!(sample_bits(1), 1537);
        assert_eq!(sample_bits(32), 1702);
        assert_eq!(sample_bits(33), 1740);
        assert!(sample_bits(usize::MAX) >= sample_bits(33));
    }
}

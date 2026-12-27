//! Exact changes of basis for rational polynomials.

use alloc::{collections::BTreeSet, vec, vec::Vec};

use super::RationalPolynomial;
use crate::{ConversionError, Rational};

/// A basis of size n uses n distinct nodes in caller order, even for
/// lower-degree polynomials. Validate before any interpolation arithmetic.
fn check_nodes(nodes: &[Rational], valid_length: bool) -> Result<(), ConversionError> {
    let mut seen = BTreeSet::new();
    if !valid_length || nodes.iter().any(|x| !seen.insert(x)) {
        return Err(ConversionError::Invalid);
    }
    Ok(())
}

/// Expand by nested multiplication, consuming coefficients of descending
/// degree. The last node multiplies the initial zero accumulator.
fn expand_newton(nodes: &[Rational], coefficients: &[Rational]) -> RationalPolynomial {
    let mut result = Vec::with_capacity(nodes.len());
    for (c, x) in coefficients
        .iter()
        .zip(nodes.iter().rev())
        .skip_while(|(c, _)| **c == Rational::ZERO)
    {
        // Replace p by (X - x) p + c, in descending order.
        let mut carry = Rational::ZERO;
        for a in &mut result {
            let product = &*a * x;
            *a -= carry;
            carry = product;
        }
        result.push(c - carry);
    }
    RationalPolynomial::new(result)
}

impl RationalPolynomial {
    /// Return the Lagrange coefficients `self(nodes[i])` in node order.
    /// For n distinct nodes these represent the unique polynomial of
    /// degree below n with the specified values. Empty nodes represent
    /// only the zero polynomial.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for repeated nodes or fewer
    /// nodes than normalized power coefficients.
    pub fn to_lagrange(&self, nodes: &[Rational]) -> Result<Vec<Rational>, ConversionError> {
        check_nodes(nodes, nodes.len() >= self.coefficients.len())?;
        Ok(nodes.iter().map(|x| self.evaluate(x)).collect())
    }

    /// Interpolate at distinct rational nodes in any order. The ith value
    /// belongs to the ith node. Two empty slices give zero. Uses Newton
    /// divided differences and nested multiplication with quadratic work
    /// and linear storage in rational numbers.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for repeated nodes or mismatched
    /// lengths.
    ///
    /// ```
    /// use numkit::{Rational as R, RationalPolynomial as P};
    ///
    /// let nodes = [R::ONE, -R::ONE, R::ZERO];
    /// let values = [R::ONE, R::ONE, R::ZERO];
    /// let square = P::from_lagrange(&nodes, &values)?;
    /// assert_eq!(square, P::new([R::ONE, R::ZERO, R::ZERO]));
    /// assert_eq!(square.to_lagrange(&nodes)?, values);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn from_lagrange(nodes: &[Rational], values: &[Rational]) -> Result<Self, ConversionError> {
        check_nodes(nodes, nodes.len() == values.len())?;
        let mut differences = Vec::with_capacity(nodes.len());
        for (x, y) in nodes.iter().zip(values) {
            // Strip each preceding Newton term and its linear factor.
            let mut term = y.clone();
            for (a, previous) in differences.iter().zip(nodes) {
                term = (term - a) / (x - previous);
            }
            differences.push(term);
        }
        differences.reverse();
        Ok(expand_newton(nodes, &differences))
    }

    /// Return n Newton coefficients in descending degree, padded with
    /// leading zeros. The degree-k basis element is the product of
    /// `(x - nodes[j])` over `j < k`. As in [`Self::to_lagrange`], provide
    /// n distinct nodes. The final node completes the interpolation grid.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for repeated nodes or fewer
    /// nodes than normalized power coefficients.
    ///
    /// ```
    /// use numkit::{Rational as R, RationalPolynomial as P};
    ///
    /// let nodes = [R::ONE, -R::ONE, R::ZERO];
    /// let square = P::new([R::ONE, R::ZERO, R::ZERO]);
    /// // x² = (x - 1)(x + 1) + 1
    /// let c = square.to_newton(&nodes)?;
    /// assert_eq!(c, [R::ONE, R::ZERO, R::ONE]);
    /// assert_eq!(P::from_newton(&nodes, &c)?, square);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn to_newton(&self, nodes: &[Rational]) -> Result<Vec<Rational>, ConversionError> {
        check_nodes(nodes, nodes.len() >= self.coefficients.len())?;
        let mut quotient = self.coefficients.clone();
        let mut result = vec![Rational::ZERO; nodes.len()];
        for (slot, x) in result.iter_mut().rev().zip(nodes) {
            let Some((lead, tail)) = quotient.split_first_mut() else {
                break;
            };
            // Synthetic division by X - x. Save each constant remainder.
            let mut previous = &*lead;
            for c in tail {
                *c += previous * x;
                previous = c;
            }
            if let Some(c) = quotient.pop() {
                *slot = c;
            }
        }
        Ok(result)
    }

    /// Expand descending Newton coefficients on the ordered grid used by
    /// [`Self::to_newton`]. Two empty slices give zero.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for repeated nodes or mismatched
    /// lengths.
    pub fn from_newton(
        nodes: &[Rational],
        coefficients: &[Rational],
    ) -> Result<Self, ConversionError> {
        check_nodes(nodes, nodes.len() == coefficients.len())?;
        Ok(expand_newton(nodes, coefficients))
    }

    /// Return coefficients of the first-kind Chebyshev polynomials Tₖ,
    /// highest degree first, without halving the constant term. The zero
    /// polynomial gives an empty vector. Uses quadratic work and linear
    /// storage in rational numbers.
    ///
    /// ```
    /// use numkit::{Rational as R, RationalPolynomial as P};
    ///
    /// let square = P::new([R::ONE, R::ZERO, R::ZERO]);
    /// let c = square.to_chebyshev();
    /// assert_eq!(c, [R::new(1, 2)?, R::ZERO, R::new(1, 2)?]);
    /// assert_eq!(P::from_chebyshev(&c), square);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn to_chebyshev(&self) -> Vec<Rational> {
        let two = Rational::from_integer(2);
        let mut terms: Vec<Rational> = Vec::with_capacity(self.coefficients.len());
        let mut next = Vec::with_capacity(self.coefficients.len());
        for c in self.coefficients() {
            // Horner in ascending Chebyshev order. X T₀ = T₁ and
            // X Tₖ = (Tₖ₋₁ + Tₖ₊₁)/2 for k > 0.
            next.clear();
            next.push(c.clone());
            if let Some((constant, tail)) = terms.split_first() {
                next.push(constant.clone());
                for a in tail {
                    let half = a / &two;
                    if let [.., lower, _] = next.as_mut_slice() {
                        *lower += &half;
                    }
                    next.push(half);
                }
            }
            core::mem::swap(&mut terms, &mut next);
        }
        terms.reverse();
        terms
    }

    /// Expand descending first-kind Chebyshev coefficients as defined by
    /// [`Self::to_chebyshev`]. Leading zeros are discarded.
    pub fn from_chebyshev(coefficients: &[Rational]) -> Self {
        let mut terms: Vec<Rational> = Vec::new();
        let mut previous = Vec::new();
        // Clenshaw recurrence on descending power coefficients. Use X
        // instead of 2X in the last step since T₁ = X.
        for (k, c) in coefficients
            .iter()
            .rev()
            .enumerate()
            .rev()
            .skip_while(|(_, c)| **c == Rational::ZERO)
        {
            let mut next = Vec::with_capacity(terms.len() + 1);
            next.extend(terms.iter().map(|a| if k == 0 { a.clone() } else { a + a }));
            next.push(c.clone());
            for (slot, a) in next.iter_mut().rev().zip(previous.iter().rev()) {
                *slot -= a;
            }
            previous = terms;
            terms = next;
        }
        Self::new(terms)
    }
}

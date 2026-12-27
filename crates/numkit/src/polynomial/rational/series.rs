//! Exact substitution, compositional inverses and Padé approximation about zero.

use alloc::{vec, vec::Vec};

use super::RationalPolynomial;
use crate::{ConversionError, Rational};

impl RationalPolynomial {
    /// Exact polynomial substitution `self(inner(x))`. For two nonconstant
    /// polynomials the degrees multiply. Use [`Self::compose_truncated`] if
    /// only the lowest powers are needed.
    pub fn compose(&self, inner: &Self) -> Self {
        if inner.coefficients.len() <= 1 {
            let zero = Rational::ZERO;
            let x = inner.coefficients.last().unwrap_or(&zero);
            return Self::new([self.evaluate(x)]);
        }
        let Some((lead, tail)) = self.coefficients.split_first() else {
            return Self::ZERO;
        };
        let mut result = Self::new([lead.clone()]);
        for c in tail {
            result *= inner;
            // The positive-degree product keeps its nonzero leading term.
            if let Some(constant) = result.coefficients.last_mut() {
                *constant += c;
            }
        }
        result
    }

    /// Substitute `inner` and retain powers strictly below `order`, i.e.
    /// reduce modulo `x^order`. Order zero gives zero. A nonzero inner
    /// constant is allowed, in which case every outer term can contribute.
    /// The order bounds the number of coefficients, not their bit lengths.
    ///
    /// ```
    /// use numkit::{Rational as R, RationalPolynomial as P};
    ///
    /// let square = P::new([R::ONE, R::ZERO, R::ZERO]);
    /// let shift = P::new([R::ONE, R::ONE]);
    /// let two = R::from_integer(2);
    /// assert_eq!(square.compose(&shift), P::new([R::ONE, two.clone(), R::ONE]));
    /// assert_eq!(square.compose_truncated(&shift, 2), P::new([two, R::ONE]));
    /// ```
    pub fn compose_truncated(&self, inner: &Self, order: usize) -> Self {
        if order == 0 {
            return Self::ZERO;
        }
        let degree = self
            .degree()
            .unwrap_or(0)
            .checked_mul(inner.degree().unwrap_or(0));
        if degree.is_some_and(|d| d < order) {
            return self.compose(inner);
        }
        let outer = self.coefficients();
        let outer = if inner.coefficients().last() == Some(&Rational::ZERO) {
            outer.split_at(outer.len().saturating_sub(order)).1
        } else {
            outer
        };
        // Ascending powers in scratch. Fold the next constant into the
        // convolution and skip products of degree >= order entirely.
        let Some((lead, tail)) = outer.split_first() else {
            return Self::ZERO;
        };
        let mut acc = vec![lead.clone()];
        let mut next = Vec::new();
        for c in tail {
            let len = (acc.len() + inner.degree().unwrap_or(0)).min(order);
            next.clear();
            next.push(c.clone());
            next.resize(len, Rational::ZERO);
            for (i, a) in acc.iter().enumerate() {
                if *a == Rational::ZERO {
                    continue;
                }
                for (slot, b) in next.iter_mut().skip(i).zip(inner.coefficients.iter().rev()) {
                    if *b != Rational::ZERO {
                        *slot += a * b;
                    }
                }
            }
            core::mem::swap(&mut acc, &mut next);
        }
        acc.reverse();
        Self::new(acc)
    }

    /// Largest supported order for [`Self::revert_series`].
    pub const MAX_REVERSION_ORDER: usize = 256;

    /// Compositional inverse about zero modulo `x^order`. For `f = self`,
    /// the result `g` satisfies `f(g(x)) = g(f(x)) = x` to this order.
    /// Orders zero and one return zero after checking the input.
    ///
    /// Uses Lagrange inversion with linear scratch space and at most cubic
    /// work in the order, measured in rational operations. Limit coefficient
    /// sizes separately when handling untrusted inputs.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] above [`Self::MAX_REVERSION_ORDER`]
    /// and [`ConversionError::Invalid`] unless `f(0) = 0` and `f'(0) != 0`.
    ///
    /// ```
    /// use numkit::{Rational as R, RationalPolynomial as P};
    ///
    /// let f = P::new([R::ONE, R::ONE, R::ZERO]); // x + x²
    /// let g = f.revert_series(4)?;
    /// assert_eq!(g, P::new([R::from_integer(2), -R::ONE, R::ONE, R::ZERO]));
    /// let x = P::new([R::ONE, R::ZERO]);
    /// assert_eq!(f.compose_truncated(&g, 4), x);
    /// assert_eq!(g.compose_truncated(&f, 4), x);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn revert_series(&self, order: usize) -> Result<Self, ConversionError> {
        if order > Self::MAX_REVERSION_ORDER {
            return Err(ConversionError::Range);
        }
        let [higher @ .., linear, constant] = self.coefficients() else {
            return Err(ConversionError::Invalid);
        };
        if *constant != Rational::ZERO || *linear == Rational::ZERO {
            return Err(ConversionError::Invalid);
        }
        if order < 2 {
            return Ok(Self::ZERO);
        }
        if higher
            .iter()
            .rev()
            .take(order - 2)
            .all(|a| *a == Rational::ZERO)
        {
            return Ok(Self::new([Rational::ONE / linear, Rational::ZERO]));
        }
        let mut inverse = Vec::with_capacity(order);
        inverse.push(Rational::ZERO);
        let mut power = Vec::with_capacity(order);
        let mut leading = Rational::ONE;
        // H = f/x. The nth inverse coefficient is [x^(n-1)] H^(-n) / n.
        for n in 1..order {
            leading /= linear;
            power.clear();
            let mut term = leading.clone();
            // For C = H^(-n), H C' = -n H' C. Match powers x^(k-1)
            // and solve for C_k using the preceding k coefficients.
            for k in 1..n {
                power.push(term);
                let mut sum = Rational::ZERO;
                for (i, (a, c)) in higher.iter().rev().zip(power.iter().rev()).enumerate() {
                    if *a != Rational::ZERO && *c != Rational::ZERO {
                        let weight = k + (n - 1) * (i + 1);
                        sum += a * c * Rational::from_integer(weight as i128);
                    }
                }
                term = -sum / (linear * Rational::from_integer(k as i128));
            }
            inverse.push(term / Rational::from_integer(n as i128));
        }
        inverse.reverse();
        Ok(Self::new(inverse))
    }
}

impl RationalPolynomial {
    /// Maximum number of matched coefficients in [`Self::pade`].
    pub const MAX_PADE_ORDER: usize = 256;

    /// Exact [m/n] Padé approximant of this polynomial about zero.
    ///
    /// Returns a reduced numerator and denominator (P, Q) of degrees at
    /// most m and n, normalized by Q(0) = 1. The coefficients of Q·self − P
    /// through degree m + n vanish. Higher powers of the input are ignored.
    /// Missing coefficients are treated as zero. This is a local series
    /// identity and gives no bound on the error away from the origin.
    ///
    /// Uses polynomial Euclidean division with a linear number of rational
    /// temporaries. Limit coefficient sizes separately for untrusted inputs.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] when m + n + 1 exceeds
    /// [`Self::MAX_PADE_ORDER`], or [`ConversionError::Invalid`] when
    /// no pair with the required normalization matches all coefficients.
    ///
    /// ```
    /// use numkit::{Rational as Q, RationalPolynomial as P};
    ///
    /// // Match exp(x) through x² with a ratio of linear polynomials.
    /// let half = Q::new(1, 2)?;
    /// let f = P::new([half.clone(), Q::ONE, Q::ONE]);
    /// let (p, q) = f.pade(1, 1)?;
    /// assert_eq!(p, P::new([half.clone(), Q::ONE]));
    /// assert_eq!(q, P::new([-half, Q::ONE]));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn pade(&self, m: usize, n: usize) -> Result<(Self, Self), ConversionError> {
        let order = m.saturating_add(n).saturating_add(1);
        if order > Self::MAX_PADE_ORDER {
            return Err(ConversionError::Range);
        }
        let start = self.coefficients.len().saturating_sub(order);
        let mut p = Self::new(self.coefficients.split_at(start).1);
        let mut q = Self::new([Rational::ONE]);
        if p.coefficients.len() <= m + 1 {
            return Ok((p, q));
        }
        // The rows (x^order, 0) and (f, 1) generate all pairs with
        // P = Q f modulo x^order. Euclidean steps preserve this basis.
        let mut power = Vec::with_capacity(order + 1);
        power.push(Rational::ONE);
        power.resize(order + 1, Rational::ZERO);
        let mut prev_p = Self::new(power);
        let mut prev_q = Self::ZERO;
        while p.coefficients.len() > m + 1 {
            let (quotient, remainder) = prev_p.checked_div_rem(&p)?;
            let next_q = prev_q - quotient * &q;
            (prev_p, p) = (p, remainder);
            (prev_q, q) = (q, next_q);
        }
        // deg Q = order − deg(prev_p) ≤ n. Any other solution within
        // the degree bounds has zero cross product with this row, so it
        // is a polynomial multiple of the row. A zero constant is fatal.
        let scale = q
            .coefficients
            .last()
            .ok_or(ConversionError::Invalid)?
            .clone();
        if scale == Rational::ZERO {
            return Err(ConversionError::Invalid);
        }
        if scale != Rational::ONE {
            for coefficient in p.coefficients.iter_mut().chain(&mut q.coefficients) {
                *coefficient /= &scale;
            }
        }
        Ok((p, q))
    }
}

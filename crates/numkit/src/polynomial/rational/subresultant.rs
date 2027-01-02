//! Fraction-free polynomial remainders over the integers.

use alloc::vec::Vec;

use num_integer::Integer;
use num_traits::Pow;

use super::{RationalPolynomial, clear_denominators, common_denominator};
use crate::{BigInt, BigUint, Rational, operators::check};

/// Split a nonzero polynomial into a primitive integer polynomial and
/// a positive rational content. Keep the sign on the leading coefficient.
pub(super) fn primitive(a: &[Rational]) -> (Vec<BigInt>, BigInt, BigUint) {
    let d = common_denominator(a, u64::MAX);
    let mut p = clear_denominators(a, &d);
    let content = integer_content(&p);
    if content != BigInt::ONE {
        for x in &mut p {
            *x /= &content;
        }
    }
    (p, content, d)
}

/// Nonnegative gcd of the coefficients, ignoring signs.
pub(super) fn integer_content(p: &[BigInt]) -> BigInt {
    let mut content = BigUint::ZERO;
    for x in p {
        content = content.gcd(x.magnitude());
        if content == BigUint::ONE {
            break;
        }
    }
    BigInt::from(content)
}

/// Pseudo-division multiplies the ordinary remainder by
/// lc(g)^(deg(f) - deg(g) + 1). Each step only touches the window
/// overlapping g. Bring the next untouched coefficient up to scale
/// when it enters the window, even when the canceled term was zero.
pub(super) fn pseudo_remainder(mut f: Vec<BigInt>, lead: &BigInt, tail: &[BigInt]) -> Vec<BigInt> {
    let mut rest = f.as_mut_slice();
    let mut scale = BigInt::ONE;
    while let [head, next @ ..] = rest {
        if next.len() < tail.len() {
            break;
        }
        let (window, unseen) = next.split_at_mut(tail.len());
        for (x, y) in window.iter_mut().zip(tail) {
            *x *= lead;
            *x -= &*head * y;
        }
        if let Some(x) = unseen.first_mut() {
            scale *= lead;
            *x *= &scale;
        }
        rest = next;
    }
    let start = f.len() - tail.len();
    let zeros = f
        .iter()
        .skip(start)
        .take_while(|x| **x == BigInt::ZERO)
        .count();
    f.drain(..start + zeros);
    f
}

/// Brown's subresultant PRS. Start with deg(f) >= deg(g). Return the
/// last nonzero polynomial (a multiple of the gcd) and the resultant.
/// Removing the predictable factors of each pseudo-remainder keeps
/// coefficient sizes on the scale of minors of the Sylvester matrix.
fn subresultants(mut f: Vec<BigInt>, mut g: Vec<BigInt>) -> (Vec<BigInt>, BigInt) {
    let mut previous = BigInt::ONE;
    let mut scale = BigInt::ONE;
    while let [lead, tail @ ..] = g.as_slice() {
        let gap = f.len() - g.len();
        // The final scalar subresultant equals the resultant. Only
        // the initial pair can have equal degrees (gap zero).
        let next_scale = || Pow::pow(lead, gap) / Pow::pow(&scale, gap.saturating_sub(1));
        if tail.is_empty() {
            let result = next_scale();
            return (g, result);
        }
        let mut r = pseudo_remainder(f, lead, tail);
        if r.is_empty() {
            return (g, BigInt::ZERO);
        }

        // beta = -lc(previous divisor) * (-scale)^gap. The first
        // beta is just (-1)^(gap+1). All these divisions are exact.
        let mut beta = &previous * Pow::pow(&scale, gap);
        if gap.is_multiple_of(2) {
            beta = -beta;
        }
        for x in &mut r {
            debug_assert!(x.is_multiple_of(&beta));
            *x /= &beta;
        }
        scale = next_scale();
        previous = lead.clone();
        f = g;
        g = r;
    }
    (f, BigInt::ZERO)
}

impl RationalPolynomial {
    /// Monic greatest common divisor. The gcd of two zeros is zero.
    pub fn gcd(&self, rhs: &Self) -> Self {
        let (a, b) = self.by_degree(rhs);
        if b.is_zero() {
            return a.clone().monic();
        }
        if b.degree() == Some(0) {
            return Self::new([Rational::ONE]);
        }
        let (g, _) = subresultants(primitive(a.coefficients()).0, primitive(b.coefficients()).0);
        let coefficients = g
            .into_iter()
            .map(|x| check(Rational::from_ratio(x, BigUint::ONE)))
            .collect();
        Self { coefficients }.monic()
    }

    /// Resultant, with the rows of `self` first in the Sylvester matrix.
    /// For example, the resultant of `x - a` and `g` is `g(a)`.
    /// A zero input gives zero. Two nonzero constants give one.
    pub fn resultant(&self, rhs: &Self) -> Rational {
        let (a, b) = self.by_degree(rhs);
        let (Some(m), Some(n)) = (a.degree(), b.degree()) else {
            return Rational::ZERO;
        };
        let (f, un, ud) = primitive(a.coefficients());
        let (g, vn, vd) = primitive(b.coefficients());
        let (_, mut r) = subresultants(f, g);
        if r == BigInt::ZERO {
            return Rational::ZERO;
        }
        if self.degree() < rhs.degree() && m.is_odd() && n.is_odd() {
            r = -r;
        }
        // The resultant is homogeneous of degrees n and m respectively.
        check(Rational::from_ratio(
            r * Pow::pow(un, n) * Pow::pow(vn, m),
            Pow::pow(ud, n) * Pow::pow(vd, m),
        ))
    }

    /// Put the larger degree first, preserving the order on ties.
    fn by_degree<'a>(&'a self, rhs: &'a Self) -> (&'a Self, &'a Self) {
        if self.degree() < rhs.degree() {
            (rhs, self)
        } else {
            (self, rhs)
        }
    }
}

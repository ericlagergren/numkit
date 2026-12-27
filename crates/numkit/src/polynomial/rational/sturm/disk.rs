//! Exact winding numbers of rational polynomials on rational circles.

use alloc::{vec, vec::Vec};
use core::ops::Bound::Unbounded;

use super::{RationalPolynomial, primitive, signed_chain, variations};
use crate::{BigInt, Complex, ConversionError, Rational};

/// An exact disk count or a witness that the contour meets the zero set.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DiskRootCount {
    /// No roots on the circle. The count includes multiplicities.
    Certified(usize),
    /// At least one root on the circle. No interior count is claimed.
    BoundaryRoot,
}

/// Complex coefficients with exact rational coordinates.
type Z = Complex<Rational>;

/// Form H(t) = (1−it)^n P(c + r (1+it)/(1−it)) in ascending powers of t.
/// Homogeneous Horner steps update the power of the denominator alongside
/// the numerator. No complex divisions or approximations are needed.
fn transform(lead: &Rational, rest: &[Rational], center: &Z, radius: &Rational) -> Vec<Z> {
    let a = Z::new(&center.re + radius, center.im.clone());
    let b = Z::new(center.im.clone(), radius - &center.re);
    let zero = Z::new(Rational::ZERO, Rational::ZERO);
    let mut h = vec![Z::new(lead.clone(), Rational::ZERO)];
    let mut d = vec![Z::new(Rational::ONE, Rational::ZERO)];
    for coefficient in rest {
        h.push(zero.clone());
        d.push(zero.clone());
        let mut previous = zero.clone();
        let mut denominator = zero.clone();
        for (v, w) in h.iter_mut().zip(&mut d) {
            let mut term = &*v * &a + &previous * &b;
            let next = &*w + Z::new(denominator.im, -denominator.re);
            denominator = core::mem::replace(w, next);
            term.re += coefficient * &w.re;
            term.im += coefficient * &w.im;
            previous = core::mem::replace(v, term);
        }
    }
    h
}

/// A real zero of the last remainder lies on the contour. A nonconstant
/// gcd alone does not suffice, since its roots may all be nonreal.
/// Sturm variations at the two infinities count distinct real zeros
/// even when the polynomial and its derivative have a common factor.
fn has_real_zero(p: &[BigInt]) -> bool {
    if p.len() <= 1 {
        return false;
    }
    let degree = p.len() - 1;
    let derivative = p
        .iter()
        .zip((1..=degree).rev())
        .map(|(a, i)| a * i)
        .collect();
    let chain = signed_chain(p.to_vec(), derivative);
    variations(&chain, Unbounded, true) != variations(&chain, Unbounded, false)
}

impl RationalPolynomial {
    /// Count roots in the open disk with the given center and radius,
    /// with multiplicity. All arithmetic is exact. If the circle contains
    /// any root, including for the zero polynomial, return
    /// [`DiskRootCount::BoundaryRoot`] instead of assigning that root to a side.
    ///
    /// This computes a winding number using integer polynomial remainders.
    /// Coefficient growth can be substantial. Bound degrees and input
    /// sizes separately when working with untrusted inputs.
    ///
    /// ```
    /// use numkit::{Complex, DiskRootCount, Rational as Q, RationalPolynomial as P};
    ///
    /// let p = P::new([Q::ONE, Q::ZERO, Q::ONE]); // roots ±i
    /// let center = Complex::new(Q::ZERO, Q::ONE);
    /// assert_eq!(p.count_roots_in_disk(&center, &Q::ONE)?, DiskRootCount::Certified(1));
    /// let origin = Complex::new(Q::ZERO, Q::ZERO);
    /// assert_eq!(p.count_roots_in_disk(&origin, &Q::ONE)?, DiskRootCount::BoundaryRoot);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for a nonpositive radius.
    pub fn count_roots_in_disk(
        &self,
        center: &Complex<Rational>,
        radius: &Rational,
    ) -> Result<DiskRootCount, ConversionError> {
        if radius <= &Rational::ZERO {
            return Err(ConversionError::Invalid);
        }
        let Some((lead, rest)) = self.coefficients().split_first() else {
            return Ok(DiskRootCount::BoundaryRoot);
        };
        let n = rest.len();
        if n == 0 {
            return Ok(DiskRootCount::Certified(0));
        }
        let h = transform(lead, rest, center, radius);
        let Some(high) = h.last() else {
            return Ok(DiskRootCount::BoundaryRoot);
        };
        let rotation = high.clone().conj();
        if rotation.re == Rational::ZERO && rotation.im == Rational::ZERO {
            // The point c−r corresponds to the missing parameter t = ∞.
            return Ok(DiskRootCount::BoundaryRoot);
        }
        // Rotate H to U+iV with deg U = n and deg V < n.
        let (u, v): (Vec<_>, Vec<_>) = h
            .into_iter()
            .rev()
            .map(|term| {
                let z = term * &rotation;
                (z.re, z.im)
            })
            .unzip();
        let v = RationalPolynomial::new(v);
        let second = if v.is_zero() {
            Vec::new()
        } else {
            primitive(v.coefficients()).0
        };
        let chain = signed_chain(primitive(&u).0, second);
        if chain.last().is_some_and(|g| has_real_zero(g)) {
            return Ok(DiskRootCount::BoundaryRoot);
        }
        // V/U tends to zero at both ends. Its Cauchy index is the
        // variation drop, so the change of arg(H) is minus that many
        // half-turns. Removing (1−it)^n contributes n more half-turns.
        let start = variations(&chain, Unbounded, true);
        let end = variations(&chain, Unbounded, false);
        let turns = n - start + end;
        debug_assert!(turns.is_multiple_of(2));
        Ok(DiskRootCount::Certified(turns / 2))
    }
}

//! Exact argument-principle counts on counterclockwise rectangle contours.

mod isolate;

use alloc::{vec, vec::Vec};
use core::ops::Bound::Included;

pub use isolate::{RectangleIsolation, RootRectangle};

use super::{RationalPolynomial, contour_variations};
use crate::{Complex, ConversionError, Rational};

/// A contour certificate for a rectangle with rational corners.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RectangleRootCount {
    /// No roots on the four edges. The interior count includes multiplicities.
    Certified(usize),
    /// At least one root on an edge or corner. No interior count is claimed.
    BoundaryRoot,
}

/// Exact points and polynomial coefficients on a parameterized edge.
type Z = Complex<Rational>;

/// Evaluate P at a corner by complex Horner steps.
fn value(lead: &Rational, rest: &[Rational], z: &Z) -> Z {
    let mut p = Z::new(lead.clone(), Rational::ZERO);
    for a in rest {
        p *= z;
        p.re += a;
    }
    p
}

/// Project P(from + (to − from)t) onto U = Re + k Im and V = Im.
/// The highest coefficient is real or purely imaginary. In the latter
/// case take V = −Re instead. This replaces V/U by k V/U − 1 with k > 0,
/// preserving every Cauchy jump and keeping deg V < deg U on every edge.
fn edge(
    lead: &Rational,
    rest: &[Rational],
    from: &Z,
    to: &Z,
    k: &Rational,
) -> Option<(usize, usize)> {
    let delta = to - from;
    let zero = Z::new(Rational::ZERO, Rational::ZERO);
    let mut h = vec![Z::new(lead.clone(), Rational::ZERO)];
    for a in rest {
        // Ascending powers of t. The old constant feeds both new terms.
        h.push(zero.clone());
        let mut previous = zero.clone();
        for p in &mut h {
            let next = &*p * from + &previous * &delta;
            previous = core::mem::replace(p, next);
        }
        if let Some(constant) = h.first_mut() {
            constant.re += a;
        }
    }
    let imaginary_lead = from.re == to.re && !rest.len().is_multiple_of(2);
    let (u, v): (Vec<_>, Vec<_>) = h
        .into_iter()
        .rev()
        .map(|p| {
            let u = &p.re + k * &p.im;
            (u, if imaginary_lead { -p.re } else { p.im })
        })
        .unzip();
    contour_variations(&u, v, Included(&Rational::ZERO), Included(&Rational::ONE))
}

impl RationalPolynomial {
    /// Count complex roots with multiplicity in the open axis-aligned
    /// rectangle from the bottom left to the top right corner. All
    /// arithmetic is exact. Any root on the contour, including a corner
    /// or the case of the zero polynomial, gives
    /// [`RectangleRootCount::BoundaryRoot`].
    ///
    /// Each edge uses signed integer polynomial remainders. Coefficients
    /// can grow substantially. Limit input sizes and degrees separately
    /// when working with untrusted inputs.
    ///
    /// ```
    /// use numkit::{Complex, Rational as Q, RationalPolynomial as P, RectangleRootCount};
    ///
    /// let p = P::new([Q::ONE, Q::ZERO, Q::ONE]); // ±i
    /// let lo = Complex::new(-Q::ONE, Q::ZERO);
    /// let hi = Complex::new(Q::ONE, Q::from_integer(2));
    /// assert_eq!(p.count_roots_in_rectangle(&lo, &hi)?, RectangleRootCount::Certified(1));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] unless both coordinates
    /// increase strictly from `lower` to `upper`.
    pub fn count_roots_in_rectangle(
        &self,
        lower: &Complex<Rational>,
        upper: &Complex<Rational>,
    ) -> Result<RectangleRootCount, ConversionError> {
        if lower.re >= upper.re || lower.im >= upper.im {
            return Err(ConversionError::Invalid);
        }
        let Some((lead, rest)) = self.coefficients().split_first() else {
            return Ok(RectangleRootCount::BoundaryRoot);
        };
        if rest.is_empty() {
            return Ok(RectangleRootCount::Certified(0));
        }
        let right = Z::new(upper.re.clone(), lower.im.clone());
        let left = Z::new(lower.re.clone(), upper.im.clone());
        let corners = [lower, &right, upper, &left];
        let values = corners.map(|z| value(lead, rest, z));
        // Each nonzero corner image forbids at most one positive shear.
        // If all five fail, some corner must be an actual zero of P.
        let Some(k) = (1..=5)
            .map(Rational::from_integer)
            .find(|k| values.iter().all(|p| &p.re + k * &p.im != Rational::ZERO))
        else {
            return Ok(RectangleRootCount::BoundaryRoot);
        };
        let (mut starts, mut ends) = (0, 0);
        for (from, to) in corners.into_iter().zip([&right, upper, &left, lower]) {
            let Some((start, end)) = edge(lead, rest, from, to, &k) else {
                return Ok(RectangleRootCount::BoundaryRoot);
            };
            starts += start;
            ends += end;
        }
        // The shear preserves orientation. Endpoint arctangents for the
        // common Im/U telescope, leaving minus the total Cauchy index in
        // half-turns. The argument principle counts multiplicities.
        let turns = ends - starts;
        debug_assert!(turns.is_multiple_of(2));
        Ok(RectangleRootCount::Certified(turns / 2))
    }
}

//! Reusable exact real root counts on rational intervals.
mod algebraic;
mod disk;
mod rectangle;
use alloc::{vec, vec::Vec};
use core::{
    cmp::Ordering,
    ops::{Bound, RangeBounds},
};

pub use algebraic::AlgebraicReal;
pub use disk::DiskRootCount;
pub use rectangle::{RectangleIsolation, RectangleRootCount, RootRectangle};

use super::{
    RationalPolynomial,
    subresultant::{integer_content, primitive, pseudo_remainder},
};
#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, Global};
use crate::{BigInt, Rational};

mod uniform;

/// Integer coefficient lists for a square-free factor and its Sturm remainders.
#[cfg(not(has_allocator_api))]
type Chain = Vec<Vec<BigInt>>;

/// Both the polynomial list and each coefficient list use the counter's allocator.
#[cfg(has_allocator_api)]
type Chain<A = Global> = Vec<Vec<BigInt, A>, A>;

/// Number of real zeros of a nonzero polynomial in a given range.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RealRootCount {
    /// Count each distinct real root once.
    pub distinct: usize,
    /// Count each root according to its multiplicity.
    pub with_multiplicity: usize,
}

/// Exact Sturm chains grouped by root multiplicity. Build once with
/// [`RationalPolynomial::real_root_counter`] and query multiple ranges.
#[derive(Clone, Debug)]
pub struct RealRootCounter<#[cfg(has_allocator_api)] A: Allocator = Global> {
    /// Each chain starts with a square-free polynomial and its derivative.
    #[cfg(not(has_allocator_api))]
    chains: Vec<(Chain, usize)>,
    /// Retained chains, grouped by multiplicity.
    #[cfg(has_allocator_api)]
    chains: Vec<(Chain<A>, usize), A>,
}

impl RationalPolynomial {
    /// Prepare a real root counter for any nonzero polynomial. Returns
    /// `None` for the zero polynomial, which vanishes everywhere.
    ///
    /// Construction uses exact square-free factorization and primitive
    /// integer pseudo-remainders. Storage can grow quadratically in the
    /// degree, and coefficient sizes can grow substantially. Limit the
    /// degree and coefficient sizes separately for untrusted inputs.
    ///
    /// ```
    /// use numkit::{Rational as Q, RationalPolynomial as P, RealRootCount};
    ///
    /// // (x − 1)² (x + 1)
    /// let a = P::new([Q::ONE, -Q::ONE]);
    /// let b = P::new([Q::ONE, Q::ONE]);
    /// let counter = (&a * &a * b).real_root_counter().unwrap();
    /// assert_eq!(counter.count(..), RealRootCount { distinct: 2, with_multiplicity: 3 });
    /// assert_eq!(counter.count(..Q::ONE).distinct, 1);
    /// assert_eq!(counter.count(Q::ONE..=Q::ONE).with_multiplicity, 2);
    /// ```
    pub fn real_root_counter(&self) -> Option<RealRootCounter> {
        let chains = self
            .square_free_factorization()?
            .factors
            .into_iter()
            .map(|(p, m)| (chain(&p), m))
            .collect();
        Some(RealRootCounter { chains })
    }

    /// Like [`Self::real_root_counter`], storing the chains and coefficient
    /// lists in `allocator` (Rust 1.100+). Integer magnitudes and temporary
    /// polynomials retain their own storage.
    #[cfg(has_allocator_api)]
    pub fn real_root_counter_in<A: Allocator + Clone>(
        &self,
        allocator: A,
    ) -> Option<RealRootCounter<A>> {
        let factors = self.square_free_factorization()?.factors;
        let mut chains = Vec::with_capacity_in(factors.len(), allocator.clone());
        for (p, m) in factors {
            let polys = chain(&p);
            let mut stored = Vec::with_capacity_in(polys.len(), allocator.clone());
            for coeffs in polys {
                let mut row = Vec::with_capacity_in(coeffs.len(), allocator.clone());
                row.extend(coeffs);
                stored.push(row);
            }
            chains.push((stored, m));
        }
        Some(RealRootCounter { chains })
    }
}

/// Divide by positive contents to keep every sign. The sign of the
/// pseudo-division multiplier must be removed before negating a remainder.
fn chain(p: &RationalPolynomial) -> Chain {
    signed_chain(
        primitive(p.coefficients()).0,
        primitive(p.derivative().coefficients()).0,
    )
}

/// Signed polynomial remainders for a nonzero first polynomial and
/// a second of smaller degree. The last entry is a multiple of the gcd.
fn signed_chain(first: Vec<BigInt>, second: Vec<BigInt>) -> Chain {
    let mut polys = vec![first];
    if !second.is_empty() {
        polys.push(second);
    }
    while let [.., f, g] = polys.as_slice() {
        let Some((lead, tail)) = g.split_first().filter(|(_, tail)| !tail.is_empty()) else {
            break;
        };
        let mut r = pseudo_remainder(f.clone(), lead, tail);
        if r.is_empty() {
            break;
        }
        // The pseudo-remainder equals lead^(deg(f)-deg(g)+1) times
        // the ordinary remainder. Sturm needs a negative multiple.
        let flip = lead > &BigInt::ZERO || !(f.len() - g.len()).is_multiple_of(2);
        let scale = integer_content(&r);
        let scale = if flip { -scale } else { scale };
        if scale != BigInt::ONE {
            for c in &mut r {
                *c /= &scale;
            }
        }
        polys.push(r);
    }
    polys
}

/// Test whether the last remainder has a real zero inside the contour's
/// parameter range. A nonconstant gcd may have only nonreal roots, or
/// only roots beyond a segment. Finite endpoints are known nonzeros.
fn has_real_zero(p: &[BigInt], lo: Bound<&Rational>, hi: Bound<&Rational>) -> bool {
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
    variations(&chain, lo, true) != variations(&chain, hi, false)
}

/// Endpoint variations whose drop gives the Cauchy index of v/u.
/// Requires deg u > deg v and u nonzero at any finite endpoints.
/// A common real zero on the path makes the winding number undefined.
fn contour_variations(
    u: &[Rational],
    v: Vec<Rational>,
    lo: Bound<&Rational>,
    hi: Bound<&Rational>,
) -> Option<(usize, usize)> {
    let v = RationalPolynomial::new(v);
    let second = if v.is_zero() {
        Vec::new()
    } else {
        primitive(v.coefficients()).0
    };
    let chain = signed_chain(primitive(u).0, second);
    if chain.last().is_some_and(|g| has_real_zero(g, lo, hi)) {
        return None;
    }
    Some((variations(&chain, lo, true), variations(&chain, hi, false)))
}

/// The sign of d^degree p(n/d), computed without rational reductions.
fn sign(lead: &BigInt, tail: &[BigInt], n: &BigInt, d: &BigInt) -> Ordering {
    if n == &BigInt::ZERO {
        return tail.last().unwrap_or(lead).cmp(&BigInt::ZERO);
    }
    let mut y = lead.clone();
    if d == &BigInt::ONE {
        for c in tail {
            y *= n;
            y += c;
        }
    } else {
        let mut power = BigInt::ONE;
        for c in tail {
            power *= d;
            y *= n;
            y += c * &power;
        }
    }
    y.cmp(&BigInt::ZERO)
}

/// Count sign changes at an endpoint, skipping zeros. For a square-free
/// polynomial, V(x) is continuous from the right. Add one at a root
/// when the left limit is needed.
fn variations(chain: &[impl AsRef<[BigInt]>], bound: Bound<&Rational>, start: bool) -> usize {
    let x = match bound {
        Bound::Included(x) | Bound::Excluded(x) => {
            Some((x.numerator(), BigInt::from(x.denominator())))
        }
        Bound::Unbounded => None,
    };
    let left_limit = matches!(bound, Bound::Included(_)) == start;
    let mut previous = Ordering::Equal;
    let mut total = 0;
    for (i, p) in chain.iter().enumerate() {
        let p = p.as_ref();
        let Some((lead, tail)) = p.split_first() else {
            continue;
        };
        let s = if let Some((n, d)) = &x {
            sign(lead, tail, n, d)
        } else {
            let leading = lead.cmp(&BigInt::ZERO);
            if start && p.len().is_multiple_of(2) {
                leading.reverse()
            } else {
                leading
            }
        };
        if s.is_eq() {
            if i == 0 && left_limit {
                total += 1;
            }
        } else {
            total += usize::from(previous.is_ne() && s != previous);
            previous = s;
        }
    }
    total
}

impl<#[cfg(has_allocator_api)] A: Allocator> allocated!(A, RealRootCounter) {
    /// Count the distinct and repeated real roots in a rational range.
    /// Rust's open, closed and unbounded ends are honored exactly.
    /// Empty and reversed ranges contain no roots. Use `..` for the
    /// entire real line. Endpoint evaluation uses exact integer arithmetic.
    pub fn count(&self, range: impl RangeBounds<Rational>) -> RealRootCount {
        let lo = range.start_bound();
        let hi = range.end_bound();
        let mut result = RealRootCount::default();
        match (lo, hi) {
            (Bound::Unbounded, _) | (_, Bound::Unbounded) => {}
            (Bound::Included(a), Bound::Included(b)) if a <= b => {}
            (Bound::Included(a) | Bound::Excluded(a), Bound::Included(b) | Bound::Excluded(b))
                if a < b => {}
            _ => return result,
        }
        for (chain, multiplicity) in &self.chains {
            let count = variations(chain, lo, true) - variations(chain, hi, false);
            result.distinct += count;
            result.with_multiplicity += count * multiplicity;
        }
        result
    }
}

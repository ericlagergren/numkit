//! Exact Descartes test on an open interval. Keep coefficients in ascending
//! order, including zeros at either end. Those zeros encode endpoint roots.

use alloc::vec::Vec;

use super::{Decision, RootIsolation};
use crate::{BigInt, ConversionError, Decimal, Interval};

/// Limit quadratic work in each Taylor shift.
const MAX_DEGREE: usize = 64;
/// Maximum magnitude bits per queued integer.
const MAX_BITS: u64 = 16_384;

/// A positive multiple of (1+t)^n p((lo + hi*t)/(1+t)).
pub(super) struct Descartes(Vec<BigInt>);

impl Descartes {
    /// Transform a nonconstant polynomial, or defer to interval Horner
    /// before expanding coefficients outside the workspace.
    pub(super) fn new(c: &[Decimal], domain: &Interval<Decimal>) -> Option<Self> {
        let n = c.len() - 1;
        if n > MAX_DEGREE || domain.is_singleton() {
            return None;
        }
        let (lo, hi) = domain.as_bounds();

        // Write x = y * 10^e so the two y endpoints are integers.
        // Factor 10^k out of p(x) before expanding any power of ten.
        // Exponents can approach 10^18 even for a single-digit input.
        let endpoints = [lo, hi].into_iter().filter(|x| !x.is_zero());
        let e = endpoints.clone().map(|x| i128::from(x.exponent())).min()?;
        let terms = c
            .iter()
            .rev()
            .enumerate()
            .map(|(i, a)| (a, i128::from(a.exponent()) + i as i128 * e));
        let nonzero = terms.clone().filter(|(a, _)| !a.is_zero());
        let k = nonzero.clone().map(|(_, exp)| exp).min()?;
        let digits = nonzero
            .map(|(a, exp)| a.precision() as i128 + exp - k)
            .max()?;
        let width = endpoints
            .map(|x| x.precision() as i128 + i128::from(x.exponent()) - e)
            .max()?;
        // For |A|, |B| < 10^width the absolute coefficient sum of
        // (A+Bt)^i (1+t)^(n-i) is at most 2^n 10^(i*width).
        // Another n bits covers the sum over the n+1 terms.
        if 4 * (digits + n as i128 * width) + 2 * n as i128 > i128::from(MAX_BITS) {
            return None;
        }

        let a = scaled(lo, i128::from(lo.exponent()) - e);
        let b = scaled(hi, i128::from(hi.exponent()) - e);
        let mut q: Vec<_> = terms.map(|(a, exp)| scaled(a, exp - k)).collect();
        // Taylor shift to B, then substitute (A-B)/(1+t) for y-B.
        // Reversal clears the denominator. The last shift adds one to t.
        shift(&mut q, &b);
        let delta = a - b;
        let mut power = BigInt::ONE;
        for x in q.iter_mut().skip(1) {
            power *= &delta;
            *x *= &power;
        }
        q.reverse();
        shift(&mut q, &BigInt::ONE);
        Some(Self(q))
    }

    /// Record simple endpoints and decide whether to subdivide.
    pub(super) fn classify(
        &self,
        domain: &Interval<Decimal>,
        result: &mut RootIsolation,
    ) -> Result<Decision, ConversionError> {
        let q = &self.0;
        let (lo, hi) = domain.as_bounds();
        // The zero runs are the exact endpoint multiplicities.
        let left = q.iter().take_while(|x| **x == BigInt::ZERO).count();
        let right = q.iter().rev().take_while(|x| **x == BigInt::ZERO).count();
        if left == 1 {
            result.endpoint(lo)?;
        }
        if right == 1 {
            result.endpoint(hi)?;
        }
        if left > 1 || right > 1 {
            return Ok(Decision::Split);
        }

        // Descartes counts with multiplicity. An interior bracket must
        // exclude even an already reported root at a closed endpoint.
        let mut signs = q.iter().filter(|x| **x != BigInt::ZERO).map(BigInt::sign);
        let first = signs.next();
        let Some(second) = signs.find(|&s| Some(s) != first) else {
            return Ok(Decision::Done);
        };
        if left + right != 0 || signs.any(|s| s != second) {
            Ok(Decision::Split)
        } else {
            Ok(Decision::Bracket)
        }
    }

    /// Reuse the parent transform on both halves when the shifts fit.
    pub(super) fn split(self) -> (Option<Self>, Option<Self>) {
        let mut right = self.0;
        let n = right.len() - 1;
        // Translation by one adds at most n bits, scaling by two
        // adds at most n more. Fall back before either child can overflow.
        if right.iter().any(|x| x.bits() + 2 * n as u64 > MAX_BITS) {
            return (None, None);
        }
        // Right child Q(1+2t). Reflecting before and after that same
        // substitution gives the left child (2+t)^n Q(t/(2+t)).
        let mut left = right.clone();
        left.reverse();
        for q in [&mut left, &mut right] {
            shift(q, &BigInt::ONE);
            for (i, x) in q.iter_mut().enumerate() {
                *x <<= i;
            }
        }
        left.reverse();
        (Some(Self(left)), Some(Self(right)))
    }
}

/// Signed decimal significand times a preflighted power of ten.
fn scaled(a: &Decimal, shift: i128) -> BigInt {
    if a.is_zero() {
        return BigInt::ZERO;
    }
    // The digit preflight bounds every nonzero term's shift.
    debug_assert!((0..=i128::from(MAX_BITS) / 4).contains(&shift));
    let mut x = BigInt::from(a.coefficient());
    if shift != 0 {
        x *= BigInt::from(10).pow(shift as u32);
    }
    if a.is_sign_negative() { -x } else { x }
}

/// In-place Taylor shift Q(t+b). Each pass extends the shifted
/// suffix R(t) to a + (t+b) R(t). Subdivision needs only additions.
fn shift(q: &mut [BigInt], b: &BigInt) {
    if *b == BigInt::ZERO {
        return;
    }
    let unit = *b == BigInt::ONE;
    for start in (0..q.len() - 1).rev() {
        let mut suffix = q.split_at_mut(start).1;
        while let [x, rest @ ..] = suffix
            && let Some(y) = rest.first()
        {
            if unit {
                *x += y;
            } else {
                *x += y * b;
            }
            suffix = rest;
        }
    }
}

#[cfg(test)]
mod tests {
    //! Guard against unbounded powers of ten or growth during subdivision.
    use alloc::vec;

    use super::{BigInt, Decimal, Descartes, Interval, MAX_BITS};

    #[test]
    fn workspace_limits_precede_expansion() -> Result<(), crate::ConversionError> {
        let x = Interval::new(Decimal::ZERO, Decimal::ONE)?;
        let huge = Decimal::from_parts(false, 1u8.into(), 900_000_000_000_000_000)?;
        assert!(Descartes::new(&[huge.clone(), Decimal::ONE], &x).is_none());
        // A common scale cancels before any power of ten is built.
        assert!(Descartes::new(&[huge.clone(), huge], &x).is_some());
        let q = Descartes(vec![BigInt::ONE << (MAX_BITS - 1), BigInt::ONE]);
        assert!(matches!(q.split(), (None, None)));
        Ok(())
    }
}

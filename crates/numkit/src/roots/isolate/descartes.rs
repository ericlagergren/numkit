//! Exact Descartes test on an open interval. Keep coefficients in ascending
//! order, including zeros at either end. Those zeros encode endpoint roots.

use alloc::vec::Vec;

use super::{Decision, RootIsolation};
use crate::{BigInt, ConversionError, Decimal, Interval};

/// Whether `count` integers of at most `bits` bits fit in memory.
fn workspace_fits(count: usize, bits: u64) -> bool {
    let Ok(words) = usize::try_from(bits.div_ceil(64)) else {
        return false;
    };
    let Some(total) = words.checked_mul(count) else {
        return false;
    };
    // Skip probing for small workspaces (under 1 MiB of u64 limbs).
    total < (1 << 17) || Vec::<u64>::new().try_reserve_exact(total).is_ok()
}

/// A positive multiple of (1+t)^n p((lo + hi*t)/(1+t)).
pub(super) struct Descartes(Vec<BigInt>);

impl Descartes {
    /// Transform a nonconstant polynomial, or defer to interval Horner
    /// before expanding coefficients outside available storage.
    pub(super) fn new(c: &[Decimal], domain: &Interval<Decimal>) -> Option<Self> {
        let len = c.len();
        let n = len.checked_sub(1)?;
        if n == 0 || domain.is_singleton() {
            return None;
        }
        let n_i = i128::try_from(n).ok()?;
        let (lo, hi) = domain.as_bounds();

        // Write x = y * 10^e so the two y endpoints are integers.
        // Factor 10^k out of p(x) before expanding any power of ten.
        // Exponents can approach 10^18 even for a single-digit input.
        let endpoints = [lo, hi].into_iter().filter(|x| !x.is_zero());
        let e = endpoints.clone().map(|x| i128::from(x.exponent())).min()?;
        let mut k: Option<i128> = None;
        for (i, a) in c.iter().rev().enumerate() {
            if !a.is_zero() {
                let exp = i128::from(a.exponent())
                    .checked_add(i128::try_from(i).ok()?.checked_mul(e)?)?;
                k = Some(k.map_or(exp, |m| m.min(exp)));
            }
        }
        let k = k?;
        let mut digits: Option<i128> = None;
        for (i, a) in c.iter().rev().enumerate() {
            if !a.is_zero() {
                let exp = i128::from(a.exponent())
                    .checked_add(i128::try_from(i).ok()?.checked_mul(e)?)?;
                let d = i128::try_from(a.precision())
                    .ok()?
                    .checked_add(exp)?
                    .checked_sub(k)?;
                digits = Some(digits.map_or(d, |m| m.max(d)));
            }
        }
        let digits = digits?;
        let mut width: Option<i128> = None;
        for x in endpoints {
            let w = i128::try_from(x.precision())
                .ok()?
                .checked_add(i128::from(x.exponent()))?
                .checked_sub(e)?;
            width = Some(width.map_or(w, |m| m.max(w)));
        }
        let width = width?;
        // For |A|, |B| < 10^width the absolute coefficient sum of
        // (A+Bt)^i (1+t)^(n-i) is at most 2^n 10^(i*width).
        // Another n bits covers the sum over the n+1 terms.
        let bound_digits = n_i.checked_mul(width)?.checked_add(digits)?;
        let bound_bits = bound_digits
            .checked_mul(4)?
            .checked_add(n_i.checked_mul(2)?)?;
        let bound_bits = u64::try_from(bound_bits).ok()?;
        let max_shift = usize::try_from(bound_digits.max(width)).ok()?;
        if !crate::coeff::fits(max_shift as u64) || !workspace_fits(len, bound_bits) {
            return None;
        }

        let a = scaled(lo, i128::from(lo.exponent()).checked_sub(e)?)?;
        let b = scaled(hi, i128::from(hi.exponent()).checked_sub(e)?)?;
        let mut q = Vec::new();
        q.try_reserve_exact(len).ok()?;
        for (i, coeff) in c.iter().rev().enumerate() {
            let exp = i128::from(coeff.exponent())
                .checked_add(i128::try_from(i).ok()?.checked_mul(e)?)?;
            q.push(scaled(coeff, exp.checked_sub(k)?)?);
        }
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

    /// Reuse the parent transform on both halves when both children fit.
    pub(super) fn split(self) -> (Option<Self>, Option<Self>) {
        let mut right = self.0;
        let Some(n) = right.len().checked_sub(1) else {
            return (None, None);
        };
        // Translation by one adds at most n bits, scaling by two
        // adds at most n more. Fall back before either child can overflow memory.
        let Some(growth) = (n as u64).checked_mul(2) else {
            return (None, None);
        };
        let Some(max_bits) = right
            .iter()
            .try_fold(0u64, |acc, x| Some(acc.max(x.bits().checked_add(growth)?)))
        else {
            return (None, None);
        };
        let Some(double_len) = right.len().checked_mul(2) else {
            return (None, None);
        };
        if !workspace_fits(double_len, max_bits) {
            return (None, None);
        }
        // Right child Q(1+2t). Reflecting before and after that same
        // substitution gives the left child (2+t)^n Q(t/(2+t)).
        let mut left = Vec::new();
        if left.try_reserve_exact(right.len()).is_err() {
            return (None, None);
        }
        left.extend(right.iter().rev().cloned());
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
fn scaled(a: &Decimal, shift: i128) -> Option<BigInt> {
    if a.is_zero() {
        return Some(BigInt::ZERO);
    }
    let shift = usize::try_from(shift).ok()?;
    debug_assert!(crate::coeff::fits(shift as u64));
    let mut x = BigInt::from(a.coefficient());
    if shift != 0 {
        x *= BigInt::from(crate::coeff::ten(shift));
    }
    Some(if a.is_sign_negative() { -x } else { x })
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
    //! Verify workspace preflights and operation past the former fixed limits.
    use alloc::vec;

    use super::{BigInt, Decimal, Descartes, Interval};

    #[test]
    fn workspace_limits_precede_expansion() -> Result<(), crate::ConversionError> {
        let x = Interval::new(Decimal::ZERO, Decimal::ONE)?;
        let huge = Decimal::from_parts(false, 1u8.into(), 900_000_000_000_000_000)?;
        assert!(Descartes::new(&[huge.clone(), Decimal::ONE], &x).is_none());
        // A common scale cancels before any power of ten is built.
        assert!(Descartes::new(&[huge.clone(), huge], &x).is_some());
        Ok(())
    }

    #[test]
    fn accepts_high_degree_and_wide_coefficients() -> Result<(), crate::ConversionError> {
        let domain = Interval::new(Decimal::ONE, 2.into())?;
        // Degree 80: x^80 - 2 has exactly one simple root in (1, 2).
        let mut high = vec![Decimal::ONE];
        high.resize(80, Decimal::ZERO);
        high.push((-2).into());
        let Some(q) = Descartes::new(&high, &domain) else {
            return Err(crate::ConversionError::Range);
        };
        let (left, right) = q.split();
        assert!(left.is_some() && right.is_some());

        // Over 16,384 bits: x^2 - 10^-5000 x - 2 requires > 20,000 bits.
        let wide = [Decimal::ONE, Decimal::new(-1, 5000), (-2).into()];
        let Some(q) = Descartes::new(&wide, &domain) else {
            return Err(crate::ConversionError::Range);
        };
        assert!(q.0.iter().any(|c| c.bits() > 16_384));
        let (left, right) = q.split();
        assert!(left.is_some() && right.is_some());

        // Direct split of a > 16,384-bit linear polynomial Q(t) = 2^20000 + t.
        let big: BigInt = BigInt::ONE << 20_000;
        let q = Descartes(vec![big.clone(), BigInt::ONE]);
        let (Some(left), Some(right)) = q.split() else {
            return Err(crate::ConversionError::Range);
        };
        // Left: (2+t) Q(t/(2+t)) = 2*2^20000 + (2^20000 + 1)*t.
        assert_eq!(left.0, vec![&big << 1, &big + BigInt::ONE]);
        // Right: Q(1+2t) = (2^20000 + 1) + 2t.
        assert_eq!(right.0, vec![&big + BigInt::ONE, BigInt::from(2)]);
        Ok(())
    }
}

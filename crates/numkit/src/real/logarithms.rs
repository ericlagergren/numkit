//! Exact cancellation of rational linear combinations of logarithms.

use alloc::{collections::BTreeMap, vec::Vec};

use num_integer::Integer;

use super::{BinaryOp, Node, Real, RealEndpoint, UnaryOp};
use crate::{BigUint, Rational};

/// Sparse radix polynomial. A common denominator lets us test zero
/// by carrying from low to high places. Across an empty gap, the
/// carry must be divisible by the radix for every skipped place.
/// No allocation or loop length depends on an unoccupied exponent.
#[derive(Clone)]
struct Weight(Vec<(i128, Rational)>);

impl Weight {
    /// Test the exact sum without materializing empty radix positions.
    fn vanishes(&self, radix: u8) -> bool {
        let mut terms = BTreeMap::new();
        for (e, r) in &self.0 {
            *terms.entry(*e).or_insert(Rational::ZERO) += r;
        }
        terms.retain(|_, r| *r != Rational::ZERO);
        if terms.len() < 2 {
            return terms.is_empty();
        }
        let d = terms
            .values()
            .fold(BigUint::ONE, |d, r| d.lcm(&r.denominator()));
        let mut carry = crate::BigInt::ZERO;
        let mut last = 0;
        for (e, r) in terms {
            while carry != crate::BigInt::ZERO && last < e {
                let (q, rem) = carry.div_rem(&crate::BigInt::from(radix));
                if rem != crate::BigInt::ZERO {
                    return false;
                }
                carry = q;
                last += 1;
            }
            carry += r.numerator() * crate::BigInt::from(&d / r.denominator());
            last = e;
        }
        carry == crate::BigInt::ZERO
    }
}

/// Split shared factors until the remaining bases are pairwise coprime.
/// For g = gcd(a,b), replace a^s b^t by (a/g)^s (b/g)^t g^(s+t).
/// Each split strictly decreases the product of the integer bases.
/// Clearing rational denominators shows the product is one exactly
/// when every surviving weight vanishes. No large powers are formed.
fn product_is_one(mut pending: Vec<(BigUint, Weight)>, radix: u8) -> bool {
    let mut coprime: Vec<(BigUint, Weight)> = Vec::new();
    while let Some((a, s)) = pending.pop() {
        if a == BigUint::ONE || s.vanishes(radix) {
            continue;
        }
        let shared = coprime.iter().enumerate().find_map(|(i, (b, _))| {
            let g = a.gcd(b);
            (g != BigUint::ONE).then_some((i, g))
        });
        if let Some((i, g)) = shared {
            let (b, t) = coprime.swap_remove(i);
            pending.push((a / &g, s.clone()));
            pending.push((b / &g, t.clone()));
            let mut sum = s;
            sum.0.extend(t.0);
            pending.push((g, sum));
        } else {
            coprime.push((a, s));
        }
    }
    coprime.is_empty()
}

impl<T: RealEndpoint> Node<T> {
    /// Extract a rational leaf without expanding an arbitrary exponent.
    pub(super) fn rational_leaf(&self) -> Option<Rational> {
        match self {
            Self::Number(r) => Some(r.clone()),
            Self::Exact(x) => x.affine_ratio().ok(),
            Self::Surd(x) => x.as_rational().cloned(),
            _ => None,
        }
    }

    /// Keep the scale of a scalar outside its rational coefficient.
    fn weight(&self) -> Option<(Rational, i128)> {
        if let Self::Exact(v) = self {
            let (m, _) = v.log_parts();
            let r = Rational::from_ratio(m.into(), BigUint::ONE).ok()?;
            return Some((
                if v.is_sign_negative() { -r } else { r },
                i128::from(v.exponent()),
            ));
        }
        Some((self.rational_leaf()?, 0))
    }

    /// Split a positive leaf into powers of two and five and a residual
    /// fraction. Never expand a decimal or binary exponent into digits.
    fn log_factors(&self) -> Option<(i128, i128, BigUint, BigUint)> {
        let (mut a, mut b, mut twos, mut fives) = if let Self::Exact(v) = self {
            if v <= &T::ZERO {
                return None;
            }
            let (m, radix) = v.log_parts();
            let e = i128::from(v.exponent());
            (m, BigUint::ONE, e, if radix == 10 { e } else { 0 })
        } else {
            let r = self.rational_leaf()?;
            if r <= Rational::ZERO {
                return None;
            }
            let (n, d) = r.into_parts();
            (n.into_parts().1, d, 0, 0)
        };
        for (v, s) in [(&mut a, 1i128), (&mut b, -1i128)] {
            let k = v.trailing_zeros()?;
            *v >>= k;
            twos += s * i128::from(k);
            fives += s * i128::from(crate::coeff::fives(v, u64::MAX));
        }
        Some((twos, fives, a, b))
    }

    /// Two positive fractions have rational log ratio precisely when
    /// their prime valuations are proportional. Check 2 and 5 separately
    /// so the remaining integers only depend on the stored coefficients.
    pub(super) fn log_ratio(&self, base: &Self) -> Option<Rational> {
        let (u, v, mut a, mut b) = self.log_factors()?;
        let (s, t, mut c, mut d) = base.log_factors()?;
        let (m, n) = if c == d {
            if a != b {
                return None;
            }
            if s != 0 {
                (u, s)
            } else if t != 0 {
                (v, t)
            } else {
                return None;
            }
        } else if a == b {
            (0, 1)
        } else {
            let opposite = (a < b) != (c < d);
            if a < b {
                core::mem::swap(&mut a, &mut b);
            }
            if c < d {
                core::mem::swap(&mut c, &mut d);
            }
            let (i, j) = crate::math::common_power(a, c)?;
            if b == BigUint::ONE || d == BigUint::ONE {
                if b != d {
                    return None;
                }
            } else {
                let (k, l) = crate::math::common_power(b, d)?;
                if k.checked_mul(j)? != l.checked_mul(i)? {
                    return None;
                }
            }
            (if opposite { -i } else { i }, j)
        };
        if u.checked_mul(n)? != s.checked_mul(m)? || v.checked_mul(n)? != t.checked_mul(m)? {
            return None;
        }
        Rational::new(m * n.signum(), n.unsigned_abs()).ok()
    }

    /// Called only after the pass has established every operand's domain.
    /// Visit parents before their children so references at the same
    /// scale share one weight. Different scales can generate exponentially
    /// many states, so stop rather than expanding past the pass allowance.
    pub(super) fn logs_cancel<'a>(
        &'a self,
        mut visits: usize,
        mut enclosed_zero: impl FnMut(&Self) -> bool,
        mut ratio: impl FnMut(&Self) -> Option<Rational>,
    ) -> bool {
        let mut pending = BTreeMap::new();
        pending.insert(
            (usize::MAX, core::ptr::from_ref(self), 0i128),
            (self, Rational::ONE),
        );
        let mut factors = Vec::new();
        while let Some(((_, _, scale), (node, weight))) = pending.pop_last() {
            if visits == 0 {
                return false;
            }
            visits -= 1;
            if weight == Rational::ZERO || enclosed_zero(node) {
                continue;
            }
            let mut push = |x: &'a Real<T>, w: Rational, shift: i128| {
                let child = x.node.as_ref();
                let entry = pending
                    .entry((x.depth, core::ptr::from_ref(child), shift))
                    .or_insert((child, Rational::ZERO));
                entry.1 += w;
            };
            let term = |r| Weight(alloc::vec![(scale, r)]);
            match node {
                Self::Apply(UnaryOp::Ln, x) => {
                    // Keep a radix exponent as a weight, even if expanding
                    // the argument as a fraction would exhaust memory.
                    if let Self::Exact(v) = x.node.as_ref() {
                        let (m, radix) = v.log_parts();
                        let exponent = Rational::from_integer(i128::from(v.exponent()));
                        factors.push((BigUint::from(radix), term(&weight * exponent)));
                        factors.push((m, term(weight)));
                        continue;
                    }
                    let Some(r) = x.node.rational_leaf().or_else(|| ratio(&x.node)) else {
                        return false;
                    };
                    if r <= Rational::ZERO {
                        return false;
                    }
                    factors.push((r.numerator().into_parts().1, term(weight.clone())));
                    factors.push((r.denominator(), term(-weight)));
                }
                Self::Apply(UnaryOp::Neg, x) => push(x, -weight, scale),
                Self::Combine(BinaryOp::Add, a, b) => {
                    push(a, weight.clone(), scale);
                    push(b, weight, scale);
                }
                Self::Combine(BinaryOp::Sub, a, b) => {
                    push(a, weight.clone(), scale);
                    push(b, -weight, scale);
                }
                Self::Combine(BinaryOp::Mul, a, b) => {
                    if let Some((r, e)) = a.node.weight() {
                        push(b, weight * r, scale + e);
                    } else if let Some((r, e)) = b.node.weight() {
                        push(a, weight * r, scale + e);
                    } else {
                        return false;
                    }
                }
                Self::Combine(BinaryOp::Div, a, b) => {
                    let Some((r, e)) = b.node.weight() else {
                        return false;
                    };
                    let Ok(w) = weight.checked_div(&r) else {
                        return false;
                    };
                    push(a, w, scale - e);
                }
                _ => return false,
            }
        }
        product_is_one(factors, T::ONE.log_parts().1)
    }
}

impl<T: RealEndpoint> Real<T> {
    /// Detect exact rational logarithms before scalar projection.
    pub(crate) fn exact_log_ratio(x: &T, b: &T) -> Option<Rational> {
        Node::Exact(x.clone()).log_ratio(&Node::Exact(b.clone()))
    }
}

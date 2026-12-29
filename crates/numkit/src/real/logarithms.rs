//! Exact cancellation of rational linear combinations of logarithms.

use alloc::{collections::BTreeMap, vec::Vec};
use num_integer::Integer;

use super::{BinaryOp, Node, Real, RealEndpoint, UnaryOp};
use crate::{BigUint, Rational};

/// Split shared factors until the remaining bases are pairwise coprime.
/// For g = gcd(a,b), replace a^s b^t by (a/g)^s (b/g)^t g^(s+t).
/// Each split strictly decreases the product of the integer bases.
/// Clearing rational denominators shows the product is one exactly
/// when every surviving weight vanishes. No large powers are formed.
fn product_is_one(mut pending: Vec<(BigUint, Rational)>) -> bool {
    let mut coprime: Vec<(BigUint, Rational)> = Vec::new();
    while let Some((a, s)) = pending.pop() {
        if a == BigUint::ONE || s == Rational::ZERO {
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
            pending.push((g, s + t));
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
    /// Visit parents before their children, combining the weights of all
    /// references to a shared node before processing it.
    pub(super) fn logs_cancel<'a>(&'a self) -> bool {
        let mut pending = BTreeMap::new();
        pending.insert(
            (usize::MAX, core::ptr::from_ref(self)),
            (self, Rational::ONE),
        );
        let mut factors = Vec::new();
        while let Some((_, (node, weight))) = pending.pop_last() {
            if weight == Rational::ZERO {
                continue;
            }
            let mut push = |x: &'a Real<T>, w: Rational| {
                let child = x.node.as_ref();
                let entry = pending
                    .entry((x.depth, core::ptr::from_ref(child)))
                    .or_insert((child, Rational::ZERO));
                entry.1 += w;
            };
            match node {
                Self::Apply(UnaryOp::Ln, x) => {
                    // Keep a radix exponent as a weight, even if expanding
                    // the argument as a fraction would exhaust memory.
                    if let Self::Exact(v) = x.node.as_ref() {
                        let (m, radix) = v.log_parts();
                        let exponent = Rational::from_integer(i128::from(v.exponent()));
                        factors.push((BigUint::from(radix), &weight * exponent));
                        factors.push((m, weight));
                        continue;
                    }
                    let Some(r) = x.node.rational_leaf() else {
                        return false;
                    };
                    if r <= Rational::ZERO {
                        return false;
                    }
                    factors.push((r.numerator().into_parts().1, weight.clone()));
                    factors.push((r.denominator(), -weight));
                }
                Self::Apply(UnaryOp::Neg, x) => push(x, -weight),
                Self::Combine(BinaryOp::Add, a, b) => {
                    push(a, weight.clone());
                    push(b, weight);
                }
                Self::Combine(BinaryOp::Sub, a, b) => {
                    push(a, weight.clone());
                    push(b, -weight);
                }
                Self::Combine(BinaryOp::Mul, a, b) => {
                    if let Some(r) = a.node.rational_leaf() {
                        push(b, weight * r);
                    } else if let Some(r) = b.node.rational_leaf() {
                        push(a, weight * r);
                    } else {
                        return false;
                    }
                }
                Self::Combine(BinaryOp::Div, a, b) => {
                    let Some(r) = b.node.rational_leaf() else {
                        return false;
                    };
                    let Ok(w) = weight.checked_div(&r) else {
                        return false;
                    };
                    push(a, w);
                }
                _ => return false,
            }
        }
        product_is_one(factors)
    }
}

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
    fn rational_leaf(&self) -> Option<Rational> {
        match self {
            Self::Number(r) => Some(r.clone()),
            Self::Exact(x) => x.affine_ratio().ok(),
            Self::Surd(x) => x.as_rational().cloned(),
            _ => None,
        }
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

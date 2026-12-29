//! Exact zero tests for rational linear combinations of logarithms.

use alloc::{collections::BTreeMap, rc::Rc, vec::Vec};

use num_integer::Integer;

use super::{BinaryOp, Node, Real, RealEndpoint, UnaryOp};
use crate::{BigUint, Rational};

/// Weights of positive integer bases in a product of rational powers.
type Factors = BTreeMap<BigUint, Rational>;

/// Test the whole evaluated expression once. Unsupported operations or a
/// failed exact quotient leave the ordinary enclosure in force.
pub(super) fn cancels<T: RealEndpoint>(root: &Node<T>) -> bool {
    collect(root).is_some_and(is_unit)
}

/// Propagate weights in descending depth. All parents of a node have
/// greater depth, so repeated uses accumulate before expanding the node.
/// In particular, sharing a sum with itself doubles a weight, without
/// unfolding two copies of its subgraph.
fn collect<'a, T: RealEndpoint>(root: &'a Node<T>) -> Option<Factors> {
    let mut pending = BTreeMap::new();
    pending.insert(
        (usize::MAX, core::ptr::from_ref(root)),
        (root, Rational::ONE),
    );
    let mut terms = Factors::new();
    while let Some((_, (node, weight))) = pending.pop_last() {
        let mut push = |arg: &'a Real<T>, w: Rational| {
            let key = (arg.depth, Rc::as_ptr(&arg.node));
            pending.entry(key).or_insert((&arg.node, Rational::ZERO)).1 += w;
        };
        match node {
            Node::Number(q) if *q == Rational::ZERO => {}
            Node::Apply(UnaryOp::Ln, arg) => {
                let Node::Number(q) = &*arg.node else {
                    return None;
                };
                if *q <= Rational::ZERO {
                    return None;
                }
                add(&mut terms, q.numerator().into_parts().1, weight.clone());
                add(&mut terms, q.denominator(), -weight);
            }
            Node::Apply(UnaryOp::Neg, x) => push(x, -weight),
            Node::Combine(BinaryOp::Add, x, y) => {
                push(x, weight.clone());
                push(y, weight);
            }
            Node::Combine(BinaryOp::Sub, x, y) => {
                push(x, weight.clone());
                push(y, -weight);
            }
            Node::Combine(BinaryOp::Mul, x, y) => match (&*x.node, &*y.node) {
                (Node::Number(q), _) => push(y, weight * q),
                (_, Node::Number(q)) => push(x, weight * q),
                _ => return None,
            },
            Node::Combine(BinaryOp::Div, x, y) => {
                let Node::Number(q) = &*y.node else {
                    return None;
                };
                push(x, weight.checked_div(q).ok()?);
            }
            _ => return None,
        }
    }
    Some(terms)
}

/// Coalesce equal bases without ever constructing a power.
fn add(terms: &mut Factors, base: BigUint, weight: Rational) {
    if base != BigUint::ONE && weight != Rational::ZERO {
        *terms.entry(base).or_insert(Rational::ZERO) += weight;
    }
}

/// For g = gcd(u,v) > 1, replace u^a v^b by
/// (u/g)^a (v/g)^b g^(a+b). Each split decreases the product of
/// unweighted bases by at least g. The final bases are pairwise
/// coprime. Clearing the rational exponents' denominators in principle,
/// uniqueness of prime factorization then implies that the product
/// equals one exactly when all remaining exponents vanish.
fn is_unit(mut pending: Factors) -> bool {
    let mut basis: Vec<(BigUint, Rational)> = Vec::new();
    while let Some((u, a)) = pending.pop_last() {
        if a == Rational::ZERO {
            continue;
        }
        let overlap = basis.iter().enumerate().find_map(|(i, (v, _))| {
            let g = u.gcd(v);
            (g != BigUint::ONE).then_some((i, g))
        });
        if let Some((i, g)) = overlap {
            let (v, b) = basis.swap_remove(i);
            add(&mut pending, u / &g, a.clone());
            add(&mut pending, v / &g, b.clone());
            add(&mut pending, g, a + b);
        } else {
            basis.push((u, a));
        }
    }
    basis.is_empty()
}

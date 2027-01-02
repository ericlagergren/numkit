//! Rationalization of a square root near one.

use super::{BinaryOp, Bounds, Node, RealEndpoint, UnaryOp};

impl<T: RealEndpoint> Node<T> {
    /// Find the original displacement in √(1 + x) − 1.
    pub(super) fn root_displacement(&self) -> Option<&Self> {
        let Self::Combine(BinaryOp::Sub, root, one) = self else {
            return None;
        };
        let Self::Apply(UnaryOp::Sqrt, sum) = root.node.as_ref() else {
            return None;
        };
        let Self::Combine(BinaryOp::Add, a, b) = sum.node.as_ref() else {
            return None;
        };
        if !one.is_one() {
            return None;
        }
        if a.is_one() {
            Some(b.node.as_ref())
        } else if b.is_one() {
            Some(a.node.as_ref())
        } else {
            None
        }
    }
}

/// The original square root must already have passed its domain check.
/// The quotient encloses the point even when its operands share nodes.
/// A failed shortcut leaves the original subtraction available.
pub(super) fn enclose<T: RealEndpoint>(
    displacement: &Bounds<T>,
    root: &Bounds<T>,
    one: &Bounds<T>,
    mut cx: T::Context,
) -> Option<Bounds<T>> {
    let denominator = root.add_with(one, &mut cx).ok()?;
    displacement.div_with(&denominator, &mut cx).ok()
}

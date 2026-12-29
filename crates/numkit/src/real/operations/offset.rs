//! Reduce a small rational offset using an explicit quarter turn.

use super::{
    BinaryOp, Bounds, Meter, Node, Pair, RealEndpoint, RealError, UnaryOp, quarter_turn, series,
};

/// The original sum or difference has already passed ordinary evaluation.
/// The residual enclosure is a borrow from the current pass's node cache.
pub(in crate::real) struct Offset<'a, T> {
    /// The rational leaf, before any subtraction.
    residual: &'a Bounds<T>,
    /// Number of quarter turns modulo four.
    quadrant: u8,
    /// The expression subtracts the rational leaf.
    reflect: bool,
}

impl UnaryOp {
    /// Inspect only a single addition or subtraction. Do not reassociate
    /// deeper arithmetic or try to recognize multiples from rounded values.
    pub(in crate::real) fn offset<'a, T: RealEndpoint + 'a>(
        self,
        angle: &Node<T>,
        cached: impl FnOnce(&Node<T>) -> Option<&'a Bounds<T>>,
    ) -> Option<Offset<'a, T>> {
        if !matches!(self, Self::Sin | Self::Cos | Self::Tan) {
            return None;
        }
        let Node::Combine(op @ (BinaryOp::Add | BinaryOp::Sub), a, b) = angle else {
            return None;
        };
        let subtract = *op == BinaryOp::Sub;
        let (leaf, quadrant, reflect) = match (&*a.node, &*b.node) {
            (x @ Node::Number(q), turn) if *q != crate::Rational::ZERO => {
                let k = quarter_turn(turn)?;
                (x, if subtract { (4 - k) % 4 } else { k }, false)
            }
            (turn, x @ Node::Number(q)) if *q != crate::Rational::ZERO => {
                (x, quarter_turn(turn)?, subtract)
            }
            _ => return None,
        };
        // Avoid introducing a new argument reduction for a large residual.
        // The original sum could itself be small because of cancellation.
        let residual = cached(leaf)?;
        if !series::reduced(residual) {
            return None;
        }
        Some(Offset {
            residual,
            quadrant,
            reflect,
        })
    }

    /// Apply a single circular operation or use its ordinary kernel.
    pub(in crate::real) fn evaluate_at<T: RealEndpoint>(
        self,
        x: &Bounds<T>,
        offset: Option<&Offset<'_, T>>,
        cx: &mut T::Context,
        meter: &mut Meter,
    ) -> Result<Bounds<T>, RealError> {
        match (self, offset) {
            (Self::Sin, Some(arg)) => Ok(arg.pair(cx, meter)?.0),
            (Self::Cos, Some(arg)) => Ok(arg.pair(cx, meter)?.1),
            (Self::Tan, Some(arg)) => {
                let (s, c) = arg.pair(cx, meter)?;
                crate::real::quotient(&s, &c, cx, meter)
            }
            _ => self.evaluate(x, cx, meter),
        }
    }
}

impl<T: RealEndpoint> Offset<'_, T> {
    /// Reflect the residual first, then rotate by the signed quarter turns.
    pub(super) fn pair(
        &self,
        cx: &mut T::Context,
        meter: &mut Meter,
    ) -> Result<Pair<T>, RealError> {
        let (s, c) = series::sin_cos(self.residual, cx, meter)?;
        let s = if self.reflect { s.try_neg()? } else { s };
        Ok(match self.quadrant {
            0 => (s, c),
            1 => (c, s.try_neg()?),
            2 => (s.try_neg()?, c.try_neg()?),
            _ => (c.try_neg()?, s),
        })
    }
}

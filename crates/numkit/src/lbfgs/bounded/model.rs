//! Limited-memory Hessian products and free-coordinate subspace solves.
use alloc::{collections::VecDeque, vec::Vec};

use super::{Context, D, Pair, Result, axpy, dot, finite};

/// One forward BFGS update with the product from the preceding model.
struct Correction<'a> {
    /// Accepted displacement and gradient change.
    pair: &'a Pair,
    /// B s before this correction.
    bs: Vec<D>,
    /// Positive sᵀ B s.
    sbs: D,
}

/// A scaled identity and rank-two updates, ordered from oldest to newest.
pub(super) struct Model<'a> {
    /// Latest pair defining the initial scale yᵀy / sᵀy.
    scale: Option<&'a Pair>,
    /// Positive-curvature corrections.
    terms: Vec<Correction<'a>>,
}

impl<'a> Model<'a> {
    /// Rebuild the compact model after the scale or retained pairs change.
    /// A lost positive pivot asks the caller to restart with no history.
    pub(super) fn new(cx: &mut Context, history: &'a VecDeque<Pair>) -> Result<Option<Self>> {
        let mut terms = Vec::new();
        terms
            .try_reserve_exact(history.len())
            .map_err(|_| super::Error::Range)?;
        let mut model = Self {
            scale: history.back(),
            terms,
        };
        for pair in history {
            let bs = model.apply(cx, &pair.s)?;
            let sbs = dot(cx, &pair.s, &bs)?;
            if sbs <= D::ZERO {
                return Ok(None);
            }
            model.terms.push(Correction { pair, bs, sbs });
        }
        Ok(Some(model))
    }

    /// Apply B to v. Both projections in each rank-two update use v.
    pub(super) fn apply(&self, cx: &mut Context, v: &[D]) -> Result<Vec<D>> {
        let mut out = super::vec_from_slice(v)?;
        if let Some(scale) = self.scale {
            for x in &mut out {
                *x = finite(cx.mul_div(x, &scale.yy, &scale.sy))?;
            }
        }
        for term in &self.terms {
            let projection = dot(cx, &term.bs, v)?;
            let a = finite(cx.div(&projection, &term.sbs))?;
            axpy(cx, &mut out, &-a, &term.bs)?;
            let projection = dot(cx, &term.pair.y, v)?;
            let b = finite(cx.div(&projection, &term.pair.sy))?;
            axpy(cx, &mut out, &b, &term.pair.y)?;
        }
        Ok(out)
    }

    /// Model decrease relative to the current point, negative for improvement.
    pub(super) fn change(&self, cx: &mut Context, g: &[D], s: &[D]) -> Result<D> {
        let bs = self.apply(cx, s)?;
        let linear = dot(cx, g, s)?;
        let quadratic = dot(cx, s, &bs)?;
        finite(cx.fma(&quadratic, &D::new(5, 1), &linear))
    }

    /// Solve B_FF p_F = −(g+B s)_F by CG, where s reaches the Cauchy
    /// point. In exact arithmetic at most |F| steps suffice. Stop early
    /// on a zero residual or lost positive curvature.
    pub(super) fn subspace(
        &self,
        cx: &mut Context,
        g: &[D],
        s: &[D],
        free: &[bool],
    ) -> Result<Vec<D>> {
        let mut step = super::try_vec(D::ZERO, g.len())?;
        let mut r = self.apply(cx, s)?;
        for ((x, a), &is_free) in r.iter_mut().zip(g).zip(free) {
            *x = if is_free {
                -finite(cx.add(x, a))?
            } else {
                D::ZERO
            };
        }
        let mut square = dot(cx, &r, &r)?;
        let mut direction = super::vec_from_slice(&r)?;
        for _ in free.iter().filter(|x| **x) {
            if square.is_zero() {
                break;
            }
            let mut product = self.apply(cx, &direction)?;
            for (x, &is_free) in product.iter_mut().zip(free) {
                if !is_free {
                    *x = D::ZERO;
                }
            }
            let curvature = dot(cx, &direction, &product)?;
            if curvature <= D::ZERO {
                break;
            }
            let alpha = finite(cx.div(&square, &curvature))?;
            axpy(cx, &mut step, &alpha, &direction)?;
            axpy(cx, &mut r, &-alpha, &product)?;
            let next = dot(cx, &r, &r)?;
            if next.is_zero() {
                break;
            }
            let beta = finite(cx.div(&next, &square))?;
            for (p, x) in direction.iter_mut().zip(&r) {
                *p = finite(cx.fma(&beta, p, x))?;
            }
            square = next;
        }
        Ok(step)
    }
}

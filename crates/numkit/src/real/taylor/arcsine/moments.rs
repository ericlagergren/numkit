//! Directed primitives for the unnormalized arcsine measure on [0,1].

use alloc::{vec, vec::Vec};

use crate::{
    Context, Decimal,
    real::{Bounds, RealError, TaylorModel},
};

/// An exact parameter labels each boundary. The coordinate and
/// primitives enclose its exact values. None denotes positive infinity.
pub(super) struct Node {
    /// Parameter increasing toward the endpoint.
    pub(super) t: Option<Decimal>,
    /// Distance to the nearer endpoint.
    pub(super) w: Bounds,
    /// Primitives of the weighted powers from degree zero to the Taylor order.
    moment: Vec<Bounds>,
}

/// Enclose an exact scalar in a singleton interval.
fn point(x: impl Into<Decimal>) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(x.into())?)
}

/// Intersect two bounds on the same quantity.
fn restrict(value: Bounds, bound: Bounds) -> Result<Bounds, RealError> {
    value.intersection(bound).ok_or(RealError::Domain)
}

impl Node {
    /// Use zero moments at the limiting endpoint.
    pub(super) fn endpoint(order: usize) -> Result<Self, RealError> {
        Ok(Self {
            t: None,
            w: point(0)?,
            moment: vec![point(0)?; order + 1],
        })
    }

    /// Compute the moments at the midpoint of the unit interval.
    pub(super) fn center(order: usize, cx: &mut Context) -> Result<Self, RealError> {
        Self::finite(Decimal::ZERO, point(1)?, order, cx)
    }

    /// Mass of half the interval, read on the center node.
    #[expect(
        clippy::indexing_slicing,
        reason = "every node stores the zeroth moment"
    )]
    pub(super) fn half_pi(&self) -> &Bounds {
        // Only used on the node t=0, where M₀(1/2) = π/2.
        &self.moment[0]
    }

    /// Transform a finite positive parameter into its moment enclosures.
    pub(super) fn interior(
        t: Decimal,
        half_pi: &Bounds,
        order: usize,
        cx: &mut Context,
    ) -> Result<Self, RealError> {
        let u = point(t.clone())?.sinh_with(cx)?.mul_with(half_pi, cx)?;
        let q = u.try_neg()?.exp_with(cx)?;
        Self::finite(t, q, order, cx)
    }

    /// q = exp(−π sinh(t)/2), w = q²/(1+q²).
    /// M₀(w) = 2 atan(q). Differentiating w^(k−1)√(w(1−w))
    /// gives the two adjacent moments in the recurrence below.
    fn finite(t: Decimal, q: Bounds, order: usize, cx: &mut Context) -> Result<Self, RealError> {
        let square = q.square_with(cx)?;
        let den = point(1)?.add_with(&square, cx)?;
        let w = restrict(
            square.div_with(&den, cx)?,
            Bounds::new(Decimal::ZERO, Decimal::new(5, 1))?,
        )?;
        let mut correction = point(2)?.mul_with(&q, cx)?.div_with(&den, cx)?;
        let mut current = point(2)?.mul_with(&q.atan_with(cx)?, cx)?;
        let mut moment = Vec::with_capacity(order + 1);
        moment.push(current.clone());
        for k in 1..=order {
            let prev = current;
            let integral = point(2 * k - 1)?
                .mul_with(&prev, cx)?
                .sub_with(&correction, cx)?
                .div_with(&point(2 * k)?, cx)?;
            // Near zero the difference can lose most of its digits.
            // The nonnegative integrand also gives 0 ≤ Mₖ ≤ w Mₖ₋₁.
            let upper = w.mul_with(&prev, cx)?.into_bounds().1;
            current = restrict(integral, Bounds::new(Decimal::ZERO, upper)?)?;
            moment.push(current.clone());
            correction = correction.mul_with(&w, cx)?;
        }
        Ok(Self {
            t: Some(t),
            w,
            moment,
        })
    }
}

/// Integrate the model polynomial in h=x−c plus its full signed remainder.
/// w is the distance to the nearer endpoint. The exact w interval starts
/// at the far node and ends at the near node on both half-intervals.
#[expect(
    clippy::indexing_slicing,
    reason = "each node stores one moment per model term and each iteration removes one moment"
)]
pub(super) fn integrate(
    near: &Node,
    far: &Node,
    right: bool,
    value: &TaylorModel,
    range: &Bounds,
    cx: &mut Context,
) -> Result<Bounds, RealError> {
    let mut row = near
        .moment
        .iter()
        .zip(&far.moment)
        .map(|(a, b)| a.sub_with(b, cx))
        .collect::<Result<Vec<_>, _>>()?;
    let mass = restrict(
        row[0].clone(),
        Bounds::new(Decimal::ZERO, near.moment[0].as_bounds().1.clone())?,
    )?;
    let coordinate = near.w.clone().hull(far.w.clone());
    for (j, r) in row.iter_mut().enumerate().skip(1) {
        *r = restrict(
            r.clone(),
            coordinate.powi_with(j as i32, cx)?.mul_with(&mass, cx)?,
        )?;
    }
    row[0] = mass.clone();

    // At level k, row[j] encloses the integral of w^j h^k.
    // On the left h=w−c. On the right h=(1−c)−w.
    let constant = if right {
        point(1)?.sub_with(&value.axis.center, cx)?
    } else {
        value.axis.center.clone().try_neg()?
    };
    let mut total = value.remainder.mul_with(&mass, cx)?;
    for coefficient in &value.terms {
        total = coefficient.mul_add_with(&row[0], &total, cx)?;
        for j in 1..row.len() {
            let next = if right {
                row[j].clone().try_neg()?
            } else {
                row[j].clone()
            };
            row[j - 1] = constant.mul_add_with(&row[j - 1], &next, cx)?;
        }
        row.pop();
    }
    restrict(total, range.mul_with(&mass, cx)?)
}

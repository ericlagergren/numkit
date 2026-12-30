//! Directed moment primitives on [0,1].

use alloc::{vec, vec::Vec};

use super::{Panel, PowerLog, Work};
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
    /// Weighted primitives from degree zero to the Taylor order.
    moment: Vec<Bounds>,
}

/// Enclose an exact scalar in a singleton interval.
pub(super) fn point(x: impl Into<Decimal>) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(x.into())?)
}

/// Intersect two bounds on the same quantity.
fn restrict(value: Bounds, bound: Bounds) -> Result<Bounds, RealError> {
    value.intersection(bound).ok_or(RealError::Domain)
}

impl Node {
    /// Evaluate the limiting moments at the selected endpoint.
    pub(super) fn endpoint(work: &Work, right: bool) -> Result<Self, RealError> {
        let moment = if let (true, Some(weight)) = (right, work.weight) {
            let mut cx = work.base;
            weight.primitive(&point(1)?, work.order, &mut cx)?
        } else {
            vec![point(0)?; work.order + 1]
        };
        Ok(Self {
            t: None,
            w: point(0)?,
            moment,
        })
    }

    /// Compute the moments at the midpoint and the parameter scale π/2.
    pub(super) fn center(
        order: usize,
        weight: Option<PowerLog>,
        cx: &mut Context,
    ) -> Result<(Self, Bounds), RealError> {
        if let Some(weight) = weight {
            let half_pi = point(2)?.mul_with(&point(1)?.atan_with(cx)?, cx)?;
            let w = point(Decimal::new(5, 1))?;
            let moment = weight.primitive(&w, order, cx)?;
            return Ok((
                Self {
                    t: Some(Decimal::ZERO),
                    w,
                    moment,
                },
                half_pi,
            ));
        }
        // At t=0 the zeroth arcsine moment gives π/2.
        let center = Self::finite(Decimal::ZERO, point(1)?, order, None, false, cx)?;
        let half_pi = center.moment.first().ok_or(RealError::Unresolved)?.clone();
        Ok((center, half_pi))
    }

    /// Transform a finite positive parameter into its moment enclosures.
    pub(super) fn interior(t: Decimal, work: &Work, right: bool) -> Result<Self, RealError> {
        let mut cx = work.base;
        let u = point(t.clone())?
            .sinh_with(&mut cx)?
            .mul_with(&work.half_pi, &mut cx)?;
        let q = u.try_neg()?.exp_with(&mut cx)?;
        Self::finite(t, q, work.order, work.weight, right, &mut cx)
    }

    /// q = exp(−π sinh(t)/2), w = q²/(1+q²).
    /// M₀(w) = 2 atan(q). Differentiating w^(k−1)√(w(1−w))
    /// gives the two adjacent moments in the recurrence below.
    fn finite(
        t: Decimal,
        q: Bounds,
        order: usize,
        weight: Option<PowerLog>,
        right: bool,
        cx: &mut Context,
    ) -> Result<Self, RealError> {
        let square = q.square_with(cx)?;
        let den = point(1)?.add_with(&square, cx)?;
        let w = restrict(
            square.div_with(&den, cx)?,
            Bounds::new(Decimal::ZERO, Decimal::new(5, 1))?,
        )?;
        if let Some(weight) = weight {
            let x = if right {
                point(1)?.sub_with(&w, cx)?
            } else {
                w.clone()
            };
            let moment = weight.primitive(&x, order, cx)?;
            return Ok(Self {
                t: Some(t),
                w,
                moment,
            });
        }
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
/// Use x moments for power-log weights and w moments for the symmetric
/// arcsine weight, where w is the distance to the nearer endpoint.
#[expect(
    clippy::indexing_slicing,
    reason = "each node stores one moment per model term and each iteration removes one moment"
)]
pub(super) fn integrate(
    panel: &Panel,
    weight: Option<PowerLog>,
    value: &TaylorModel,
    range: &Bounds,
    cx: &mut Context,
) -> Result<Bounds, RealError> {
    // Moving out from the center, w always decreases, while x increases
    // on the right. Always subtract the lower primitive from the upper.
    let near = &panel.near;
    let far = &panel.far;
    let increasing = panel.right && weight.is_some();
    let (upper, lower) = if increasing { (far, near) } else { (near, far) };
    let mut row = upper
        .moment
        .iter()
        .zip(&lower.moment)
        .map(|(a, b)| a.sub_with(b, cx))
        .collect::<Result<Vec<_>, _>>()?;
    let mut mass = restrict(
        row[0].clone(),
        Bounds::new(Decimal::ZERO, upper.moment[0].as_bounds().1.clone())?,
    )?;
    let mut coordinate = near.w.clone().hull(far.w.clone());
    if let (true, Some(weight)) = (panel.right, weight) {
        mass = restrict(mass, weight.right_mass(&near.w, &far.w, cx)?)?;
        coordinate = point(1)?.sub_with(&coordinate, cx)?;
    }
    for (j, r) in row.iter_mut().enumerate().skip(1) {
        *r = restrict(
            r.clone(),
            coordinate
                .powi_with(i32::try_from(j).map_err(|_| RealError::Limit)?, cx)?
                .mul_with(&mass, cx)?,
        )?;
    }
    row[0] = mass.clone();

    // At level k, row[j] encloses the integral of coordinate^j h^k.
    // Only the reflected arcsine panel uses h=(1−c)−w.
    let reflect = panel.right && weight.is_none();
    let constant = if reflect {
        point(1)?.sub_with(&value.axis.center, cx)?
    } else {
        value.axis.center.clone().try_neg()?
    };
    let mut total = value.remainder.mul_with(&mass, cx)?;
    for coefficient in &value.terms {
        total = coefficient.mul_add_with(&row[0], &total, cx)?;
        for j in 1..row.len() {
            let next = if reflect {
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

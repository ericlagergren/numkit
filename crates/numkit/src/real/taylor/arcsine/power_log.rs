//! Integrable powers and logarithms at an endpoint.

use alloc::vec::Vec;

use super::{TanhSinhIntegral, TaylorModel, integrate, moments::point};
use crate::{
    Context, Decimal,
    real::{Bounds, RealError},
};

/// Weight x^(a/b − 1) (−ln x)^m on (0,1).
///
/// Positive rational a/b makes every supported weight integrable at
/// zero. Use a = b for logarithms alone and m = 0 for powers alone.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PowerLog {
    /// Numerator a, from 1 through b.
    pub numerator: u32,
    /// Denominator b, from 1 through 4096.
    pub denominator: u32,
    /// Power m of the negative logarithm, from 0 through 4.
    pub log_power: u32,
}

impl PowerLog {
    /// For λ=j+a/b and L=−ln x, integration by parts gives
    /// M_j(x) = x^λ B_m, B_0 = 1/λ, B_k = (L^k + k B_{k−1})/λ.
    /// The x=0 node is constructed separately with all moments zero.
    pub(super) fn primitive(
        self,
        x: &Bounds,
        order: usize,
        cx: &mut Context,
    ) -> Result<Vec<Bounds>, RealError> {
        let one = point(1)?;
        let integer = self.numerator == self.denominator;
        let log = if x == &one || (integer && self.log_power == 0) {
            point(0)?
        } else {
            x.ln_with(cx)?.try_neg()?
        };
        let den = point(self.denominator)?;
        let mut power = if integer || x == &one {
            x.clone()
        } else {
            let alpha = point(self.numerator)?.div_with(&den, cx)?;
            alpha.mul_with(&log, cx)?.try_neg()?.exp_with(cx)?
        };
        let mut moments = Vec::with_capacity(order + 1);
        for j in 0..=order {
            // j ≤ 8 and b ≤ 4096.
            let inv = den.div_with(&point(self.numerator + j as u32 * self.denominator)?, cx)?;
            let mut b = inv.clone();
            let mut term = one.clone();
            for k in 1..=self.log_power {
                term = term.mul_with(&log, cx)?;
                b = point(k)?.mul_add_with(&b, &term, cx)?.mul_with(&inv, cx)?;
            }
            moments.push(power.mul_with(&b, cx)?);
            if j < order {
                power = power.mul_with(x, cx)?;
            }
        }
        Ok(moments)
    }

    /// The primitive difference near x=1 can lose the whole panel.
    /// For 0≤w≤1/2, w≤−ln(1−w)≤2w and 1≤(1−w)^(a/b−1)≤2.
    /// Keep w even when the outward enclosure of 1−w touches one.
    pub(super) fn right_mass(
        self,
        near: &Bounds,
        far: &Bounds,
        cx: &mut Context,
    ) -> Result<Bounds, RealError> {
        let k = self.log_power as i32 + 1;
        let area = near
            .powi_with(k, cx)?
            .sub_with(&far.powi_with(k, cx)?, cx)?
            .div_with(&point(k)?, cx)?;
        let exponent = self.log_power + u32::from(self.numerator != self.denominator);
        let hi = area
            .mul_with(&point(1u32 << exponent)?, cx)?
            .into_bounds()
            .1;
        let lo = area.into_bounds().0;
        Ok(Bounds::new(
            if lo < Decimal::ZERO {
                Decimal::ZERO
            } else {
                lo
            },
            hi,
        )?)
    }
}

/// Integrate x^(a/b − 1) (−ln x)^m g(x) over (0,1).
///
/// Return a Taylor model of **g alone** on each supplied seed. The same
/// bounded integrable factor must be enclosed throughout every seed,
/// including the endpoints. The weight is built in and never evaluated
/// at zero. To put the singular weight at the right endpoint instead,
/// supply a model of g(1−x).
///
/// Use the double-exponential panels of [`super::integrate_arcsine_tanh_sinh`]
/// with directed power-log primitives for the polynomial and the
/// complete signed remainder. Both endpoint panels remain included at
/// every budget. A result with s splits uses 2 + 2s model calls. Only
/// [`super::TanhSinhStop::Target`] certifies the requested absolute width.
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{PowerLog, TanhSinhStop, integrate_power_log_tanh_sinh};
/// // ∫₀¹ (−ln x)/√x dx = 4.
/// let w = PowerLog {numerator: 1, denominator: 2, log_power: 1};
/// let r = integrate_power_log_tanh_sinh(w, 1, 16, &D::new(1,13), 0,
///     |x| x.constant(D::ONE))?;
/// assert_eq!(r.stop, TanhSinhStop::Target);
/// assert!(r.bounds.contains(D::from(4)));
/// # Ok::<(),numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// Zero numerator or a > b gives [`RealError::Domain`]. Denominator
/// above 4096 or logarithm power above 4 gives [`RealError::Limit`].
/// The [arcsine routine](super::integrate_arcsine_tanh_sinh) supplies
/// the remaining limits and failure behavior, including orders 1–8,
/// precision 1–128, and at most 128 splits.
pub fn integrate_power_log_tanh_sinh(
    weight: PowerLog,
    order: usize,
    precision: usize,
    target: &Decimal,
    max_splits: usize,
    model: impl FnMut(&TaylorModel) -> Result<TaylorModel, RealError>,
) -> Result<TanhSinhIntegral, RealError> {
    if weight.numerator == 0 || weight.numerator > weight.denominator {
        return Err(RealError::Domain);
    }
    if weight.denominator > 4096 || weight.log_power > 4 {
        return Err(RealError::Limit);
    }
    integrate(Some(weight), order, precision, target, max_splits, model)
}

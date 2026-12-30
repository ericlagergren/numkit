//! A second linear-time enclosure for high-degree edge images.
use alloc::vec::Vec;

use super::{Coefficient, ComplexBallPolynomial, RealError, half_plane};
use crate::{Ball, Complex, Context, Decimal, Rounding};

/// Nonnegative coefficient majorants aligned with descending powers.
pub(super) struct Variation<'a> {
    /// Original coefficient boxes for evaluating the center.
    polynomial: &'a ComplexBallPolynomial,
    /// Upper bounds on the absolute values of the coefficients.
    bounds: Vec<Decimal>,
}

impl<'a> Variation<'a> {
    /// Compute once for all unresolved pieces. The 1-norm bounds
    /// coefficient moduli without a square root or intermediate squares.
    pub(super) fn new(p: &'a ComplexBallPolynomial, cx: Context) -> Self {
        let mut up = cx.with_rounding(Rounding::Ceiling);
        let bounds = p
            .coefficients
            .iter()
            .map(|z| {
                let re = up.add(&z.re.center().abs(), z.re.radius());
                let im = up.add(&z.im.center().abs(), z.im.radius());
                up.add(&re, &im)
            })
            .collect();
        Self {
            polynomial: p,
            bounds,
        }
    }

    /// Enlarge a point image by the maximum variation on this piece.
    pub(super) fn label(&self, z: &Coefficient, mut cx: Context) -> Result<Option<i32>, RealError> {
        let center = Complex::new(
            Ball::new(z.re.center().clone(), Decimal::ZERO)?,
            Ball::new(z.im.center().clone(), Decimal::ZERO)?,
        );
        let distance = center
            .abs_with(&mut cx)?
            .interval_with(&mut cx)?
            .into_bounds()
            .1;
        let mut up = cx.with_rounding(Rounding::Ceiling);
        // Only the varying coordinate has a radius. It already covers
        // both endpoint distances from the *rounded* center.
        let radius = up.add(z.re.radius(), z.im.radius());
        let extent = up.add(&distance, &radius);
        let mut magnitude = Decimal::ZERO;
        let mut delta = Decimal::ZERO;
        for a in &self.bounds {
            // For B(w) = w A(w) + a, write B(w) − B(m) as
            // w (A(w) − A(m)) + (w − m) A(m).
            let shift = up.mul(&radius, &magnitude);
            delta = up.fma(&extent, &delta, &shift);
            magnitude = up.fma(&distance, &magnitude, a);
            if !delta.is_finite() || !magnitude.is_finite() {
                return Ok(None);
            }
        }
        if delta >= magnitude {
            return Ok(None);
        }
        let value = self.polynomial.evaluate_at(&center, cx.precision())?;
        let pad = Ball::new(Decimal::ZERO, delta)?;
        let image = value.add_with(&Complex::new(pad.clone(), pad), &mut cx)?;
        Ok(half_plane(&image))
    }
}

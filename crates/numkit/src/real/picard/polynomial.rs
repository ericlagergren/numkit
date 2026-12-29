//! A posteriori validation of polynomial trajectories.

use super::{Field, MAX_DIGITS, MAX_DIMENSION, check, contains, magnitude, output, restrict};
use crate::{
    BigUint, Context, Decimal,
    real::{Bounds, RealError},
};

mod threshold;
pub use threshold::{
    Threshold, ThresholdOutcome, ThresholdReport, ThresholdStop, locate_threshold,
};

/// Fixed work limits for [`validate_polynomial`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct PolynomialOptions {
    /// Requested significant digits for state enclosures, positive with
    /// room for 24 working digits in [`Context::MAX_PRECISION`].
    pub precision: usize,
    /// Use 2^depth equal panels. Allow space for two field evaluations
    /// per panel and an initial one, so depth is at most `usize::BITS - 2`.
    pub depth: u32,
}

/// Bounds for a polynomial approximation over an entire step.
///
/// The scalar quantities are upper bounds at working precision.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct PolynomialReport<const N: usize> {
    /// All exact solution states on the time interval.
    pub path: [Bounds; N],
    /// Exact solution states at the requested end time.
    pub endpoint: [Bounds; N],
    /// Maximum infinity-norm deviation of the initial box from P(0).
    pub initial_error: Decimal,
    /// Uniform infinity-norm bound on P′(s) − h f(a+sh,P(s)).
    pub residual: Decimal,
    /// Infinity-norm Lipschitz bound on h f over the supplied tube.
    pub lipschitz: Decimal,
    /// Uniform bound on the infinity-norm distance from the proposed path.
    pub radius: Decimal,
    /// Number of equal parameter panels used to bound the residual.
    pub panels: usize,
    /// Total field evaluations, including the full-tube call.
    pub evaluations: usize,
}

/// Validate a polynomial P against y′=f(t,y) for uncertain initial data.
///
/// Write a = `from`, h = `to` − a, t = a + s h with s in the unit
/// interval. Supply exact decimal coefficients of each component Pᵢ
/// in **descending powers of s**. An empty slice denotes zero. These
/// polynomials are candidate paths. Their derivatives are evaluated
/// directly, without differentiating any approximate remainder.
///
/// The field contract and tube requirements of [`super::enclose_step`]
/// apply. Enclose the initial discrepancy E, residual norm ρ, and
/// Lipschitz bound L for the normalized equation. Require the path P
/// enlarged by r = (E+ρ) exp(L) in every coordinate to fit the supplied
/// tube. A successful result proves existence and uniqueness for every
/// allowed initial state and fixed field, with uniform error at most r.
/// L need not be below one.
///
/// Use 24 guard digits and one full-tube evaluation followed by two
/// per panel. Final state enclosures round outward to the requested
/// precision, clipped to the tube. Equal times use **s=0 only** and
/// return the exact initial box, E as radius, zero residual and zero L,
/// without a field call.
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{Bounds, picard::{Field, PolynomialOptions, validate_polynomial}};
///
/// // y′=t from 0 to 2. In normalized time y=2s².
/// let options = PolynomialOptions {precision: 16, depth: 0};
/// let coeffs = [D::from(2),D::ZERO,D::ZERO];
/// let r = validate_polynomial(&[Bounds::singleton(D::ZERO)?],
///     &[Bounds::new(D::ZERO,D::from(2))?], &D::ZERO, &D::from(2), &[&coeffs],
///     options, |t,_,_| Ok(Field {
///         value:[t.clone()], time:[Bounds::singleton(D::ONE)?],
///         jacobian:[[Bounds::singleton(D::ZERO)?]],
///     }))?;
/// assert_eq!(r.radius,D::ZERO);
/// assert_eq!(r.endpoint,[Bounds::singleton(D::from(2))?]);
/// # Ok::<(),numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// Returns [`RealError::Limit`] outside 1–8 dimensions or the limits of
/// [`PolynomialOptions`], or above [`MAX_DIGITS`] digits
/// per external decimal. Nonfinite inputs, a tube excluding initial
/// states and detected contradictions give [`RealError::Domain`].
/// Unproved path containment gives [`RealError::Unresolved`].
/// Arithmetic and callback errors propagate.
pub fn validate_polynomial<const N: usize>(
    initial: &[Bounds; N],
    tube: &[Bounds; N],
    from: &Decimal,
    to: &Decimal,
    coefficients: &[&[Decimal]; N],
    options: PolynomialOptions,
    mut field: impl FnMut(&Bounds, &[Bounds; N], Context) -> Result<Field<N>, RealError>,
) -> Result<PolynomialReport<N>, RealError> {
    if !(1..=MAX_DIMENSION).contains(&N)
        || !(1..=Context::MAX_PRECISION - 24).contains(&options.precision)
        || options.depth > usize::BITS - 2
    {
        return Err(RealError::Limit);
    }
    for x in [from, to]
        .into_iter()
        .chain(coefficients.iter().flat_map(|p| p.iter()))
    {
        if !x.is_finite() {
            return Err(RealError::Domain);
        }
        if x.precision() > MAX_DIGITS {
            return Err(RealError::Limit);
        }
    }
    initial.iter().chain(tube).try_for_each(check)?;
    if !contains(tube, initial) {
        return Err(RealError::Domain);
    }
    bounded(initial, tube, from, to, coefficients, options, &mut field)
}

/// Enclose a decimal in a singleton interval.
fn point(x: impl Into<Decimal>) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(x.into())?)
}

/// Extended Horner recurrence for value and two exact formal derivatives.
struct Curve<const N: usize> {
    /// Values of each polynomial.
    value: [Bounds; N],
    /// First derivatives with respect to normalized time.
    first: [Bounds; N],
    /// Second derivatives with respect to normalized time.
    second: [Bounds; N],
}

#[expect(
    clippy::indexing_slicing,
    reason = "coordinate indices come from 0..N or an array of length N"
)]
impl<const N: usize> Curve<N> {
    /// Evaluate all coordinates and both derivatives on a panel.
    fn at(coefficients: &[&[Decimal]; N], s: &Bounds, cx: &mut Context) -> Result<Self, RealError> {
        let zero = point(0)?;
        let mut value: [Bounds; N] = core::array::from_fn(|_| zero.clone());
        let mut first = value.clone();
        let mut second = value.clone();
        for (i, terms) in coefficients.iter().enumerate() {
            for c in *terms {
                let twice = first[i].add_with(&first[i], cx)?;
                second[i] = second[i].mul_add_with(s, &twice, cx)?;
                first[i] = first[i].mul_add_with(s, &value[i], cx)?;
                value[i] = value[i].mul_add_with(s, &point(c.clone())?, cx)?;
            }
        }
        Ok(Self {
            value,
            first,
            second,
        })
    }

    /// Intersect the panel enclosures with bounds from its midpoint.
    fn tighten(
        &mut self,
        center: &Self,
        delta: &Bounds,
        cx: &mut Context,
    ) -> Result<(), RealError> {
        for i in 0..N {
            let slope = self.second[i].mul_add_with(delta, &center.first[i], cx)?;
            restrict(&mut self.first[i], &slope)?;
            let state = self.first[i].mul_add_with(delta, &center.value[i], cx)?;
            restrict(&mut self.value[i], &state)?;
        }
        Ok(())
    }
}

/// Encode index / 2^depth exactly. Deep grids can require a coefficient
/// above i128::MAX even when the number of panels fits in usize.
fn dyadic(index: usize, depth: u32) -> Result<Decimal, RealError> {
    let coefficient = BigUint::from(5u8).pow(depth) * index;
    Ok(Decimal::from_parts(false, coefficient, -i64::from(depth))?)
}

/// Field and time bounds for the complete step.
struct Step<const N: usize> {
    /// Initial time.
    start: Bounds,
    /// Full time interval.
    time: Bounds,
    /// Signed step length.
    h: Bounds,
    /// Field enclosure over the tube.
    full: Field<N>,
    /// Working precision and rounding settings.
    base: Context,
}

#[expect(
    clippy::indexing_slicing,
    reason = "coordinate indices come from 0..N or an array of length N"
)]
impl<const N: usize> Step<N> {
    /// Convert normalized time to the original time interval.
    fn at(&self, s: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
        let mut t = self.h.mul_add_with(s, &self.start, cx)?;
        restrict(&mut t, &self.time)?;
        Ok(t)
    }

    /// Bound the largest residual component using the midpoint and derivative bounds.
    fn residual(
        &self,
        curve: &Curve<N>,
        center: &Curve<N>,
        delta: &Bounds,
        panel: &Field<N>,
        mid: &Field<N>,
        cx: &mut Context,
    ) -> Result<Decimal, RealError> {
        let minus_h = self.h.clone().try_neg()?;
        let mut largest = Decimal::ZERO;
        for i in 0..N {
            // d f(a+sh,P(s)) / ds = h f_t + J P′.
            let mut derivative = self.h.mul_with(&panel.time[i], cx)?;
            for (j, v) in panel.jacobian[i].iter().zip(&curve.first) {
                derivative = j.mul_add_with(v, &derivative, cx)?;
            }
            let slope = minus_h.mul_add_with(&derivative, &curve.second[i], cx)?;
            let direct = minus_h.mul_add_with(&panel.value[i], &curve.first[i], cx)?;
            let central = minus_h.mul_add_with(&mid.value[i], &center.first[i], cx)?;
            let mut residual = slope.mul_add_with(delta, &central, cx)?;
            restrict(&mut residual, &direct)?;
            let error = magnitude(&residual);
            if largest < error {
                largest = error;
            }
        }
        Ok(largest)
    }
}

/// Amplify the initial error and residual by the exponential growth bound.
fn error_radius(
    initial: &Decimal,
    residual: &Decimal,
    lipschitz: &Decimal,
    cx: &mut Context,
) -> Result<Decimal, RealError> {
    if initial.is_zero() && residual.is_zero() {
        return Ok(Decimal::ZERO);
    }
    let sum = point(initial.clone())?.add_with(&point(residual.clone())?, cx)?;
    let growth = point(lipschitz.clone())?.exp_with(cx)?;
    Ok(sum.mul_with(&growth, cx)?.into_bounds().1)
}

/// Validate the path within the supplied work limits.
#[expect(
    clippy::indexing_slicing,
    reason = "coordinate indices come from 0..N or an array of length N"
)]
#[inline(never)]
fn bounded<const N: usize>(
    initial: &[Bounds; N],
    tube: &[Bounds; N],
    from: &Decimal,
    to: &Decimal,
    coefficients: &[&[Decimal]; N],
    options: PolynomialOptions,
    field: &mut impl FnMut(&Bounds, &[Bounds; N], Context) -> Result<Field<N>, RealError>,
) -> Result<PolynomialReport<N>, RealError> {
    let mut out = Context::new(options.precision).map_err(|_| RealError::Limit)?;
    let base = Context::new(options.precision + 24).map_err(|_| RealError::Limit)?;
    let mut cx = base;
    let mut initial_error = Decimal::ZERO;
    for (x, terms) in initial.iter().zip(coefficients) {
        let start = point(terms.last().cloned().unwrap_or(Decimal::ZERO))?;
        let error = magnitude(&x.sub_with(&start, &mut cx)?);
        if initial_error < error {
            initial_error = error;
        }
    }
    if from == to {
        return Ok(PolynomialReport {
            path: initial.clone(),
            endpoint: initial.clone(),
            radius: initial_error.clone(),
            initial_error,
            residual: Decimal::ZERO,
            lipschitz: Decimal::ZERO,
            panels: 0,
            evaluations: 0,
        });
    }
    let start = point(from.clone())?;
    let end = point(to.clone())?;
    let h = end.sub_with(&start, &mut cx)?;
    let time = start.clone().hull(end);
    let full = field(&time, tube, base)?;
    full.check()?;
    let lipschitz = full.scaled_lipschitz(&h, &mut cx, false)?;
    let step = Step {
        start,
        time,
        h,
        full,
        base,
    };
    let panels = 1usize << options.depth;
    let mut residual = Decimal::ZERO;
    let mut path = Curve::at(coefficients, &point(0)?, &mut cx)?.value;
    for j in 0..panels {
        let s = Bounds::new(dyadic(j, options.depth)?, dyadic(j + 1, options.depth)?)?;
        let mid = point(dyadic(2 * j + 1, options.depth + 1)?)?;
        let delta = s.sub_with(&mid, &mut cx)?;
        let mut curve = Curve::at(coefficients, &s, &mut cx)?;
        let mut center = Curve::at(coefficients, &mid, &mut cx)?;
        curve.tighten(&center, &delta, &mut cx)?;
        if !contains(tube, &curve.value) {
            return Err(RealError::Unresolved);
        }
        for i in 0..N {
            restrict(&mut center.value[i], &curve.value[i])?;
            path[i] = path[i].clone().hull(curve.value[i].clone());
        }
        let panel_time = step.at(&s, &mut cx)?;
        let mut panel = field(&panel_time, &curve.value, step.base)?;
        panel.check()?;
        panel.restrict(&step.full)?;
        let mut mid_time = step.at(&mid, &mut cx)?;
        restrict(&mut mid_time, &panel_time)?;
        let mut sample = field(&mid_time, &center.value, step.base)?;
        sample.check()?;
        sample.restrict(&panel)?;
        let error = step.residual(&curve, &center, &delta, &panel, &sample, &mut cx)?;
        if residual < error {
            residual = error;
        }
    }
    let radius = error_radius(&initial_error, &residual, &lipschitz, &mut cx)?;
    let spread = Bounds::new(-&radius, radius.clone())?;
    let mut endpoint = Curve::at(coefficients, &point(1)?, &mut cx)?.value;
    for i in 0..N {
        path[i] = path[i].add_with(&spread, &mut cx)?;
        endpoint[i] = endpoint[i].add_with(&spread, &mut cx)?;
        restrict(&mut endpoint[i], &path[i])?;
    }
    if !contains(tube, &path) {
        return Err(RealError::Unresolved);
    }
    output(&mut path, tube, &mut out)?;
    output(&mut endpoint, &path, &mut out)?;
    Ok(PolynomialReport {
        path,
        endpoint,
        initial_error,
        residual,
        lipschitz,
        radius,
        panels,
        evaluations: 2 * panels + 1,
    })
}

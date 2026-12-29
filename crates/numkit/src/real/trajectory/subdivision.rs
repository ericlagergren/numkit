//! Propagate interval boxes over equal elapsed-time increments.

use super::{Bounds, RealError, Report, bounded, magnitude, matrix_norm, validate};
use crate::{Context, Decimal};

/// Upper limit on the number of equal time increments.
pub const MAX_STEPS: usize = 128;
/// Maximum total number of retained vectors, counting degree zero
/// and both the endpoint and whole segment when requested.
pub const MAX_TERMS: usize = 4096;

/// Equal-step controls for [`enclose_subdivided`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Subdivision {
    /// Number of equal increments, in 1 through 128.
    pub steps: usize,
    /// Highest retained Taylor degree in each increment.
    pub order: usize,
    /// Output precision in significant decimal digits.
    pub precision: usize,
    /// Also enclose all times between zero and the requested times.
    pub include_path: bool,
}

/// Uniform bounds for a composition of Taylor steps.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct Enclosure<const N: usize> {
    /// Coordinate intervals including input uncertainty, outward
    /// arithmetic and accumulated Taylor tails.
    pub state: [Bounds; N],
    /// Upper bound on the difference between the true flow and the
    /// composition of exact truncated polynomials in the infinity norm.
    /// This bounds truncation alone and is already accounted for in the
    /// state intervals.
    pub accumulated_remainder: Decimal,
}

/// State bounds at requested times and optionally along the entire path.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct Subdivided<const N: usize> {
    /// Enclose every endpoint at a time in the supplied elapsed interval.
    pub endpoint: Enclosure<N>,
    /// If requested, enclose the whole time interval joining zero and
    /// the elapsed interval, including both ends of every segment.
    pub path: Option<Enclosure<N>>,
}

/// Enclose the same constant affine system as [`super::enclose_affine`]
/// using a fixed number of equal steps. A smaller time increment can
/// establish a converging tail where a single step failed. Each step
/// includes its own Taylor remainder and uses the preceding state box.
/// Outward intervals can grow as dependence on time and coefficients
/// is lost. Increasing the number of steps need not tighten the result.
///
/// Set [`Subdivision::include_path`] to include all intermediate times.
/// The path uses a separate interval evaluation per step. Each reported
/// remainder accounts for truncation across preceding steps.
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{Bounds, trajectory::{Subdivision, enclose_subdivided}};
/// let one = Bounds::singleton(D::ONE)?;
/// let zero = Bounds::singleton(D::ZERO)?;
/// let time = Bounds::singleton(D::from(8))?;
/// let options = Subdivision { steps: 8, order: 24, precision: 20, include_path: true };
/// // Unit velocity. The endpoint and the entire path have different ranges.
/// let r = enclose_subdivided(&[[zero.clone()]], &[one], &[zero.clone()], &time, &options)?;
/// assert_eq!(r.endpoint.state, [time.clone()]);
/// assert_eq!(r.path.map(|p| p.state), Some([zero.hull(time)]));
/// # Ok::<(), numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// As for [`super::enclose_affine`] at each step. [`RealError::Limit`]
/// also covers precision too high to reserve 32 guard digits in
/// [`Context::MAX_PRECISION`], step counts outside 1 through 128 and a total of more
/// than 4,096 retained vectors. Count (order + 1) times steps, doubled
/// for the optional path. Errors in any segment or in the propagated tail
/// bound abort the whole evaluation.
pub fn enclose_subdivided<const N: usize>(
    matrix: &[[Bounds; N]; N],
    forcing: &[Bounds; N],
    initial: &[Bounds; N],
    elapsed: &Bounds,
    options: &Subdivision,
) -> Result<Subdivided<N>, RealError> {
    let Subdivision {
        steps,
        order,
        precision,
        include_path,
    } = *options;
    validate(matrix, forcing, initial, elapsed, order, precision)?;
    // The inter-step context and each local series both add 16 digits.
    if precision > super::MAX_PRECISION - 16 {
        return Err(RealError::Limit);
    }
    let terms = (order + 1)
        .checked_mul(steps)
        .and_then(|n| n.checked_mul(if include_path { 2 } else { 1 }));
    if !(1..=MAX_STEPS).contains(&steps) || terms.is_none_or(|n| n > MAX_TERMS) {
        return Err(RealError::Limit);
    }
    integrate(matrix, forcing, initial, elapsed, options)
}

/// Bound the sensitivity of the truncated polynomial in its initial
/// state. Its linear part is Σ (tA)^j/j! through the retained degree.
/// Evaluate the norm majorant in nested form.
fn gain<const N: usize>(
    matrix: &[[Bounds; N]; N],
    delta: &Bounds,
    order: usize,
    cx: &mut Context,
) -> Result<Bounds, RealError> {
    let one = Bounds::singleton(Decimal::ONE)?;
    if order == 0 {
        return Ok(one);
    }
    let scale = Bounds::singleton(magnitude(delta))?;
    let mut scaled = matrix.clone();
    for x in scaled.iter_mut().flatten() {
        *x = x.mul_with(&scale, cx)?;
    }
    let majorant = Bounds::singleton(matrix_norm(&scaled, cx)?)?;
    let mut value = one.clone();
    for j in (1..=order).rev() {
        let factor = majorant.div_with(&Bounds::singleton(Decimal::from(j))?, cx)?;
        value = factor.mul_add_with(&value, &one, cx)?;
    }
    Ok(value)
}

impl<const N: usize> Enclosure<N> {
    /// Round state bounds and the remainder outward to output precision.
    fn finish(mut self, cx: &mut Context) -> Result<Self, RealError> {
        for x in &mut self.state {
            *x = x.round_with(cx)?;
        }
        self.accumulated_remainder = Bounds::singleton(self.accumulated_remainder)?
            .round_with(cx)?
            .into_bounds()
            .1;
        Ok(self)
    }

    /// Extend the path hull and retain the largest segment error.
    fn append(&mut self, next: Self) {
        for (x, y) in self.state.iter_mut().zip(next.state) {
            *x = x.clone().hull(y);
        }
        if next.accumulated_remainder > self.accumulated_remainder {
            self.accumulated_remainder = next.accumulated_remainder;
        }
    }
}

/// Add the local truncation error to the transported bound.
fn propagate<const N: usize>(
    step: Report<N>,
    inherited: &Bounds,
    cx: &mut Context,
) -> Result<Enclosure<N>, RealError> {
    // The input state box already enclosed the true initial data for
    // this step. Track the tail separately without padding twice.
    let (_, total) = inherited
        .add_with(&Bounds::singleton(step.remainder)?, cx)?
        .into_bounds();
    Ok(Enclosure {
        state: step.state,
        accumulated_remainder: total,
    })
}

/// Reserve array workspaces only after preflight.
#[inline(never)]
fn integrate<const N: usize>(
    matrix: &[[Bounds; N]; N],
    forcing: &[Bounds; N],
    initial: &[Bounds; N],
    elapsed: &Bounds,
    options: &Subdivision,
) -> Result<Subdivided<N>, RealError> {
    let Subdivision {
        steps,
        order,
        precision,
        include_path,
    } = *options;
    let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
    let p = precision + 16;
    let mut cx = Context::new(p).map_err(|_| RealError::Limit)?;
    let delta = elapsed.div_with(&Bounds::singleton(Decimal::from(steps))?, &mut cx)?;
    let segment = delta.clone().hull(Bounds::singleton(Decimal::ZERO)?);
    let mut endpoint = Enclosure {
        state: initial.clone(),
        accumulated_remainder: Decimal::ZERO,
    };
    let mut path = include_path.then(|| endpoint.clone());
    let mut growth = None;
    for _ in 0..steps {
        let mut inherited = Bounds::singleton(endpoint.accumulated_remainder)?;
        if !inherited.contains_zero() {
            let multiplier = match &growth {
                Some(value) => value,
                None => growth.insert(gain(matrix, &delta, order, &mut cx)?),
            };
            inherited = inherited.mul_with(multiplier, &mut cx)?;
        }
        if let Some(path) = &mut path {
            let all = bounded(matrix, forcing, &endpoint.state, &segment, order, p)?;
            path.append(propagate(all, &inherited, &mut cx)?);
        }
        let step = bounded(matrix, forcing, &endpoint.state, &delta, order, p)?;
        endpoint = propagate(step, &inherited, &mut cx)?;
    }
    Ok(Subdivided {
        endpoint: endpoint.finish(&mut out)?,
        path: path.map(|x| x.finish(&mut out)).transpose()?,
    })
}

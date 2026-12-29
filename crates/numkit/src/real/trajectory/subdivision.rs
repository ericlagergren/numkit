//! Propagate interval boxes over equal elapsed-time increments.

use alloc::vec::Vec;

use super::{
    Bounds, RawReport, RealError, bounded_slices, magnitude, matrix_norm_slices, validate_slices,
};
use crate::{
    Context, Decimal,
    real::workspace::{try_into_array, try_vec_from_slice},
};

/// Upper limit on the number of equal time increments.
pub const MAX_STEPS: usize = usize::MAX;
/// Maximum total number of retained vectors, counting degree zero
/// and both the endpoint and whole segment when requested.
pub const MAX_TERMS: usize = usize::MAX;

/// Equal-step controls for [`enclose_subdivided`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Subdivision {
    /// Positive number of equal increments.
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

/// Dynamic counterpart of [`Enclosure`] for internal step composition.
struct RawEnclosure {
    /// Coordinate intervals.
    state: Vec<Bounds>,
    /// Accumulated truncation bound.
    accumulated_remainder: Decimal,
}

/// Dynamic counterpart of [`Subdivided`] for internal step composition.
struct RawSubdivided {
    /// Endpoint enclosure.
    endpoint: RawEnclosure,
    /// Optional path enclosure.
    path: Option<RawEnclosure>,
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
/// [`Context::MAX_PRECISION`], zero steps and a total of more
/// than [`MAX_TERMS`] retained vectors. Count (order + 1) times steps, doubled
/// for the optional path. Errors in any segment or in the propagated tail
/// bound abort the whole evaluation.
pub fn enclose_subdivided<const N: usize>(
    matrix: &[[Bounds; N]; N],
    forcing: &[Bounds; N],
    initial: &[Bounds; N],
    elapsed: &Bounds,
    options: &Subdivision,
) -> Result<Subdivided<N>, RealError> {
    if !(1..=super::MAX_DIMENSION).contains(&N) {
        return Err(RealError::Limit);
    }
    let result = enclose_subdivided_slices(
        N,
        matrix.as_flattened(),
        forcing,
        initial,
        elapsed,
        options,
    )?;
    Ok(Subdivided {
        endpoint: result.endpoint.into_enclosure()?,
        path: result
            .path
            .map(RawEnclosure::into_enclosure)
            .transpose()?,
    })
}

/// Validate options and dimensions on flat slice inputs.
fn enclose_subdivided_slices(
    dimension: usize,
    matrix: &[Bounds],
    forcing: &[Bounds],
    initial: &[Bounds],
    elapsed: &Bounds,
    options: &Subdivision,
) -> Result<RawSubdivided, RealError> {
    let Subdivision {
        steps,
        order,
        precision,
        include_path,
    } = *options;
    validate_slices(
        dimension, matrix, forcing, initial, elapsed, order, precision,
    )?;
    // The inter-step context and each local series both add 16 digits.
    if precision > super::MAX_PRECISION - 16 {
        return Err(RealError::Limit);
    }
    let terms = (order + 1)
        .checked_mul(steps)
        .and_then(|n| n.checked_mul(if include_path { 2 } else { 1 }));
    if steps == 0 || terms.is_none() {
        return Err(RealError::Limit);
    }
    integrate_slices(dimension, matrix, forcing, initial, elapsed, options)
}

/// Bound the sensitivity of the truncated polynomial in its initial
/// state. Its linear part is Σ (tA)^j/j! through the retained degree.
/// Evaluate the norm majorant in nested form.
fn gain_slices(
    dimension: usize,
    matrix: &[Bounds],
    delta: &Bounds,
    order: usize,
    cx: &mut Context,
) -> Result<Bounds, RealError> {
    let one = Bounds::singleton(Decimal::ONE)?;
    if order == 0 {
        return Ok(one);
    }
    let scale = Bounds::singleton(magnitude(delta))?;
    let mut scaled = try_vec_from_slice(matrix)?;
    for x in &mut scaled {
        *x = x.mul_with(&scale, cx)?;
    }
    let majorant = Bounds::singleton(matrix_norm_slices(dimension, &scaled, cx)?)?;
    let mut value = one.clone();
    for j in (1..=order).rev() {
        let factor = majorant.div_with(&Bounds::singleton(Decimal::from(j))?, cx)?;
        value = factor.mul_add_with(&value, &one, cx)?;
    }
    Ok(value)
}

impl RawEnclosure {
    /// Convert dynamic storage back into the public fixed-array enclosure type.
    fn into_enclosure<const N: usize>(self) -> Result<Enclosure<N>, RealError> {
        Ok(Enclosure {
            state: try_into_array(self.state)?,
            accumulated_remainder: self.accumulated_remainder,
        })
    }

    /// Clone using fallible state storage.
    fn try_clone(&self) -> Result<Self, RealError> {
        Ok(Self {
            state: try_vec_from_slice(&self.state)?,
            accumulated_remainder: self.accumulated_remainder.clone(),
        })
    }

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
fn propagate(
    step: RawReport,
    inherited: &Bounds,
    cx: &mut Context,
) -> Result<RawEnclosure, RealError> {
    // The input state box already enclosed the true initial data for
    // this step. Track the tail separately without padding twice.
    let (_, total) = inherited
        .add_with(&Bounds::singleton(step.remainder)?, cx)?
        .into_bounds();
    Ok(RawEnclosure {
        state: step.state,
        accumulated_remainder: total,
    })
}

/// Reserve dynamic workspaces only after preflight.
#[inline(never)]
fn integrate_slices(
    dimension: usize,
    matrix: &[Bounds],
    forcing: &[Bounds],
    initial: &[Bounds],
    elapsed: &Bounds,
    options: &Subdivision,
) -> Result<RawSubdivided, RealError> {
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
    let mut endpoint = RawEnclosure {
        state: try_vec_from_slice(initial)?,
        accumulated_remainder: Decimal::ZERO,
    };
    let mut path = if include_path {
        Some(endpoint.try_clone()?)
    } else {
        None
    };
    let mut growth = None;
    for _ in 0..steps {
        let mut inherited = Bounds::singleton(endpoint.accumulated_remainder)?;
        if !inherited.contains_zero() {
            let multiplier = match &growth {
                Some(value) => value,
                None => growth.insert(gain_slices(dimension, matrix, &delta, order, &mut cx)?),
            };
            inherited = inherited.mul_with(multiplier, &mut cx)?;
        }
        if let Some(path) = &mut path {
            let all = bounded_slices(
                dimension,
                matrix,
                forcing,
                &endpoint.state,
                &segment,
                order,
                p,
            )?;
            path.append(propagate(all, &inherited, &mut cx)?);
        }
        let step = bounded_slices(
            dimension,
            matrix,
            forcing,
            &endpoint.state,
            &delta,
            order,
            p,
        )?;
        endpoint = propagate(step, &inherited, &mut cx)?;
    }
    Ok(RawSubdivided {
        endpoint: endpoint.finish(&mut out)?,
        path: path.map(|x| x.finish(&mut out)).transpose()?,
    })
}

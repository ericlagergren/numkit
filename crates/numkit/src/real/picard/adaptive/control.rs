//! Accuracy control and a piecewise quadratic enclosure of a certified prefix.

use alloc::vec::Vec;

use super::{
    Adaptive, AdaptiveReport, Field, RawDerivatives, RawField, advance_slices, half_sum,
};
use crate::{
    Context, Decimal,
    real::{
        Bounds, RealError,
        picard::{MAX_DIGITS, MAX_DIMENSION, MAX_PRECISION, check, magnitude},
        workspace::{try_as_array, try_into_array, try_vec, try_vec_from_slice},
    },
};

/// Certified prefix and a time-dependent enclosure of its trajectories.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct ControlledReport<const N: usize> {
    /// Picard enclosures and trial counts. Inspect the stop before using the endpoint.
    pub progress: AdaptiveReport<N>,
    /// Number of otherwise certified trials rejected for local accuracy.
    /// Included in [`AdaptiveReport::rejected`].
    pub accuracy_rejections: usize,
    /// One quadratic enclosure per accepted step, in integration order.
    pub segments: Vec<FlowSegment<N>>,
}

/// A quadratic with a uniform error bound on a closed time interval.
///
/// In each coordinate the nominal path at τ = t − `from` is
/// C + τ velocity + τ² acceleration / 2. The exact constant C starts
/// at the chosen initial midpoint and thereafter equals the previous
/// nominal endpoint. [`Self::constant`] encloses C including arithmetic
/// rounding. [`Self::error`] bounds the distance from the exact nominal
/// path to every admitted trajectory throughout this step.
#[derive(Clone, Debug, PartialEq)]
pub struct FlowSegment<const N: usize> {
    /// Exact starting time.
    pub from: Decimal,
    /// Exact ending time, possibly before the start.
    pub to: Decimal,
    /// Outward bounds on the constant term of the nominal polynomial.
    pub constant: [Bounds; N],
    /// Chosen linear coefficient.
    pub velocity: [Decimal; N],
    /// Twice the chosen quadratic coefficient.
    pub acceleration: [Decimal; N],
    /// Local acceleration remainder with exact starting state and velocity.
    pub local_error: [Decimal; N],
    /// Cumulative discrepancy, including initial and velocity uncertainty.
    pub error: [Decimal; N],
}

/// Enclose one decimal exactly.
fn point(x: Decimal) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(x)?)
}

/// Enclose signed time since the start of a step.
fn elapsed(time: &Bounds, from: &Decimal, cx: &mut Context) -> Result<Bounds, RealError> {
    Ok(time.sub_with(&point(from.clone())?, cx)?)
}

impl<const N: usize> FlowSegment<N> {
    /// Enclose every state at every requested time in this segment.
    ///
    /// Use the unmodified certificate returned by [`integrate_controlled`].
    /// Both neighboring segments cover their shared endpoint. The two
    /// enclosures may differ.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] outside the closed segment,
    /// [`RealError::Limit`] for precision outside 1–[`MAX_PRECISION`] or more
    /// than [`MAX_DIGITS`] digits per query endpoint. Arithmetic errors propagate.
    pub fn enclose(&self, time: &Bounds, precision: usize) -> Result<[Bounds; N], RealError> {
        if !(1..=MAX_PRECISION).contains(&precision) || !(1..=MAX_DIMENSION).contains(&N) {
            return Err(RealError::Limit);
        }
        check(time)?;
        let domain = point(self.from.clone())?.hull(point(self.to.clone())?);
        if !domain.encloses(time.clone()) {
            return Err(RealError::Domain);
        }
        let mut cx = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let mut values = self.nominal_vec(time, &mut cx)?;
        for (x, e) in values.iter_mut().zip(&self.error) {
            let radius = Bounds::new(-e, e.clone())?;
            *x = x.add_with(&radius, &mut cx)?.round_with(&mut out)?;
        }
        try_into_array(values)
    }

    /// Enclose the nominal quadratic before adding the discrepancy bound.
    fn nominal_vec(&self, time: &Bounds, cx: &mut Context) -> Result<Vec<Bounds>, RealError> {
        let tau = elapsed(time, &self.from, cx)?;
        let half = point(Decimal::new(5, 1))?;
        let mut values = try_vec_from_slice(&self.constant)?;
        for ((x, vel), acc) in values
            .iter_mut()
            .zip(&self.velocity)
            .zip(&self.acceleration)
        {
            let v = point(vel.clone())?;
            let a = point(acc.clone())?;
            let linear = tau.mul_add_with(&v, x, cx)?;
            // Avoid forming τ² on very long steps.
            let correction = tau.mul_with(&a, cx)?.mul_with(&half, cx)?;
            *x = tau.mul_add_with(&correction, &linear, cx)?;
        }
        Ok(values)
    }
}

/// Measure the actual distance to the chosen decimal, including any
/// rounding of the midpoint. Preserve exact singleton data.
fn center(x: &Bounds, cx: &mut Context) -> Result<(Decimal, Decimal), RealError> {
    let (lo, hi) = x.as_bounds();
    if lo == hi {
        return Ok((lo.clone(), Decimal::ZERO));
    }
    let mid = half_sum(lo, hi, *cx)?;
    let c = if &mid < lo {
        lo.clone()
    } else if &mid > hi {
        hi.clone()
    } else {
        mid
    };
    let delta = x.sub_with(&point(c.clone())?, cx)?;
    Ok((c, magnitude(&delta)))
}

/// Local error controller and the certified trajectory so far.
struct Control<'a, const N: usize> {
    /// Initial state box.
    initial: &'a [Bounds],
    /// Maximum local remainder in each coordinate.
    goals: &'a [Decimal],
    /// Trials rejected for local accuracy.
    rejected: usize,
    /// Enclosures for accepted steps in integration order.
    segments: Vec<FlowSegment<N>>,
}

impl<const N: usize> Control<'_, N> {
    /// Check the local goals before extending the trajectory and its error bounds.
    fn accept(
        &mut self,
        from: &Decimal,
        to: &Decimal,
        data: RawDerivatives,
        mut cx: Context,
    ) -> Result<(), RealError> {
        let n = self.initial.len();
        if self.goals.len() != n || data.acceleration.len() != n || data.start.len() != n {
            return Err(RealError::Domain);
        }
        let h = elapsed(&point(to.clone())?, from, &mut cx)?;
        let length = point(magnitude(&h))?;
        let half = point(Decimal::new(5, 1))?;
        let mut acceleration = try_vec(n)?;
        let mut local_error = try_vec(n)?;
        for (acc, goal) in data.acceleration.iter().zip(self.goals) {
            let (c, deviation) = center(acc, &mut cx)?;
            acceleration.push(c);
            let scaled = length
                .mul_with(&point(deviation)?, &mut cx)?
                .mul_with(&half, &mut cx)?;
            let bound = length.mul_with(&scaled, &mut cx)?.into_bounds().1;
            if &bound > goal {
                self.rejected += 1;
                return Err(RealError::Unresolved);
            }
            local_error.push(bound);
        }

        let (constant, mut error) = if let Some(prior) = self.segments.last() {
            (
                prior.nominal_vec(&point(from.clone())?, &mut cx)?,
                try_vec_from_slice(&prior.error)?,
            )
        } else {
            let mut constant = try_vec(n)?;
            let mut error = try_vec(n)?;
            for axis in self.initial {
                let (c, e) = center(axis, &mut cx)?;
                constant.push(point(c)?);
                error.push(e);
            }
            (constant, error)
        };
        let mut velocity = try_vec(n)?;
        for ((start, err), local) in data.start.iter().zip(&mut error).zip(&local_error) {
            let (v, deviation) = center(start, &mut cx)?;
            velocity.push(v);
            let previous = point(err.clone())?;
            let linear = length.mul_add_with(&point(deviation)?, &previous, &mut cx)?;
            *err = linear
                .add_with(&point(local.clone())?, &mut cx)?
                .into_bounds()
                .1;
        }
        self.segments.try_reserve(1).map_err(|_| RealError::Limit)?;
        self.segments.push(FlowSegment {
            from: from.clone(),
            to: to.clone(),
            constant: try_into_array(constant)?,
            velocity: try_into_array(velocity)?,
            acceleration: try_into_array(acceleration)?,
            local_error: try_into_array(local_error)?,
            error: try_into_array(error)?,
        });
        Ok(())
    }
}

/// Adapt Picard step sizes to a componentwise local acceleration error goal.
///
/// Uses [`super::integrate`]'s callback contract, work limits and prefix
/// semantics. For each proved step let A enclose y″ over the step and c
/// be its chosen center. With **exact** starting state and velocity, the
/// quadratic using acceleration c has componentwise error at most
/// d = |h|² sup |A − c| / 2. Reject the step and request bisection if
/// any outward d exceeds its corresponding absolute `goals` entry.
/// Reuse the proof's field evaluations.
///
/// Each accepted segment also encloses the difference between the actual
/// trajectories and a continuous piecewise quadratic. This cumulative
/// bound includes the spread of initial conditions and velocities. It
/// can exceed the local goal, as can the width of the Picard enclosures.
/// Equal times and zero accepted steps produce no segments.
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{Bounds, picard::{Adaptive, AdaptiveStop, Field, integrate_controlled}};
/// let zero = Bounds::singleton(D::ZERO)?;
/// let limits = Adaptive {precision: 16, refinements: 0, max_trials: 3};
/// // y′=3t², y(0)=0. On a half step d = 3/16.
/// let r = integrate_controlled(&[zero.clone()], &D::ZERO, &D::ONE, limits,
///     &[D::new(2,1)], |_,_,_,_| Ok([Bounds::new(D::ZERO,D::from(4))?]),
///     |t,_,mut cx| Ok(Field {
///         value:[t.square_with(&mut cx)?.mul_with(&Bounds::singleton(D::from(3))?, &mut cx)?],
///         time:[t.mul_with(&Bounds::singleton(D::from(6))?, &mut cx)?],
///         jacobian:[[zero.clone()]],
///     }))?;
/// assert_eq!(r.progress.stop, AdaptiveStop::Reached);
/// assert_eq!(r.accuracy_rejections, 1);
/// let half = Bounds::singleton(D::new(5,1))?;
/// for segment in &r.segments {
///     assert!(segment.enclose(&half, 16)?[0].contains(D::new(125,3)));
/// }
/// # Ok::<(),numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// The same errors as [`super::integrate`] apply. Negative or nonfinite
/// goals give [`RealError::Domain`], and more than [`MAX_DIGITS`] coefficient
/// digits per goal gives [`RealError::Limit`]. Arithmetic errors forming
/// the polynomial or its discrepancy bound propagate.
pub fn integrate_controlled<const N: usize>(
    initial: &[Bounds; N],
    from: &Decimal,
    to: &Decimal,
    limits: Adaptive,
    goals: &[Decimal; N],
    mut tube: impl FnMut(&Decimal, &Decimal, &[Bounds; N], Context) -> Result<[Bounds; N], RealError>,
    mut field: impl FnMut(&Bounds, &[Bounds; N], Context) -> Result<Field<N>, RealError>,
) -> Result<ControlledReport<N>, RealError> {
    if !(1..=MAX_DIMENSION).contains(&N) {
        return Err(RealError::Limit);
    }
    for goal in goals {
        if !goal.is_finite() || goal < &Decimal::ZERO {
            return Err(RealError::Domain);
        }
        if goal.precision() > MAX_DIGITS {
            return Err(RealError::Limit);
        }
    }
    let mut control = Control {
        initial,
        goals,
        rejected: 0,
        segments: Vec::new(),
    };
    let progress = advance_slices(
        initial,
        from,
        to,
        limits,
        &mut |a, b, state, cx| {
            let candidate = tube(a, b, try_as_array(state)?, cx)?;
            let mut vec = try_vec(N)?;
            vec.extend(candidate);
            Ok(vec)
        },
        &mut |time, state, cx| RawField::from_field(field(time, try_as_array(state)?, cx)?),
        &mut |a, b, d, cx| control.accept(a, b, d, cx),
    )?
    .into_report()?;
    Ok(ControlledReport {
        progress,
        accuracy_rejections: control.rejected,
        segments: control.segments,
    })
}

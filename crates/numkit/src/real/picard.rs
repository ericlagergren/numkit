//! Verified integration for continuously differentiable nonlinear ODEs.

use alloc::vec::Vec;

use crate::{
    Context, Decimal,
    real::{
        Bounds, RealError,
        workspace::{
            checked_field_elements, max_field_dimension, try_as_array, try_into_array, try_vec,
            try_vec_from_slice,
        },
    },
};

mod adaptive;
pub use adaptive::{
    Adaptive, AdaptiveReport, AdaptiveStop, ControlledReport, FlowSegment, MAX_TRIALS, integrate,
    integrate_controlled,
};

/// Maximum number of state variables.
pub const MAX_DIMENSION: usize = max_field_dimension::<Bounds>(isize::MAX as usize);
/// Maximum requested output precision in significant digits.
pub const MAX_PRECISION: usize = Context::MAX_PRECISION - 16;
/// Maximum additional field evaluations after the two initial calls.
pub const MAX_REFINEMENTS: usize = usize::MAX - 2;
/// Maximum number of digits in each supplied endpoint.
pub const MAX_DIGITS: usize = Context::MAX_PRECISION;

mod polynomial;
pub use polynomial::{
    PolynomialOptions, PolynomialReport, Threshold, ThresholdOutcome, ThresholdReport,
    ThresholdStop, locate_threshold, validate_polynomial,
};

/// Joint bounds for a vector field and its first derivatives.
#[derive(Clone, Debug, PartialEq)]
pub struct Field<const N: usize> {
    /// Each component of f(t,y).
    pub value: [Bounds; N],
    /// Explicit partial derivatives ∂fᵢ/∂t at fixed y.
    pub time: [Bounds; N],
    /// Entry (i,j) encloses ∂fᵢ/∂yⱼ.
    pub jacobian: [[Bounds; N]; N],
}

/// Dynamic vector-field and derivative bounds used inside solver workspaces.
pub(super) struct RawField {
    /// State dimension.
    dimension: usize,
    /// Each component of f(t,y).
    pub(super) value: Vec<Bounds>,
    /// Explicit partial derivatives ∂fᵢ/∂t at fixed y.
    pub(super) time: Vec<Bounds>,
    /// Row-major n × n Jacobian entries ∂fᵢ/∂yⱼ.
    pub(super) jacobian: Vec<Bounds>,
}

/// Reason for returning the current certificate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Stop {
    /// Equal times. No field evaluations were needed.
    ZeroStep,
    /// The last refinement left both working enclosures unchanged.
    Stable,
    /// The requested refinement budget was used.
    Budget,
}

/// A verified step for every admitted initial state and field.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct Report<const N: usize> {
    /// State bounds at the final time only.
    pub endpoint: [Bounds; N],
    /// State bounds at all intermediate times, including both endpoints.
    pub path: [Bounds; N],
    /// Upper bound below one on the initial Picard contraction factor.
    /// Retained at working precision. Zero for equal times.
    pub contraction: Decimal,
    /// Additional field evaluations on nested state enclosures.
    pub refinements: usize,
    /// Total callback count. Two plus the refinement count for a nonzero step.
    pub evaluations: usize,
    /// Why refinement ended. All variants carry valid enclosures.
    pub stop: Stop,
}

/// Enclose a step of y′=f(t,y) from any y(`from`) in `initial`.
///
/// The caller supplies a closed candidate `tube` containing the starting
/// box. Time may run forward or backward. First certify that the Picard
/// integral maps continuous paths in the tube into itself and has an
/// infinity-norm contraction bound strictly below one. Then intersect
/// direct integral bounds with a second-order enclosure using
/// y″ = ∂f/∂t + (∂f/∂y) f. Additional refinements repeat this calculation
/// on the narrower path enclosure. This certifies existence and uniqueness
/// for **each** admissible initial value and fixed field under the contract
/// below. The resulting enclosures can include additional states.
///
/// # Callback contract
///
/// Each field must be continuously differentiable on a neighborhood of
/// the entire time interval times the candidate tube. On every call,
/// `field(time, state, cx)` must enclose the same field and its indicated
/// derivatives on the entire closed product, accounting for rounding.
/// A family of fields is allowed if the bounds hold for every member.
/// Parameters are fixed along each trajectory. The routine cannot
/// establish these hypotheses from callback values alone.
///
/// The callback receives a fresh context with 16 guard digits. For
/// nonzero steps it runs on the full tube, then at the starting time on
/// the initial box, and at most `max_refinements` times on narrower
/// tubes. Output states round outward to `precision` digits, clipped to
/// the original tube. Equal times return the initial box with the same
/// output rounding, after validation but without checking the field.
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{Bounds, picard::{Field, enclose_step}};
///
/// // y′=y², y(0)=1. The exact state at t=0.2 is 1.25.
/// let initial = [Bounds::singleton(D::ONE)?];
/// let tube = [Bounds::new(D::ONE,D::new(15,1))?];
/// let r = enclose_step(&initial, &tube, &D::ZERO, &D::new(2,1), 16, 4,
///     |_, [y], mut cx| Ok(Field {
///         value: [y.square_with(&mut cx)?],
///         time: [Bounds::singleton(D::ZERO)?],
///         jacobian: [[y.add_with(y, &mut cx)?]],
///     }))?;
/// assert!(r.endpoint[0].contains(D::new(125,2)));
/// assert!(r.path[0].contains(D::ONE));
/// assert_eq!(r.contraction,D::new(6,1));
/// # Ok::<(),numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// Returns [`RealError::Limit`] outside 1–[`MAX_DIMENSION`] dimensions, 1–[`MAX_PRECISION`] digits,
/// 0–[`MAX_REFINEMENTS`] refinements or above [`MAX_DIGITS`] digits per external endpoint.
/// Nonfinite times, invalid initial containment or detected contradictory
/// enclosures give [`RealError::Domain`]. A failed self-map or contraction
/// check gives [`RealError::Unresolved`]. Try a shorter interval or a
/// different tube. Callback and arithmetic failures propagate.
pub fn enclose_step<const N: usize>(
    initial: &[Bounds; N],
    tube: &[Bounds; N],
    from: &Decimal,
    to: &Decimal,
    precision: usize,
    max_refinements: usize,
    mut field: impl FnMut(&Bounds, &[Bounds; N], Context) -> Result<Field<N>, RealError>,
) -> Result<Report<N>, RealError> {
    let report = checked_step_slices(
        initial,
        tube,
        from,
        to,
        precision,
        max_refinements,
        &mut |time, state, cx| RawField::from_field(field(time, try_as_array(state)?, cx)?),
    )?
    .report;
    Ok(Report {
        endpoint: try_into_array(report.endpoint)?,
        path: try_into_array(report.path)?,
        contraction: report.contraction,
        refinements: report.refinements,
        evaluations: report.evaluations,
        stop: report.stop,
    })
}

/// Taylor data from a certified nonzero step, reused for error control.
pub(super) struct RawDerivatives {
    /// Velocity at the start of the step.
    pub(super) start: Vec<Bounds>,
    /// Acceleration throughout the step.
    pub(super) acceleration: Vec<Bounds>,
}

/// Dynamic counterpart of [`Report`] for internal adaptive and single-step storage.
pub(super) struct RawReport {
    /// State bounds at the final time only.
    pub(super) endpoint: Vec<Bounds>,
    /// State bounds at all intermediate times, including both endpoints.
    pub(super) path: Vec<Bounds>,
    /// Upper bound below one on the initial Picard contraction factor.
    pub(super) contraction: Decimal,
    /// Additional field evaluations on nested state enclosures.
    pub(super) refinements: usize,
    /// Total callback count. Two plus the refinement count for a nonzero step.
    pub(super) evaluations: usize,
    /// Why refinement ended.
    pub(super) stop: Stop,
}

/// A verified step with its optional Taylor data.
pub(super) struct RawCertificate {
    /// Enclosures and work counts for the step.
    pub(super) report: RawReport,
    /// Absent when the step has zero duration.
    pub(super) derivatives: Option<RawDerivatives>,
}

/// Callback returning dynamic field enclosures on a time and state box.
pub(super) type FieldCallback<'a> =
    &'a mut dyn FnMut(&Bounds, &[Bounds], Context) -> Result<RawField, RealError>;

/// Validate the inputs and certify a single step on slice inputs.
pub(super) fn checked_step_slices(
    initial: &[Bounds],
    tube: &[Bounds],
    from: &Decimal,
    to: &Decimal,
    precision: usize,
    max_refinements: usize,
    field: FieldCallback<'_>,
) -> Result<RawCertificate, RealError> {
    validate_slices(initial, from, to, precision, max_refinements)?;
    if initial.len() != tube.len() {
        return Err(RealError::Domain);
    }
    tube.iter().try_for_each(check)?;
    if !contains(tube, initial) {
        return Err(RealError::Domain);
    }
    bounded_slices(initial, tube, from, to, precision, max_refinements, field)
}

/// Check the initial enclosure, times and iteration limits.
pub(super) fn validate_slices(
    initial: &[Bounds],
    from: &Decimal,
    to: &Decimal,
    precision: usize,
    max_refinements: usize,
) -> Result<(), RealError> {
    let dimension = initial.len();
    if !(1..=MAX_DIMENSION).contains(&dimension)
        || !(1..=MAX_PRECISION).contains(&precision)
        || max_refinements > MAX_REFINEMENTS
    {
        return Err(RealError::Limit);
    }
    checked_field_elements::<Bounds>(dimension, isize::MAX as usize)?;
    if !from.is_finite() || !to.is_finite() {
        return Err(RealError::Domain);
    }
    if from.precision().max(to.precision()) > MAX_DIGITS {
        return Err(RealError::Limit);
    }
    initial.iter().try_for_each(check)
}

/// Enforce the digit budget on both interval endpoints.
fn check(interval: &Bounds) -> Result<(), RealError> {
    let (a, b) = interval.as_bounds();
    if a.precision().max(b.precision()) > MAX_DIGITS {
        return Err(RealError::Limit);
    }
    Ok(())
}

/// Intersect two enclosures and reject inconsistent bounds.
fn restrict(a: &mut Bounds, b: &Bounds) -> Result<(), RealError> {
    *a = a.clone().intersection(b.clone()).ok_or(RealError::Domain)?;
    Ok(())
}

/// Test all coordinate inclusions for the proposed tube.
fn contains(outer: &[Bounds], inner: &[Bounds]) -> bool {
    outer.len() == inner.len() && outer.iter().zip(inner).all(|(x, y)| x.encloses(y.clone()))
}

/// Largest absolute value on a closed interval.
fn magnitude(x: &Bounds) -> Decimal {
    let (a, b) = x.as_bounds();
    if a.total_cmp_abs(b).is_gt() {
        a.abs()
    } else {
        b.abs()
    }
}

impl RawField {
    /// Convert a fixed-array callback response into checked dynamic storage.
    pub(super) fn from_field<const N: usize>(field: Field<N>) -> Result<Self, RealError> {
        let cells = checked_field_elements::<Bounds>(N, isize::MAX as usize)?;
        let mut value = try_vec(N)?;
        value.extend(field.value);
        let mut time = try_vec(N)?;
        time.extend(field.time);
        let mut jacobian = try_vec(cells)?;
        for row in field.jacobian {
            jacobian.extend(row);
        }
        Ok(Self {
            dimension: N,
            value,
            time,
            jacobian,
        })
    }

    /// Clone using fallible storage.
    pub(super) fn try_clone(&self) -> Result<Self, RealError> {
        Ok(Self {
            dimension: self.dimension,
            value: try_vec_from_slice(&self.value)?,
            time: try_vec_from_slice(&self.time)?,
            jacobian: try_vec_from_slice(&self.jacobian)?,
        })
    }

    /// Validate the field, its time derivative and its Jacobian.
    pub(super) fn check(&self, expected: usize) -> Result<(), RealError> {
        let cells = checked_field_elements::<Bounds>(expected, isize::MAX as usize)?;
        if self.dimension != expected
            || self.value.len() != expected
            || self.time.len() != expected
            || self.jacobian.len() != cells
        {
            return Err(RealError::Domain);
        }
        self.value
            .iter()
            .chain(&self.time)
            .chain(&self.jacobian)
            .try_for_each(check)
    }

    /// Intersect each component with the previous field enclosure.
    pub(super) fn restrict(&mut self, prior: &Self) -> Result<(), RealError> {
        if self.dimension != prior.dimension
            || self.value.len() != prior.value.len()
            || self.time.len() != prior.time.len()
            || self.jacobian.len() != prior.jacobian.len()
        {
            return Err(RealError::Domain);
        }
        for (a, b) in self
            .value
            .iter_mut()
            .zip(&prior.value)
            .chain(self.time.iter_mut().zip(&prior.time))
            .chain(self.jacobian.iter_mut().zip(&prior.jacobian))
        {
            restrict(a, b)?;
        }
        Ok(())
    }

    /// Multiply before summing so a short step can scale a large Jacobian.
    pub(super) fn scaled_lipschitz(
        &self,
        h: &Bounds,
        cx: &mut Context,
        require_contraction: bool,
    ) -> Result<Decimal, RealError> {
        let distance = Bounds::singleton(magnitude(h))?;
        let mut q = Decimal::ZERO;
        for row in self.jacobian.chunks_exact(self.dimension) {
            let mut sum = Bounds::singleton(Decimal::ZERO)?;
            for entry in row {
                let upper = Bounds::singleton(magnitude(entry))?;
                sum = distance.mul_add_with(&upper, &sum, cx)?;
                if require_contraction && *sum.as_bounds().1 >= Decimal::ONE {
                    return Err(RealError::Unresolved);
                }
            }
            let upper = sum.into_bounds().1;
            if q < upper {
                q = upper;
            }
        }
        Ok(q)
    }

    /// Enclose the derivative along the path as the time derivative plus the Jacobian times the velocity.
    fn acceleration(&self, cx: &mut Context) -> Result<Vec<Bounds>, RealError> {
        let mut result = try_vec_from_slice(&self.time)?;
        for (row, a) in self.jacobian.chunks_exact(self.dimension).zip(&mut result) {
            for (d, v) in row.iter().zip(&self.value) {
                *a = d.mul_add_with(v, a, cx)?;
            }
        }
        Ok(result)
    }
}

/// Enclose the integral step using the velocity range.
fn picard(
    initial: &[Bounds],
    h: &Bounds,
    velocity: &[Bounds],
    cx: &mut Context,
) -> Result<Vec<Bounds>, RealError> {
    let mut image = try_vec_from_slice(initial)?;
    for (x, v) in image.iter_mut().zip(velocity) {
        *x = h.mul_add_with(v, x, cx)?;
    }
    Ok(image)
}

/// Intersect the state with the Picard and second-order Taylor enclosures.
fn refine(
    state: &mut [Bounds],
    initial: &[Bounds],
    h: &Bounds,
    start: &[Bounds],
    velocity: &[Bounds],
    acceleration: &[Bounds],
    cx: &mut Context,
) -> Result<(), RealError> {
    let half = Bounds::singleton(Decimal::new(5, 1))?;
    let image = picard(initial, h, velocity, cx)?;
    let linear = picard(initial, h, start, cx)?;
    for (((state_i, img_i), lin_i), acc_i) in
        state.iter_mut().zip(&image).zip(&linear).zip(acceleration)
    {
        // h × (h × y″ / 2) avoids forming a possibly unrepresentable h².
        let correction = h.mul_with(acc_i, cx)?.mul_with(&half, cx)?;
        let taylor = h.mul_add_with(&correction, lin_i, cx)?;
        restrict(state_i, img_i)?;
        restrict(state_i, &taylor)?;
    }
    Ok(())
}

/// Round to the requested precision and retain the outer bounds.
fn output(state: &mut [Bounds], outer: &[Bounds], out: &mut Context) -> Result<(), RealError> {
    for (x, b) in state.iter_mut().zip(outer) {
        *x = x.round_with(out)?;
        restrict(x, b)?;
    }
    Ok(())
}

/// Validate the dimension before allocating square workspaces.
#[inline(never)]
fn bounded_slices(
    initial: &[Bounds],
    tube: &[Bounds],
    from: &Decimal,
    to: &Decimal,
    precision: usize,
    max_refinements: usize,
    field: FieldCallback<'_>,
) -> Result<RawCertificate, RealError> {
    let dimension = initial.len();
    let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
    if from == to {
        let mut state = try_vec_from_slice(initial)?;
        output(&mut state, tube, &mut out)?;
        let endpoint = try_vec_from_slice(&state)?;
        return Ok(RawCertificate {
            report: RawReport {
                endpoint,
                path: state,
                contraction: Decimal::ZERO,
                refinements: 0,
                evaluations: 0,
                stop: Stop::ZeroStep,
            },
            derivatives: None,
        });
    }
    let base = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
    let mut cx = base;
    let t0 = Bounds::singleton(from.clone())?;
    let t1 = Bounds::singleton(to.clone())?;
    let h = t1.sub_with(&t0, &mut cx)?;
    let elapsed = h.clone().hull(Bounds::singleton(Decimal::ZERO)?);
    let time = t0.clone().hull(t1);
    let mut full = field(&time, tube, base)?;
    full.check(dimension)?;
    let image = picard(initial, &elapsed, &full.value, &mut cx)?;
    if !contains(tube, &image) {
        return Err(RealError::Unresolved);
    }
    let contraction = full.scaled_lipschitz(&h, &mut cx, true)?;
    let mut start = field(&t0, initial, base)?;
    start.check(dimension)?;
    start.restrict(&full)?;
    let mut path = image;
    let mut endpoint = try_vec_from_slice(&path)?;
    let mut previous_path = try_vec_from_slice(&path)?;
    let mut previous_endpoint = try_vec_from_slice(&endpoint)?;
    let mut refinements = 0usize;
    let (stop, acceleration) = loop {
        previous_path.clone_from_slice(&path);
        previous_endpoint.clone_from_slice(&endpoint);
        let acceleration = full.acceleration(&mut cx)?;
        refine(
            &mut path,
            initial,
            &elapsed,
            &start.value,
            &full.value,
            &acceleration,
            &mut cx,
        )?;
        if !contains(&path, initial) {
            return Err(RealError::Domain);
        }
        refine(
            &mut endpoint,
            initial,
            &h,
            &start.value,
            &full.value,
            &acceleration,
            &mut cx,
        )?;
        for (x, b) in endpoint.iter_mut().zip(&path) {
            restrict(x, b)?;
        }
        if refinements > 0 && path == previous_path && endpoint == previous_endpoint {
            break (Stop::Stable, acceleration);
        }
        if refinements == max_refinements {
            break (Stop::Budget, acceleration);
        }
        let mut next = field(&time, &path, base)?;
        next.check(dimension)?;
        next.restrict(&full)?;
        start.restrict(&next)?;
        full = next;
        refinements = refinements.checked_add(1).ok_or(RealError::Limit)?;
    };
    output(&mut path, tube, &mut out)?;
    output(&mut endpoint, &path, &mut out)?;
    let evaluations = refinements.checked_add(2).ok_or(RealError::Limit)?;
    Ok(RawCertificate {
        report: RawReport {
            endpoint,
            path,
            contraction,
            refinements,
            evaluations,
            stop,
        },
        derivatives: Some(RawDerivatives {
            start: start.value,
            acceleration,
        }),
    })
}

#[cfg(test)]
mod tests {
    #[cfg(target_pointer_width = "64")]
    use super::MAX_DIMENSION;
    use super::{
        Bounds, Decimal, RawField, RealError, Vec, checked_field_elements, checked_step_slices,
        max_field_dimension, try_vec, try_vec_from_slice,
    };
    use crate::real::workspace::max_elements;

    #[test]
    fn dimension_matrix_overflow_and_allocation_guards() {
        let zero = Bounds::singleton(Decimal::ZERO).expect("zero interval");
        let empty: &[Bounds] = &[];
        assert_eq!(
            checked_step_slices(
                empty,
                empty,
                &Decimal::ZERO,
                &Decimal::ZERO,
                8,
                0,
                &mut |_, _, _| Err(RealError::Unresolved),
            )
            .err(),
            Some(RealError::Limit)
        );
        assert_eq!(
            checked_step_slices(
                core::slice::from_ref(&zero),
                &[zero.clone(), zero.clone()],
                &Decimal::ZERO,
                &Decimal::ZERO,
                8,
                0,
                &mut |_, _, _| Err(RealError::Unresolved),
            )
            .err(),
            Some(RealError::Domain)
        );
        // Malformed Jacobian dimensions returned from callback.
        assert_eq!(
            checked_step_slices(
                core::slice::from_ref(&zero),
                core::slice::from_ref(&zero),
                &Decimal::ZERO,
                &Decimal::ONE,
                8,
                0,
                &mut |_, _, _| Ok(RawField {
                    dimension: 1,
                    value: try_vec_from_slice(core::slice::from_ref(&zero))?,
                    time: try_vec_from_slice(core::slice::from_ref(&zero))?,
                    jacobian: Vec::new(),
                }),
            )
            .err(),
            Some(RealError::Domain)
        );
        // 32-bit target field/square overflow: 65536^2 overflows u32 and byte limit.
        let thirty_two_limit = i32::MAX as usize;
        assert_eq!(
            checked_field_elements::<Bounds>(1usize << 16, thirty_two_limit),
            Err(RealError::Limit)
        );
        let max_32 = max_field_dimension::<Bounds>(thirty_two_limit);
        assert!(checked_field_elements::<Bounds>(max_32, thirty_two_limit).is_ok());
        assert_eq!(
            checked_field_elements::<Bounds>(max_32 + 1, thirty_two_limit),
            Err(RealError::Limit)
        );
        assert_eq!(
            try_vec::<Bounds>(max_elements::<Bounds>(isize::MAX as usize).saturating_add(1)).err(),
            Some(RealError::Limit)
        );
        assert_eq!(try_vec::<Bounds>(usize::MAX).err(), Some(RealError::Limit));
        #[cfg(target_pointer_width = "64")]
        assert_eq!(
            try_vec::<Bounds>(MAX_DIMENSION * MAX_DIMENSION).err(),
            Some(RealError::Limit)
        );
    }
}

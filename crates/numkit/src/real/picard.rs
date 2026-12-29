//! Verified integration for continuously differentiable nonlinear ODEs.

use crate::{
    Context, Decimal,
    real::{Bounds, RealError},
};

mod adaptive;
pub use adaptive::{
    Adaptive, AdaptiveReport, AdaptiveStop, ControlledReport, FlowSegment, MAX_TRIALS, integrate,
    integrate_controlled,
};

/// Maximum number of state variables.
pub const MAX_DIMENSION: usize = 8;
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
/// Returns [`RealError::Limit`] outside 1–8 dimensions, 1–[`MAX_PRECISION`] digits,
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
    field: impl FnMut(&Bounds, &[Bounds; N], Context) -> Result<Field<N>, RealError>,
) -> Result<Report<N>, RealError> {
    Ok(checked_step(initial, tube, from, to, precision, max_refinements, field)?.report)
}

/// Taylor data from a certified nonzero step, reused for error control.
struct Derivatives<const N: usize> {
    /// Velocity at the start of the step.
    start: [Bounds; N],
    /// Acceleration throughout the step.
    acceleration: [Bounds; N],
}

/// A verified step with its optional Taylor data.
struct Certificate<const N: usize> {
    /// Enclosures and work counts for the step.
    report: Report<N>,
    /// Absent when the step has zero duration.
    derivatives: Option<Derivatives<N>>,
}

/// Validate the inputs and certify a single step.
fn checked_step<const N: usize>(
    initial: &[Bounds; N],
    tube: &[Bounds; N],
    from: &Decimal,
    to: &Decimal,
    precision: usize,
    max_refinements: usize,
    mut field: impl FnMut(&Bounds, &[Bounds; N], Context) -> Result<Field<N>, RealError>,
) -> Result<Certificate<N>, RealError> {
    validate(initial, from, to, precision, max_refinements)?;
    tube.iter().try_for_each(check)?;
    if !contains(tube, initial) {
        return Err(RealError::Domain);
    }
    bounded(
        initial,
        tube,
        from,
        to,
        precision,
        max_refinements,
        &mut field,
    )
}

/// Check the initial enclosure, times and iteration limits.
fn validate<const N: usize>(
    initial: &[Bounds; N],
    from: &Decimal,
    to: &Decimal,
    precision: usize,
    max_refinements: usize,
) -> Result<(), RealError> {
    if !(1..=MAX_DIMENSION).contains(&N)
        || !(1..=MAX_PRECISION).contains(&precision)
        || max_refinements > MAX_REFINEMENTS
    {
        return Err(RealError::Limit);
    }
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
fn contains<const N: usize>(outer: &[Bounds; N], inner: &[Bounds; N]) -> bool {
    outer.iter().zip(inner).all(|(x, y)| x.encloses(y.clone()))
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

impl<const N: usize> Field<N> {
    /// Validate the field, its time derivative and its Jacobian.
    fn check(&self) -> Result<(), RealError> {
        self.value
            .iter()
            .chain(&self.time)
            .chain(self.jacobian.iter().flatten())
            .try_for_each(check)
    }

    /// Intersect each component with the previous field enclosure.
    fn restrict(&mut self, prior: &Self) -> Result<(), RealError> {
        for (a, b) in self
            .value
            .iter_mut()
            .zip(&prior.value)
            .chain(self.time.iter_mut().zip(&prior.time))
            .chain(
                self.jacobian
                    .iter_mut()
                    .flatten()
                    .zip(prior.jacobian.iter().flatten()),
            )
        {
            restrict(a, b)?;
        }
        Ok(())
    }

    /// Multiply before summing so a short step can scale a large Jacobian.
    fn scaled_lipschitz(
        &self,
        h: &Bounds,
        cx: &mut Context,
        require_contraction: bool,
    ) -> Result<Decimal, RealError> {
        let distance = Bounds::singleton(magnitude(h))?;
        let mut q = Decimal::ZERO;
        for row in &self.jacobian {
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
    fn acceleration(&self, cx: &mut Context) -> Result<[Bounds; N], RealError> {
        let mut result = self.time.clone();
        for (row, a) in self.jacobian.iter().zip(&mut result) {
            for (d, v) in row.iter().zip(&self.value) {
                *a = d.mul_add_with(v, a, cx)?;
            }
        }
        Ok(result)
    }
}

/// Enclose the integral step using the velocity range.
fn picard<const N: usize>(
    initial: &[Bounds; N],
    h: &Bounds,
    velocity: &[Bounds; N],
    cx: &mut Context,
) -> Result<[Bounds; N], RealError> {
    let mut image = initial.clone();
    for (x, v) in image.iter_mut().zip(velocity) {
        *x = h.mul_add_with(v, x, cx)?;
    }
    Ok(image)
}

/// Intersect the state with the Picard and second-order Taylor enclosures.
#[expect(
    clippy::indexing_slicing,
    reason = "all four coordinate arrays have length N and the loop covers 0..N"
)]
fn refine<const N: usize>(
    state: &mut [Bounds; N],
    initial: &[Bounds; N],
    h: &Bounds,
    start: &[Bounds; N],
    velocity: &[Bounds; N],
    acceleration: &[Bounds; N],
    cx: &mut Context,
) -> Result<(), RealError> {
    let half = Bounds::singleton(Decimal::new(5, 1))?;
    let image = picard(initial, h, velocity, cx)?;
    let linear = picard(initial, h, start, cx)?;
    for i in 0..N {
        // h × (h × y″ / 2) avoids forming a possibly unrepresentable h².
        let correction = h.mul_with(&acceleration[i], cx)?.mul_with(&half, cx)?;
        let taylor = h.mul_add_with(&correction, &linear[i], cx)?;
        restrict(&mut state[i], &image[i])?;
        restrict(&mut state[i], &taylor)?;
    }
    Ok(())
}

/// Round to the requested precision and retain the outer bounds.
fn output<const N: usize>(
    state: &mut [Bounds; N],
    outer: &[Bounds; N],
    out: &mut Context,
) -> Result<(), RealError> {
    for (x, b) in state.iter_mut().zip(outer) {
        *x = x.round_with(out)?;
        restrict(x, b)?;
    }
    Ok(())
}

/// Validate the const dimension before allocating square workspaces.
#[inline(never)]
fn bounded<const N: usize>(
    initial: &[Bounds; N],
    tube: &[Bounds; N],
    from: &Decimal,
    to: &Decimal,
    precision: usize,
    max_refinements: usize,
    field: &mut impl FnMut(&Bounds, &[Bounds; N], Context) -> Result<Field<N>, RealError>,
) -> Result<Certificate<N>, RealError> {
    let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
    if from == to {
        let mut state = initial.clone();
        output(&mut state, tube, &mut out)?;
        return Ok(Certificate {
            report: Report {
                endpoint: state.clone(),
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
    full.check()?;
    let image = picard(initial, &elapsed, &full.value, &mut cx)?;
    if !contains(tube, &image) {
        return Err(RealError::Unresolved);
    }
    let contraction = full.scaled_lipschitz(&h, &mut cx, true)?;
    let mut start = field(&t0, initial, base)?;
    start.check()?;
    start.restrict(&full)?;
    let mut path = image;
    let mut endpoint = path.clone();
    let mut refinements = 0;
    let (stop, acceleration) = loop {
        let previous_path = path.clone();
        let previous_endpoint = endpoint.clone();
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
        next.check()?;
        next.restrict(&full)?;
        start.restrict(&next)?;
        full = next;
        refinements += 1;
    };
    output(&mut path, tube, &mut out)?;
    output(&mut endpoint, &path, &mut out)?;
    Ok(Certificate {
        report: Report {
            endpoint,
            path,
            contraction,
            refinements,
            evaluations: refinements + 2,
            stop,
        },
        derivatives: Some(Derivatives {
            start: start.value,
            acceleration,
        }),
    })
}

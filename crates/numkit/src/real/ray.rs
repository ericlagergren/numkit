//! End-to-end enclosures for one-sided improper integrals.

use alloc::{vec, vec::Vec};

use crate::{
    Context, Decimal, Rounding,
    real::{Bounds, RealError},
};

mod endpoint;
pub use endpoint::{EndpointPower, integrate_endpoint};

/// The infinite end of an integral, always oriented from left to right.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RaySide {
    /// Integrate from −∞ to the upper endpoint of the initial panel.
    Left,
    /// Integrate from the lower endpoint of the initial panel to +∞.
    Right,
}

/// Pointwise bounds on an entire tail, conditional on the caller's proof.
///
/// At the supplied cutoff c, put x = c + t on the right and x = c − t on
/// the left. The bound must hold for **every** real t ≥ 0. The signed
/// envelope may be positive, negative or span zero. Both decay laws
/// imply absolute convergence for a locally integrable function.
#[derive(Clone, Debug, PartialEq)]
pub enum RayTail {
    /// f(x) belongs to envelope × (1 + t / scale)^(−exponent).
    Power {
        /// Interval multiplying the decay factor.
        envelope: Bounds,
        /// Strictly positive length scale.
        scale: Decimal,
        /// Integer power at least two.
        exponent: u32,
    },
    /// f(x) belongs to envelope × exp(−rate × t).
    Exponential {
        /// Interval multiplying the decay factor.
        envelope: Bounds,
        /// Strictly positive rate.
        rate: Decimal,
    },
}

/// Why [`integrate_ray`] or [`integrate_endpoint`] retained the current partition.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ImproperStop {
    /// The entire integral meets the requested absolute width.
    Target,
    /// The step budget ran out before reaching the target.
    Budget,
    /// No uncertain panel or tail could be subdivided at this precision
    /// and within the coordinate limits.
    Stalled,
    /// A callback returned [`RealError::Unresolved`] during refinement.
    Unresolved,
}

/// Conditional certificate for an entire improper integral.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct ImproperIntegral {
    /// Intersection of the bounds from all complete partitions.
    pub bounds: Bounds,
    /// Integral over the current finite portion in increasing orientation.
    pub finite: Bounds,
    /// Integral over the remaining open tail in increasing orientation.
    pub tail: Bounds,
    /// Common endpoint of [`Self::finite`] and [`Self::tail`] in the domain.
    pub cutoff: Decimal,
    /// Successful finite panel splits.
    pub splits: usize,
    /// Successful extensions of the finite region.
    pub extensions: usize,
    /// Why the algorithm stopped. Only [`ImproperStop::Target`] certifies the
    /// requested width.
    pub stop: ImproperStop,
}

/// Check the precision and make a context.
fn context(p: usize) -> Result<Context, RealError> {
    if !(1..=4096).contains(&p) {
        return Err(RealError::Limit);
    }
    Context::new(p).map_err(|_| RealError::Limit)
}

/// Check that a number is finite and within the size budget.
/// This also bounds the scale of nonzero inputs by 16,384 + 4,095.
/// Canonicalize zero before using it in a midpoint or directed operation.
fn scalar(x: Decimal) -> Result<Decimal, RealError> {
    if !x.is_finite() {
        return Err(RealError::Domain);
    }
    if x.is_zero() {
        return Ok(Decimal::ZERO);
    }
    if x.precision() > 4096 || x.adjusted().unsigned_abs() > 16384 {
        return Err(RealError::Limit);
    }
    Ok(x)
}

/// Check both endpoints with [`scalar`].
fn checked(x: Bounds) -> Result<Bounds, RealError> {
    let (a, b) = x.into_bounds();
    Ok(Bounds::new(scalar(a)?, scalar(b)?)?)
}

impl RayTail {
    /// Integrate the supplied bounds over t ≥ 0. The power law has
    /// total weight scale / (exponent − 1), the exponential 1 / rate.
    ///
    /// # Errors
    ///
    /// Rejects nonpositive scales or rates, powers below two and inputs
    /// outside the numeric limits of [`integrate_ray`].
    pub fn integral_at(&self, precision: usize) -> Result<Bounds, RealError> {
        let mut cx = context(precision)?;
        let (numerator, denominator) = match self {
            Self::Power {
                envelope,
                scale,
                exponent,
            } => {
                let s = scalar(scale.clone())?;
                if s <= Decimal::ZERO || *exponent < 2 {
                    return Err(RealError::Domain);
                }
                let a = checked(envelope.clone())?.mul_with(&Bounds::singleton(s)?, &mut cx)?;
                (a, Decimal::from(*exponent - 1))
            }
            Self::Exponential { envelope, rate } => {
                let r = scalar(rate.clone())?;
                if r <= Decimal::ZERO {
                    return Err(RealError::Domain);
                }
                (checked(envelope.clone())?, r)
            }
        };
        Ok(numerator.div_with(&Bounds::singleton(denominator)?, &mut cx)?)
    }
}

/// One finite piece of the ray.
struct Panel {
    /// Where the piece lies.
    domain: Bounds,
    /// Bounds on its integral.
    area: Bounds,
    /// Width of `area`, rounded up.
    width: Decimal,
    /// Where to split it, if a usable interior point exists.
    split: Option<Decimal>,
}

impl Panel {
    /// Integrate over `domain` and choose a split point.
    fn build(
        domain: Bounds,
        mut cx: Context,
        panel: &mut impl FnMut(&Bounds, Context) -> Result<Bounds, RealError>,
    ) -> Result<Self, RealError> {
        let area = checked(panel(&domain, cx)?)?;
        let width = area.width_with(&mut cx)?;
        let (a, b) = domain.as_bounds();
        let mid = cx.mean(&[a.clone(), b.clone()])?;
        let split = coordinate(mid)?.filter(|m| a < m && m < b);
        Ok(Self {
            domain,
            area,
            width,
            split,
        })
    }
}

/// A split point or cutoff, or `None` if it exceeds the budget.
/// A valid coordinate can fall beyond the budget on the next extension
/// or after cancellation in a mean. Leave that contribution unsplit.
fn coordinate(x: Decimal) -> Result<Option<Decimal>, RealError> {
    match scalar(x) {
        Ok(c) => Ok(Some(c)),
        Err(RealError::Limit) => Ok(None),
        Err(e) => Err(e),
    }
}

/// Intersect two bounds on one integral. Disjoint bounds are an error.
fn overlap(a: Bounds, b: &Bounds) -> Result<Bounds, RealError> {
    a.intersection(b.clone()).ok_or(RealError::Domain)
}

/// The next refinement.
enum Step {
    /// Split the panel at this index at this point.
    Split(usize, Decimal),
    /// Move the cutoff out to this point.
    Extend(Decimal),
}

/// The end of the domain beyond the current cutoff.
enum End<'a> {
    /// A ray extending toward infinity.
    Infinite(RaySide),
    /// A finite endpoint excluded from every panel.
    Open(&'a Decimal),
}

impl End<'_> {
    /// Choose a new cutoff strictly inside the remaining tail, if possible.
    fn next(
        &self,
        cutoff: &Decimal,
        anchor: &Decimal,
        mut cx: Context,
    ) -> Result<Option<Decimal>, RealError> {
        match self {
            Self::Infinite(side) => {
                let rounding = match side {
                    RaySide::Left => Rounding::Floor,
                    RaySide::Right => Rounding::Ceiling,
                };
                let outer = cx
                    .with_rounding(rounding)
                    .fma(&Decimal::from(2), cutoff, &-anchor);
                Ok(coordinate(outer)?.filter(|next| match side {
                    RaySide::Left => next < cutoff,
                    RaySide::Right => next > cutoff,
                }))
            }
            Self::Open(endpoint) => {
                // The rounded mean may equal a boundary or lie outside
                // the tail. Neither case permits a new closed panel.
                let mid = cx.mean(&[cutoff.clone(), (*endpoint).clone()])?;
                Ok(coordinate(mid)?.filter(|next| {
                    (*endpoint < next && next < cutoff) || (cutoff < next && next < *endpoint)
                }))
            }
        }
    }
}

/// Choose the next refinement, if any.
/// Pick the widest refinable contribution. On a tie prefer the tail.
fn select(
    panels: &[Panel],
    report: &ImproperIntegral,
    end: &End<'_>,
    anchor: &Decimal,
    mut cx: Context,
) -> Result<Option<Step>, RealError> {
    let mut widest = Decimal::ZERO;
    let mut choice = None;
    let width = report.tail.width_with(&mut cx)?;
    if !width.is_zero()
        && let Some(next) = end.next(&report.cutoff, anchor, cx)?
    {
        choice = Some(Step::Extend(next));
        widest = width;
    }
    for (i, panel) in panels.iter().enumerate() {
        if let Some(mid) = &panel.split
            && panel.width > widest
        {
            choice = Some(Step::Split(i, mid.clone()));
            widest = panel.width.clone();
        }
    }
    Ok(choice)
}

impl ImproperIntegral {
    /// Apply one refinement.
    /// Finish both callbacks and check local consistency before replacing
    /// any part of the last complete partition.
    #[expect(
        clippy::indexing_slicing,
        reason = "select returns the index of a panel"
    )]
    fn advance(
        &mut self,
        step: Step,
        side: RaySide,
        panels: &mut Vec<Panel>,
        cx: Context,
        panel: &mut impl FnMut(&Bounds, Context) -> Result<Bounds, RealError>,
        tail: &mut impl FnMut(&Decimal, Context) -> Result<Bounds, RealError>,
    ) -> Result<(), RealError> {
        let mut sum = Context::new(cx.precision() + 12).map_err(|_| RealError::Limit)?;
        match step {
            Step::Split(i, mid) => {
                let (a, b) = panels[i].domain.as_bounds();
                let left = Panel::build(Bounds::new(a.clone(), mid.clone())?, cx, panel)?;
                let right = Panel::build(Bounds::new(mid, b.clone())?, cx, panel)?;
                let _ = overlap(left.area.add_with(&right.area, &mut sum)?, &panels[i].area)?;
                panels[i] = left;
                panels.push(right);
                let mut total = Bounds::singleton(Decimal::ZERO)?;
                for child in panels.iter() {
                    total = total.add_with(&child.area, &mut sum)?;
                }
                self.finite = overlap(total, &self.finite)?;
                self.splits += 1;
            }
            Step::Extend(next) => {
                let c = self.cutoff.clone();
                let domain = match side {
                    RaySide::Left => Bounds::new(next.clone(), c)?,
                    RaySide::Right => Bounds::new(c, next.clone())?,
                };
                let slab = Panel::build(domain, cx, panel)?;
                let new_tail = tail(&next, cx)?;
                let _ = overlap(slab.area.add_with(&new_tail, &mut sum)?, &self.tail)?;
                self.finite = self.finite.add_with(&slab.area, &mut sum)?;
                self.tail = new_tail;
                self.cutoff = next;
                self.extensions += 1;
                panels.push(slab);
            }
        }
        Ok(())
    }
}

/// Enclose a signed improper integral using finite panel proofs and a
/// pointwise tail bound. With initial panel `[a,b]`, integrate over `[a,+∞)`
/// for [`RaySide::Right`] and `(−∞,b]` for [`RaySide::Left`].
///
/// For one locally integrable function, `panel` must enclose its **integral**
/// over every requested finite panel in increasing orientation. For
/// example, use [`Decimal::integrate_simpson`] with a proved derivative
/// bound. At every requested cutoff, `tail` must establish [`RayTail`]'s
/// pointwise condition on the entire remaining ray. The solver cannot
/// verify these assumptions. Samples alone cannot justify either proof.
///
/// Each callback receives a fresh nearest-even context at `precision`
/// digits. Use outward arithmetic inside the callbacks. A zero budget
/// still evaluates both initial contributions. Each further step either
/// bisects a finite panel at a rounded interior mean or approximately
/// doubles the covered length, rounding the cutoff away from the finite
/// endpoint. Try the largest refinable contribution first. At most
/// 2 + 2 × `max_steps` callbacks are made. Work inside a callback is up
/// to the caller. The final partition has 1 + splits + extensions panels.
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{Bounds, RaySide, ImproperStop, RayTail, integrate_ray};
///
/// // (1+x)⁻² on [0,+∞). The initial panel has integral 1/2.
/// let panel = Bounds::new(D::ZERO, D::ONE)?;
/// let result = integrate_ray(&panel, RaySide::Right, 16, &D::ZERO, 0,
///     |x, mut cx| {
///         let (a,b) = x.as_bounds();
///         let one = Bounds::singleton(D::ONE)?;
///         let mut primitive = |t: &D| {
///             let d = one.add_with(&Bounds::singleton(t.clone())?, &mut cx)?;
///             one.div_with(&d, &mut cx)
///         };
///         Ok(primitive(a)?.sub_with(&primitive(b)?, &mut cx)?)
///     },
///     |c, mut cx| {
///         let scale = cx.add(&D::ONE, c);
///         let s = Bounds::singleton(scale.clone())?;
///         let envelope = Bounds::singleton(D::ONE)?.div_with(&s.square_with(&mut cx)?, &mut cx)?;
///         Ok(RayTail::Power { envelope, scale, exponent: 2 })
///     })?;
/// assert_eq!(result.stop, ImproperStop::Target);
/// assert_eq!(result.bounds, Bounds::singleton(D::ONE)?);
/// # Ok::<(), numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// Requires a positive-length initial interval, nonnegative finite
/// tolerance, 1 through 4096 digits and at most 255 steps. Nonzero
/// inputs including callback results require at most 4096 digits and
/// absolute adjusted exponent at most 16384. Invalid parameters and
/// contradictory enclosures give [`RealError::Domain`]. Work limits give
/// [`RealError::Limit`]. Propagates arithmetic and callback errors, except
/// [`RealError::Unresolved`] during refinement retains the previous
/// partition with [`ImproperStop::Unresolved`].
pub fn integrate_ray(
    initial: &Bounds,
    side: RaySide,
    precision: usize,
    tolerance: &Decimal,
    max_steps: usize,
    panel: impl FnMut(&Bounds, Context) -> Result<Bounds, RealError>,
    mut tail: impl FnMut(&Decimal, Context) -> Result<RayTail, RealError>,
) -> Result<ImproperIntegral, RealError> {
    integrate(
        initial,
        End::Infinite(side),
        precision,
        tolerance,
        max_steps,
        panel,
        |c, cx| tail(c, cx)?.integral_at(precision),
    )
}

/// Refine the finite panels and the tail together for either kind of endpoint.
fn integrate(
    initial: &Bounds,
    end: End<'_>,
    precision: usize,
    tolerance: &Decimal,
    max_steps: usize,
    mut panel: impl FnMut(&Bounds, Context) -> Result<Bounds, RealError>,
    mut tail: impl FnMut(&Decimal, Context) -> Result<Bounds, RealError>,
) -> Result<ImproperIntegral, RealError> {
    let cx = context(precision)?;
    if max_steps > 255 {
        return Err(RealError::Limit);
    }
    let goal = scalar(tolerance.clone())?;
    if goal < Decimal::ZERO || initial.is_singleton() {
        return Err(RealError::Domain);
    }
    let initial = checked(initial.clone())?;
    let (lo, hi) = initial.as_bounds();
    let side = match end {
        End::Infinite(side) => side,
        End::Open(e) if e < lo => RaySide::Left,
        End::Open(e) if e > hi => RaySide::Right,
        End::Open(_) => return Err(RealError::Domain),
    };
    let (anchor, cutoff) = match side {
        RaySide::Right => (lo.clone(), hi.clone()),
        RaySide::Left => (hi.clone(), lo.clone()),
    };
    let first = Panel::build(initial, cx, &mut panel)?;
    let finite = first.area.clone();
    let mut panels = vec![first];
    let remainder = tail(&cutoff, cx)?;
    let mut out = cx;
    let mut report = ImproperIntegral {
        bounds: finite.add_with(&remainder, &mut out)?,
        finite,
        tail: remainder,
        cutoff,
        splits: 0,
        extensions: 0,
        stop: ImproperStop::Budget,
    };
    loop {
        if report.bounds.width_with(&mut out)? <= goal {
            report.stop = ImproperStop::Target;
            break;
        }
        if report.splits + report.extensions == max_steps {
            break;
        }
        let Some(step) = select(&panels, &report, &end, &anchor, cx)? else {
            report.stop = ImproperStop::Stalled;
            break;
        };
        match report.advance(step, side, &mut panels, cx, &mut panel, &mut tail) {
            Ok(()) => {}
            Err(RealError::Unresolved) => {
                report.stop = ImproperStop::Unresolved;
                break;
            }
            Err(e) => return Err(e),
        }
        let combined = report.finite.add_with(&report.tail, &mut out)?;
        report.bounds = overlap(combined, &report.bounds)?;
    }
    Ok(report)
}

//! L-BFGS-B with a generalized Cauchy point and a truncated subspace solve.
use alloc::{collections::VecDeque, vec::Vec};

use super::{
    Context, ConversionError as Error, Decimal as D, Options, Pair, Sample, Step, Stop, axpy, dot,
    finite, negate, norm, sample, try_vec, update, validate, vec_from_array, vec_from_slice,
    vec_to_array,
};

mod barrier;
pub use barrier::{BarrierOptions, BarrierReport, BarrierSample, BarrierStop};

mod model;
use model::Model;

mod augmented;
pub use augmented::{AugmentedOptions, AugmentedReport, AugmentedSample, AugmentedStop};

/// A checked optimization calculation.
type Result<T> = core::result::Result<T, Error>;

/// Last accepted feasible point of [`Options::minimize_bounded`].
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct BoundedReport<const N: usize> {
    /// Coordinates, in input order.
    pub point: [D; N],
    /// Computed objective at this point.
    pub value: D,
    /// Full gradient supplied by the callback.
    pub gradient: [D; N],
    /// Gradient mapping x − project(x − g), computed by clipping each
    /// component against the distance to its downhill bound.
    pub projected_gradient: [D; N],
    /// Accepted steps.
    pub iterations: u32,
    /// Total calls, including the projected start and rejected trials.
    pub evaluations: u64,
    /// Stopping reason, using the projected gradient for stationarity.
    pub stop: Stop,
}

/// Exact finite coordinate limits. Endpoints can have more digits than
/// the working precision and must survive projection unchanged.
struct Bounds<'a, const N: usize> {
    /// Lower bounds.
    lower: &'a [D; N],
    /// Upper bounds.
    upper: &'a [D; N],
}

/// Rounded displacement between two feasible points.
fn difference(cx: &mut Context, new: &[D], old: &[D]) -> Result<Vec<D>> {
    let mut step = vec_from_slice(new)?;
    axpy(cx, &mut step, &-D::ONE, old)?;
    Ok(step)
}

/// Extract constraint values without an infallible reallocation.
fn strip_gradients<const N: usize>(rows: Vec<(D, [D; N])>) -> Result<Vec<D>> {
    let mut out = Vec::new();
    out.try_reserve_exact(rows.len())
        .map_err(|_| Error::Range)?;
    out.extend(rows.into_iter().map(|(v, _)| v));
    Ok(out)
}

/// Return a value clipped to the supplied exact bounds.
fn clip(x: D, lo: &D, hi: &D) -> D {
    if x < *lo {
        lo.clone()
    } else if x > *hi {
        hi.clone()
    } else {
        x
    }
}

impl<const N: usize> Bounds<'_, N> {
    /// Validate all endpoints and project the start before the first callback.
    fn start(&self, point: [D; N]) -> Result<Vec<D>> {
        let mut point = vec_from_array(point)?;
        for (x, (lo, hi)) in point.iter_mut().zip(self.lower.iter().zip(self.upper)) {
            validate(lo)?;
            validate(hi)?;
            if lo > hi {
                return Err(Error::Invalid);
            }
            *x = clip(x.clone(), lo, hi);
        }
        Ok(point)
    }

    /// Clip g into [x−upper,x−lower] without first rounding x−g.
    /// A nonzero inward distance must not become a false stationarity zero.
    fn projected(&self, cx: &mut Context, at: &Sample) -> Result<Vec<D>> {
        let mut result = vec_from_slice(&at.gradient)?;
        for ((g, x), (lo, hi)) in result
            .iter_mut()
            .zip(&at.point)
            .zip(self.lower.iter().zip(self.upper))
        {
            if g.is_zero() {
                continue;
            }
            let bound = if g.is_sign_negative() { hi } else { lo };
            if x == bound {
                *g = D::ZERO;
                continue;
            }
            let distance = finite(cx.sub(x, bound))?;
            if distance.is_zero() {
                return Err(Error::Range);
            }
            if distance.abs() < g.abs() {
                *g = distance;
            }
        }
        Ok(result)
    }

    /// Project a rounded step, leaving stationary coordinates intact.
    fn advance(&self, cx: &mut Context, point: &mut [D], d: &[D], t: &D) -> Result<()> {
        for ((x, v), (lo, hi)) in point
            .iter_mut()
            .zip(d)
            .zip(self.lower.iter().zip(self.upper))
        {
            if !v.is_zero() && !t.is_zero() {
                *x = clip(finite(cx.fma(t, v, x))?, lo, hi);
            }
        }
        Ok(())
    }

    /// First local model minimum along projection of x−tg. Remove tied
    /// bound hits together and test the right derivative at every kink.
    fn cauchy(&self, cx: &mut Context, at: &Sample, model: &Model<'_>) -> Result<Option<Vec<D>>> {
        let mut z = vec_from_slice(&at.point)?;
        let mut d = negate(&at.gradient)?;
        let mut hits = Vec::new();
        hits.try_reserve_exact(N).map_err(|_| Error::Range)?;
        for (i, ((x, v), (lo, hi))) in z
            .iter()
            .zip(&mut d)
            .zip(self.lower.iter().zip(self.upper))
            .enumerate()
        {
            let bound = if v.is_sign_negative() { lo } else { hi };
            if v.is_zero() || x == bound {
                *v = D::ZERO;
            } else {
                let gap = finite(cx.sub(bound, x))?;
                let t = finite(cx.div(&gap, v))?;
                if t <= D::ZERO {
                    return Err(Error::Range);
                }
                hits.push((t, i, bound));
            }
        }
        hits.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
        let mut elapsed = D::ZERO;
        while !norm(&d).is_zero() {
            let offset = difference(cx, &z, &at.point)?;
            let bd = model.apply(cx, &d)?;
            let initial = dot(cx, &at.gradient, &d)?;
            let correction = dot(cx, &offset, &bd)?;
            let slope = finite(cx.add(&initial, &correction))?;
            if slope >= D::ZERO {
                break;
            }
            let curvature = dot(cx, &d, &bd)?;
            if curvature <= D::ZERO {
                return Ok(None);
            }
            let minimum = finite(cx.div(&-slope, &curvature))?;
            let Some((time, _, _)) = hits.last() else {
                return Err(Error::Invalid);
            };
            let length = finite(cx.sub(time, &elapsed))?;
            if minimum < length {
                self.advance(cx, &mut z, &d, &minimum)?;
                break;
            }
            self.advance(cx, &mut z, &d, &length)?;
            elapsed = time.clone();
            while hits.last().is_some_and(|(time, _, _)| time == &elapsed) {
                let (_, i, bound) = hits.pop().ok_or(Error::Invalid)?;
                *z.get_mut(i).ok_or(Error::Invalid)? = bound.clone();
                *d.get_mut(i).ok_or(Error::Invalid)? = D::ZERO;
            }
        }
        Ok(Some(z))
    }

    /// Stay on the Cauchy face, truncating the subspace step at its
    /// first bound. Snap tied hits to the exact original endpoints.
    fn truncate(&self, cx: &mut Context, z: &[D], d: &[D]) -> Result<Vec<D>> {
        let mut scale = D::ONE;
        let mut hits = Vec::new();
        for (i, ((x, v), (lo, hi))) in z
            .iter()
            .zip(d)
            .zip(self.lower.iter().zip(self.upper))
            .enumerate()
        {
            if v.is_zero() {
                continue;
            }
            let bound = if v.is_sign_negative() { lo } else { hi };
            let gap = finite(cx.sub(bound, x))?;
            if gap.abs() > v.abs() {
                continue;
            }
            let t = finite(cx.div(&gap, v))?;
            if t <= D::ZERO {
                return Err(Error::Range);
            }
            if t <= scale {
                scale = t.clone();
                hits.try_reserve(1).map_err(|_| Error::Range)?;
                hits.push((t, i, bound));
            }
        }
        let mut trial = vec_from_slice(z)?;
        self.advance(cx, &mut trial, d, &scale)?;
        for (t, i, bound) in hits {
            if t == scale {
                *trial.get_mut(i).ok_or(Error::Invalid)? = bound.clone();
            }
        }
        Ok(trial)
    }

    /// Keep a free-coordinate refinement only if it improves the model
    /// and still gives descent for the original gradient.
    fn target(&self, cx: &mut Context, at: &Sample, model: &Model<'_>) -> Result<Option<Vec<D>>> {
        let Some(mut z) = self.cauchy(cx, at, model)? else {
            return Ok(None);
        };
        let s = difference(cx, &z, &at.point)?;
        if dot(cx, &at.gradient, &s)? >= D::ZERO {
            return Ok(None);
        }
        let mut free = try_vec(false, N)?;
        for ((is_free, x), (lo, hi)) in free
            .iter_mut()
            .zip(&z)
            .zip(self.lower.iter().zip(self.upper))
        {
            *is_free = x > lo && x < hi;
        }
        if free.contains(&true) {
            let step = model.subspace(cx, &at.gradient, &s, &free)?;
            let candidate = self.truncate(cx, &z, &step)?;
            if candidate != z {
                let delta = difference(cx, &candidate, &at.point)?;
                if dot(cx, &at.gradient, &delta)? < D::ZERO
                    && model.change(cx, &at.gradient, &delta)?
                        < model.change(cx, &at.gradient, &s)?
                {
                    z = candidate;
                }
            }
        }
        Ok(Some(z))
    }

    /// Backtrack on the feasible segment. Armijo compares against the
    /// rounded displacement used by the callback, including any clipping.
    fn search(
        &self,
        cx: &mut Context,
        at: &Sample,
        target: Vec<D>,
        trials: u32,
        evaluate: &mut impl FnMut(Vec<D>) -> Result<Option<Sample>>,
    ) -> Result<Step> {
        let step = difference(cx, &target, &at.point)?;
        let mut t = D::ONE;
        for i in 0..trials {
            let point = if i > 0 {
                let mut point = vec_from_slice(&at.point)?;
                self.advance(cx, &mut point, &step, &t)?;
                point
            } else {
                vec_from_slice(&target)?
            };
            if point == at.point {
                return Ok(Step::Reject(Stop::Resolution));
            }
            let actual = difference(cx, &point, &at.point)?;
            let slope = dot(cx, &at.gradient, &actual)?;
            if slope < D::ZERO
                && let Some(trial) = evaluate(point)?
                && trial.value < at.value
            {
                let delta = finite(cx.sub(&trial.value, &at.value))?;
                if delta <= finite(cx.mul(&slope, &D::new(1, 4)))? {
                    return Ok(Step::Accept(trial));
                }
            }
            t = finite(cx.mul(&t, &D::new(5, 1)))?;
        }
        Ok(Step::Reject(Stop::LineSearch))
    }
}

impl Options {
    /// Estimate a local minimum within a finite closed box by an L-BFGS-B
    /// variant. Equal bounds fix a coordinate. The initial point is projected
    /// before the first evaluation. All callbacks receive feasible coordinates
    /// and a fresh nearest-even context at the selected precision.
    ///
    /// The generalized Cauchy point determines a free face. Conjugate gradients
    /// run for at most one step per free coordinate, stopping on zero residual
    /// or nonpositive curvature. Truncate that correction at the first bound.
    /// Backtrack by halving with strict decrease and Armijo coefficient 0.0001.
    /// The stopping tolerance applies to the projected gradient, whose vanishing
    /// indicates computed first-order stationarity only.
    ///
    /// A nonfinite trial is rejected. Callback errors abort. A failed search
    /// retains the last accepted point. The callback count is at most
    /// 1 + max_iterations × max_line_search.
    ///
    /// ```
    /// use numkit::{Decimal as D, lbfgs::{Options, Stop}};
    /// let r = Options::default().minimize_bounded(
    ///     [D::from(2)], &[D::ZERO], &[D::ONE],
    ///     |_, [x]| Ok((x.clone(), [D::ONE])),
    /// )?;
    /// assert_eq!(r.stop, Stop::Zero);
    /// assert_eq!(r.point, [D::ZERO]);
    /// assert_eq!(r.gradient, [D::ONE]);
    /// assert_eq!(r.projected_gradient, [D::ZERO]);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Applies the input, arithmetic and evaluation limits of [`Self::minimize`]
    /// to this method and its bounds. Reversed bounds give [`Error::Invalid`].
    /// Unrepresentable bound distances or breakpoints give [`Error::Range`].
    pub fn minimize_bounded<const N: usize>(
        &self,
        start: [D; N],
        lower: &[D; N],
        upper: &[D; N],
        mut f: impl FnMut(&mut Context, &[D; N]) -> Result<(D, [D; N])>,
    ) -> Result<BoundedReport<N>> {
        let base = self.prepare(&start)?;
        let bounds = Bounds { lower, upper };
        let start = bounds.start(start)?;
        let mut evaluations = 0;
        let mut evaluate = |point| {
            evaluations += 1;
            sample(base, point, &mut f)
        };
        let mut cx = base;
        let mut current = evaluate(start)?.ok_or(Error::NonFinite)?;
        let mut projected = bounds.projected(&mut cx, &current)?;
        let mut history = VecDeque::new();
        let mut iterations = 0;
        let stop = loop {
            let magnitude = norm(&projected);
            if magnitude.is_zero() {
                break Stop::Zero;
            }
            if magnitude <= self.gradient_tolerance {
                break Stop::Tolerance;
            }
            if iterations == self.max_iterations {
                break Stop::Limit;
            }
            let target = loop {
                if let Some(model) = Model::new(&mut cx, &history)?
                    && let Some(target) = bounds.target(&mut cx, &current, &model)?
                {
                    break Some(target);
                }
                if history.is_empty() {
                    break None;
                }
                history.clear();
            };
            let Some(target) = target else {
                break Stop::Resolution;
            };
            let next = match bounds.search(
                &mut cx,
                &current,
                target,
                self.max_line_search,
                &mut evaluate,
            )? {
                Step::Accept(trial) => trial,
                Step::Reject(reason) => break reason,
            };
            iterations += 1;
            projected = bounds.projected(&mut cx, &next)?;
            if iterations < self.max_iterations && norm(&projected) > self.gradient_tolerance {
                update(&mut cx, &mut history, self.history, &current, &next)?;
            }
            current = next;
        };
        Ok(BoundedReport {
            point: vec_to_array(current.point)?,
            value: current.value,
            gradient: vec_to_array(current.gradient)?,
            projected_gradient: vec_to_array(projected)?,
            iterations,
            evaluations,
            stop,
        })
    }
}

//! Unconstrained local minimization with the classical Nelder–Mead simplex.
use alloc::vec::Vec;

use crate::{Context, ConversionError, Decimal, Rounding};

/// Reason a [simplex search](Decimal::nelder_mead) stopped.
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub enum SimplexStop {
    /// Every vertex is close to the best in both coordinates and objective.
    Tolerance,
    /// A full shrink moved no vertex at the working precision.
    Resolution,
    /// The budget of objective calls was consumed.
    Limit,
}

/// Lowest observed objective in a [simplex search](Decimal::nelder_mead).
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct NelderMeadMinimum {
    /// Coordinates of the first sample with the smallest observed value.
    pub estimate: Vec<Decimal>,
    /// Objective at the estimate, without reevaluation.
    pub value: Decimal,
    /// Number of callback calls, including initialization and partial steps.
    pub evaluations: u32,
    /// Stopping criterion.
    pub stop: SimplexStop,
}

/// A trial point with its cached finite objective value.
#[derive(Clone)]
struct Vertex {
    /// Coordinates in callback order.
    x: Vec<Decimal>,
    /// Cached value.
    y: Decimal,
}

/// Track the best trial independently of the current simplex. The budget
/// may expire after a successful reflection but before the expansion.
struct Search<F> {
    /// Unmodified nearest-even context for fresh callback invocations.
    base: Context,
    /// User objective.
    f: F,
    /// Best sample, retaining the first on ties.
    best: Vertex,
    /// Maximum number of objective calls.
    limit: u32,
    /// Number of completed calls.
    calls: u32,
}

/// Reject nonfinite intermediate coordinates separately from callback errors.
fn coordinate(x: Decimal) -> Result<Decimal, ConversionError> {
    x.is_finite().then_some(x).ok_or(ConversionError::Range)
}

/// Weighted combination with one final rounding per coordinate. The weights
/// sum to one and can include a negative component for extrapolation.
fn line(
    mut cx: Context,
    a: &[Decimal],
    b: &[Decimal],
    wa: Decimal,
    wb: Decimal,
) -> Result<Vec<Decimal>, ConversionError> {
    a.iter()
        .zip(b)
        .map(|(x, y)| coordinate(cx.mul_add_mul(x, &wa, y, &wb)))
        .collect()
}

/// Use exact column sums and a single rounding for each centroid coordinate.
fn centroid(mut cx: Context, vertices: &[Vertex]) -> Result<Vec<Decimal>, ConversionError> {
    let mut column = Vec::with_capacity(vertices.len());
    (0..vertices.len())
        .map(|j| {
            column.clear();
            for v in vertices {
                column.push(v.x.get(j).ok_or(ConversionError::Invalid)?.clone());
            }
            coordinate(cx.mean(&column)?)
        })
        .collect()
}

/// Compare an upward-rounded absolute difference with the tolerance.
fn close(cx: &mut Context, x: &Decimal, y: &Decimal, tol: &Decimal) -> bool {
    if x < y {
        cx.sub(y, x) <= *tol
    } else {
        cx.sub(x, y) <= *tol
    }
}

/// Evaluate the objective in a new context and require a finite result.
fn evaluate(
    mut cx: Context,
    x: Vec<Decimal>,
    f: &mut impl FnMut(&mut Context, &[Decimal]) -> Result<Decimal, ConversionError>,
) -> Result<Vertex, ConversionError> {
    let y = f(&mut cx, &x)?;
    if !y.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    Ok(Vertex { x, y })
}

impl<F: FnMut(&mut Context, &[Decimal]) -> Result<Decimal, ConversionError>> Search<F> {
    /// Take one sample after checking the remaining budget.
    fn sample(&mut self, x: Vec<Decimal>) -> Result<Vertex, ConversionError> {
        debug_assert!(self.calls < self.limit);
        let v = evaluate(self.base, x, &mut self.f)?;
        self.calls += 1;
        if v.y < self.best.y {
            self.best = v.clone();
        }
        Ok(v)
    }

    /// Move every other vertex halfway toward the best. A partially
    /// completed shrink still contributes to the best observed result.
    fn shrink(&mut self, vertices: &mut [Vertex]) -> Result<Option<SimplexStop>, ConversionError> {
        let (first, rest) = vertices.split_first_mut().ok_or(ConversionError::Invalid)?;
        let half = Decimal::new(5, 1);
        let mut moved = false;
        for old in rest {
            if self.calls == self.limit {
                return Ok(Some(SimplexStop::Limit));
            }
            let x = line(self.base, &first.x, &old.x, half.clone(), half.clone())?;
            if x != old.x {
                moved = true;
                let v = self.sample(x)?;
                *old = v;
            }
        }
        Ok((!moved).then_some(SimplexStop::Resolution))
    }

    /// Reflect the worst point through the centroid, then expand or
    /// contract as needed. Classical coefficients are 1, 2, 1/2 and 1/2.
    fn run(
        &mut self,
        vertices: &mut [Vertex],
        xtol: &Decimal,
        ftol: &Decimal,
    ) -> Result<SimplexStop, ConversionError> {
        let mut up = self.base.with_rounding(Rounding::Ceiling);
        loop {
            vertices.sort_by(|a, b| a.y.partial_cmp(&b.y).unwrap_or(core::cmp::Ordering::Equal));
            let (worst, rest) = vertices.split_last_mut().ok_or(ConversionError::Invalid)?;
            let low = rest.first().ok_or(ConversionError::Invalid)?;
            let second = rest.last().ok_or(ConversionError::Invalid)?;
            if close(&mut up, &low.y, &worst.y, ftol)
                && rest.iter().chain(core::iter::once(&*worst)).all(|v| {
                    v.x.iter()
                        .zip(&low.x)
                        .all(|(a, b)| close(&mut up, a, b, xtol))
                })
            {
                return Ok(SimplexStop::Tolerance);
            }
            if self.calls == self.limit {
                return Ok(SimplexStop::Limit);
            }
            let center = centroid(self.base, rest)?;
            let trial = line(
                self.base,
                &center,
                &worst.x,
                Decimal::from(2),
                Decimal::from(-1),
            )?;
            let reflected = self.sample(trial)?;
            if reflected.y < low.y {
                if self.calls == self.limit {
                    return Ok(SimplexStop::Limit);
                }
                let trial = line(
                    self.base,
                    &center,
                    &worst.x,
                    Decimal::from(3),
                    Decimal::from(-2),
                )?;
                let expanded = self.sample(trial)?;
                *worst = if expanded.y < reflected.y {
                    expanded
                } else {
                    reflected
                };
            } else if reflected.y < second.y {
                *worst = reflected;
            } else {
                if self.calls == self.limit {
                    return Ok(SimplexStop::Limit);
                }
                let outside = reflected.y < worst.y;
                let (a, b) = if outside {
                    (Decimal::new(15, 1), Decimal::new(-5, 1))
                } else {
                    (Decimal::new(5, 1), Decimal::new(5, 1))
                };
                let trial = line(self.base, &center, &worst.x, a, b)?;
                let contracted = self.sample(trial)?;
                let accept = if outside {
                    contracted.y <= reflected.y
                } else {
                    contracted.y < worst.y
                };
                if accept {
                    *worst = contracted;
                } else if let Some(stop) = self.shrink(vertices)? {
                    return Ok(stop);
                }
            }
        }
    }
}

impl Decimal {
    /// Minimize an unconstrained objective using Nelder–Mead reflection,
    /// expansion, contraction and shrink steps.
    ///
    /// Start with the supplied point, followed by one vertex for each
    /// coordinate displaced by the corresponding signed step. The displaced
    /// coordinate and subsequent trials use nearest-even rounding. Each
    /// objective call receives a fresh context at the requested significant
    /// precision. The budget includes all initial vertices.
    ///
    /// Stop when the absolute distance from every vertex to the best is
    /// within `x_tolerance` in each coordinate and within `f_tolerance` in
    /// objective value, or on exhaustion of precision or budget. The first
    /// observed minimum wins ties, even during a partially completed step.
    /// Simplex contraction alone cannot certify a local or global minimum.
    /// Storage for the simplex grows quadratically with the dimension.
    ///
    /// ```
    /// use numkit::{Decimal, SimplexStop};
    /// let start = [Decimal::from(1), Decimal::from(2)];
    /// let steps = [Decimal::from(-1), Decimal::from(-1)];
    /// let tol = Decimal::new(1, 10);
    /// let best = Decimal::nelder_mead(&start, &steps, 34, &tol, &tol, 500,
    ///     |cx, x| Ok(cx.mul_add_mul(&x[0], &x[0], &x[1], &x[1])))?;
    /// assert_eq!(best.stop, SimplexStop::Tolerance);
    /// assert!(best.value < tol);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects empty or mismatched vectors, a step that fails to move its
    /// coordinate, negative tolerances or a budget below dimension plus one
    /// with [`ConversionError::Invalid`]. Nonfinite inputs and function
    /// values give [`ConversionError::NonFinite`]. Invalid precision or
    /// arithmetic overflow gives [`ConversionError::Range`]. Propagates
    /// objective and centroid errors.
    pub fn nelder_mead(
        start: &[Self],
        steps: &[Self],
        precision: usize,
        x_tolerance: &Self,
        f_tolerance: &Self,
        max_evaluations: u32,
        mut f: impl FnMut(&mut Context, &[Self]) -> Result<Self, ConversionError>,
    ) -> Result<NelderMeadMinimum, ConversionError> {
        let base = Context::new(precision).map_err(|_| ConversionError::Range)?;
        if start.is_empty()
            || start.len() != steps.len()
            || start.len() as u64 >= u64::from(max_evaluations)
        {
            return Err(ConversionError::Invalid);
        }
        if !start
            .iter()
            .chain(steps)
            .chain([x_tolerance, f_tolerance])
            .all(Self::is_finite)
        {
            return Err(ConversionError::NonFinite);
        }
        if *x_tolerance < Self::ZERO || *f_tolerance < Self::ZERO {
            return Err(ConversionError::Invalid);
        }
        let mut cx = base;
        let offsets = start
            .iter()
            .zip(steps)
            .map(|(x, d)| {
                let z = coordinate(cx.add(x, d))?;
                if d.is_zero() || z == *x || (z < *x) != d.is_sign_negative() {
                    return Err(ConversionError::Invalid);
                }
                Ok(z)
            })
            .collect::<Result<Vec<_>, _>>()?;
        let first = evaluate(base, start.to_vec(), &mut f)?;
        let mut search = Search {
            base,
            f,
            best: first.clone(),
            limit: max_evaluations,
            calls: 1,
        };
        let mut vertices = Vec::with_capacity(start.len() + 1);
        vertices.push(first);
        for (j, offset) in offsets.into_iter().enumerate() {
            let mut x = start.to_vec();
            *x.get_mut(j).ok_or(ConversionError::Invalid)? = offset;
            vertices.push(search.sample(x)?);
        }
        let stop = search.run(&mut vertices, x_tolerance, f_tolerance)?;
        Ok(NelderMeadMinimum {
            estimate: search.best.x,
            value: search.best.y,
            evaluations: search.calls,
            stop,
        })
    }
}

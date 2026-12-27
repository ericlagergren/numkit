//! Embedded Gauss 7 / Kronrod 15 quadrature on a finite interval.

use alloc::{collections::BTreeMap, vec::Vec};

use crate::{Context, ConversionError, Decimal, DecimalDot, DecimalSum, Finite, Rounding, Status};

/// Reason for stopping [`Decimal::gauss_kronrod`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum KronrodStop {
    /// Equal bounds give zero without any evaluations.
    ZeroWidth,
    /// Both error indicators met the tolerance. This is a heuristic test.
    Converged,
    /// Insufficient evaluations for a full initial panel or both children.
    EvaluationLimit,
    /// The specified bisection budget was exhausted.
    SplitLimit,
    /// The nodes could no longer be separated, or estimated arithmetic
    /// noise exceeded the tolerance after the panel differences stabilized.
    Resolution,
}

/// The last complete partition, with no partial child contributions.
/// Estimates are absent until a first panel is available.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct KronrodReport {
    /// Sum of Kronrod panel estimates rounded to the requested precision.
    pub estimate: Option<Decimal>,
    /// Sum of absolute differences between the two rules on each panel.
    pub discrepancy: Option<Decimal>,
    /// Weighted absolute sample sum times ten to the power 1 − precision.
    pub roundoff: Option<Decimal>,
    /// Number of completed bisections.
    pub splits: u32,
    /// Total number of callback invocations.
    pub evaluations: u32,
    /// Inspect this before using the estimate.
    pub stop: KronrodStop,
}

/// One node on [-1, 1]. A zero Gauss weight marks a Kronrod-only node.
struct Node {
    /// Signed displacement in half-widths.
    offset: Decimal,
    /// Seven-point Gauss weight.
    gauss: Decimal,
    /// Fifteen-point Kronrod weight.
    kronrod: Decimal,
}

/// Parse the 90-digit table produced by tools/kronrod.py once per integral.
fn nodes() -> Result<Vec<Node>, ConversionError> {
    include_str!("kronrod.txt")
        .lines()
        .map(|line| {
            let mut parts = line.split_ascii_whitespace();
            let mut number = || {
                parts
                    .next()
                    .ok_or(ConversionError::Invalid)?
                    .parse()
                    .map_err(|_| ConversionError::Invalid)
            };
            Ok(Node {
                offset: number()?,
                gauss: number()?,
                kronrod: number()?,
            })
        })
        .collect()
}

/// Prevent range errors from silently producing zero estimates.
fn check(cx: &Context) -> Result<(), ConversionError> {
    if cx.status().intersects(
        Status::INVALID_OPERATION
            | Status::UNDERFLOW
            | Status::OVERFLOW
            | Status::INSUFFICIENT_STORAGE
            | Status::DIVISION_BY_ZERO,
    ) {
        return Err(ConversionError::Range);
    }
    Ok(())
}

/// Checked geometry prepared before invoking the callback on either child.
struct Grid {
    /// Lower endpoint.
    lo: Decimal,
    /// Midpoint and future bisection point.
    mid: Decimal,
    /// Upper endpoint.
    hi: Decimal,
    /// Positive factor scaling both rules.
    half: Decimal,
    /// Strictly ordered interior points.
    points: Vec<Decimal>,
}

/// Completed local estimate.
struct Panel {
    /// Lower endpoint.
    lo: Decimal,
    /// Midpoint.
    mid: Decimal,
    /// Upper endpoint.
    hi: Decimal,
    /// Signed Kronrod estimate for increasing limits.
    area: Decimal,
    /// Absolute difference between the two rules.
    error: Decimal,
    /// Kronrod estimate for the absolute integrand.
    norm: Decimal,
}

/// Precision policy and common reference nodes.
struct Rule {
    /// Fresh context for each callback and final rounding.
    base: Context,
    /// Precision for panel arithmetic.
    work: Context,
    /// Weights and offsets from the reference interval.
    nodes: Vec<Node>,
}

impl Rule {
    /// Reserve extra coordinate digits for small panels far from zero.
    /// In particular, subtracting the upper endpoint from a node can
    /// recover its small distance near a right-endpoint singularity.
    fn grid(&self, lo: Decimal, hi: Decimal) -> Result<Option<Grid>, ConversionError> {
        let mut work = self.work;
        let half = Decimal::new(5, 1);
        let width = work.sub(&hi, &lo);
        let scale = work.mul(&width, &half);
        check(&work)?;
        if scale <= Decimal::ZERO {
            return Ok(None);
        }
        let mut extra = 0;
        for x in [&lo, &hi] {
            if !x.is_zero() {
                extra = extra.max(x.adjusted() - width.adjusted());
            }
        }
        if extra > 512 {
            return Ok(None);
        }
        let mut cx =
            Context::new(work.precision() + extra as usize).map_err(|_| ConversionError::Range)?;
        let mid = cx.mul_add_mul(&lo, &half, &hi, &half);
        let mut points = Vec::with_capacity(self.nodes.len());
        for node in &self.nodes {
            let x = cx.fma(&scale, &node.offset, &mid);
            check(&cx)?;
            if !(points.last().unwrap_or(&lo) < &x && x < hi) {
                return Ok(None);
            }
            points.push(x);
        }
        Ok(Some(Grid {
            lo,
            mid,
            hi,
            half: scale,
            points,
        }))
    }

    /// All seven Gauss nodes reuse the matching Kronrod sample. Accumulate
    /// the products before rounding the weighted sums at working precision.
    fn sample(
        &self,
        grid: Grid,
        f: &mut impl FnMut(&mut Context, &Decimal) -> Result<Decimal, ConversionError>,
    ) -> Result<Panel, ConversionError> {
        let mut gauss = DecimalDot::new();
        let mut kronrod = DecimalDot::new();
        let mut absolute = DecimalDot::new();
        for (x, node) in grid.points.iter().zip(&self.nodes) {
            let mut cx = self.base;
            let y = f(&mut cx, x)?;
            if !y.is_finite() {
                return Err(ConversionError::NonFinite);
            }
            if !node.gauss.is_zero() {
                gauss.add_product(&node.gauss, &y)?;
            }
            kronrod.add_product(&node.kronrod, &y)?;
            absolute.add_product(&node.kronrod, &y.abs())?;
        }
        let mut cx = self.work;
        let k = kronrod.finish_round(&mut cx);
        let g = gauss.finish_round(&mut cx);
        let size = absolute.finish_round(&mut cx);
        let area = cx.mul(&grid.half, &k);
        let difference = cx.sub(&k, &g);
        let error = cx.mul(&grid.half, &difference).abs();
        let norm = cx.mul(&grid.half, &size);
        check(&cx)?;
        Ok(Panel {
            lo: grid.lo,
            mid: grid.mid,
            hi: grid.hi,
            area,
            error,
            norm,
        })
    }
}

/// Exact sums of the computed panel contributions. Removing a parent
/// subtracts precisely what was previously added.
#[derive(Default)]
struct Partition {
    /// Largest discrepancy first. Distinct left endpoints break ties.
    queue: BTreeMap<(Finite<Decimal>, Finite<Decimal>), Panel>,
    /// Signed integral.
    area: DecimalSum,
    /// Sum of local discrepancies.
    error: DecimalSum,
    /// Integrated absolute sample values.
    norm: DecimalSum,
}

impl Partition {
    /// Add the panel to all totals and the refinement queue.
    fn insert(&mut self, p: Panel) -> Result<(), ConversionError> {
        self.area.push(&p.area)?;
        self.error.push(&p.error)?;
        self.norm.push(&p.norm)?;
        let key = (Finite::new(p.error.clone())?, Finite::new(p.lo.clone())?);
        self.queue.insert(key, p);
        Ok(())
    }

    /// Pop the largest discrepancy and remove its contributions.
    fn pop(&mut self) -> Result<Panel, ConversionError> {
        let (_, p) = self.queue.pop_last().ok_or(ConversionError::Invalid)?;
        self.area.push(&-&p.area)?;
        self.error.push(&-&p.error)?;
        self.norm.push(&-&p.norm)?;
        Ok(p)
    }
}

impl Decimal {
    /// Estimate a definite integral by adaptive Gauss–Kronrod quadrature.
    /// Reversing the bounds negates the estimate. Equal limits give zero.
    /// All nodes are strictly interior. Each callback receives a fresh
    /// nearest-even context at `precision` significant digits. A node can
    /// contain extra digits. For a singular endpoint subtract it directly
    /// from the supplied node. Check relevant flags inside the callback.
    ///
    /// The initial panel costs 15 evaluations. Each bisection costs 30,
    /// replacing the panel with largest absolute rule difference. Stop
    /// when both the sum of these differences and the estimated arithmetic
    /// noise meet the absolute tolerance, or on a work or resolution limit.
    /// Neither indicator is a bound. Narrow features and oscillatory
    /// cancellation can fool both rules. See [`crate::Interval::integrate_range`]
    /// for certified integration given valid range enclosures.
    ///
    /// ```
    /// use numkit::{Decimal, KronrodStop};
    /// let result = Decimal::gauss_kronrod(
    ///     Decimal::ZERO, Decimal::ONE, 20, &Decimal::new(1, 12), 100, 3015,
    ///     |cx, x| Ok(cx.mul(x, x)),
    /// )?;
    /// assert_eq!(result.stop, KronrodStop::Converged);
    /// assert_eq!(result.evaluations, 15);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects nonfinite bounds, tolerances and samples, nonpositive
    /// tolerances, precision outside 1..=64 and more than 16,383 permitted
    /// splits. Arithmetic and storage limits can return
    /// [`ConversionError::Range`]. Callback errors propagate.
    pub fn gauss_kronrod(
        lower: Self,
        upper: Self,
        precision: usize,
        tolerance: &Self,
        max_splits: u32,
        max_evaluations: u32,
        mut f: impl FnMut(&mut Context, &Self) -> Result<Self, ConversionError>,
    ) -> Result<KronrodReport, ConversionError> {
        if !lower.is_finite() || !upper.is_finite() || !tolerance.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if *tolerance <= Self::ZERO {
            return Err(ConversionError::Invalid);
        }
        if !(1..=64).contains(&precision) || max_splits > 16_383 {
            return Err(ConversionError::Range);
        }
        let mut result = KronrodReport {
            estimate: None,
            discrepancy: None,
            roundoff: None,
            splits: 0,
            evaluations: 0,
            stop: KronrodStop::EvaluationLimit,
        };
        if lower == upper {
            result.estimate = Some(Self::ZERO);
            result.discrepancy = Some(Self::ZERO);
            result.roundoff = Some(Self::ZERO);
            result.stop = KronrodStop::ZeroWidth;
            return Ok(result);
        }
        if max_evaluations < 15 {
            return Ok(result);
        }
        let reversed = lower > upper;
        let (a, b) = if reversed {
            (upper, lower)
        } else {
            (lower, upper)
        };
        let rule = Rule {
            base: Context::new(precision).map_err(|_| ConversionError::Range)?,
            work: Context::new(precision + 12).map_err(|_| ConversionError::Range)?,
            nodes: nodes()?,
        };
        let Some(first) = rule.grid(a, b)? else {
            result.stop = KronrodStop::Resolution;
            return Ok(result);
        };
        let mut panels = Partition::default();
        panels.insert(rule.sample(first, &mut f)?)?;
        result.evaluations = 15;
        let epsilon = Self::new(1, precision as i32 - 1);
        result.stop = loop {
            let mut cx = rule.base;
            let mut up = rule.work.with_rounding(Rounding::Ceiling);
            let area = panels.area.finish_round(&mut cx);
            let error = panels.error.finish_round(&mut up);
            let norm = panels.norm.finish_round(&mut up);
            let noise = up.mul(&norm, &epsilon);
            check(&cx)?;
            check(&up)?;
            result.estimate = Some(if reversed { -area } else { area });
            let stable = error <= *tolerance;
            let resolved = noise <= *tolerance;
            result.discrepancy = Some(error);
            result.roundoff = Some(noise);
            if stable {
                break if resolved {
                    KronrodStop::Converged
                } else {
                    KronrodStop::Resolution
                };
            }
            if result.splits == max_splits {
                break KronrodStop::SplitLimit;
            }
            if max_evaluations - result.evaluations < 30 {
                break KronrodStop::EvaluationLimit;
            }
            let p = panels.pop()?;
            let (Some(left), Some(right)) =
                (rule.grid(p.lo, p.mid.clone())?, rule.grid(p.mid, p.hi)?)
            else {
                break KronrodStop::Resolution;
            };
            panels.insert(rule.sample(left, &mut f)?)?;
            panels.insert(rule.sample(right, &mut f)?)?;
            result.splits += 1;
            result.evaluations += 30;
        };
        Ok(result)
    }
}

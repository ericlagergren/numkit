//! Embedded Gauss 7 / Kronrod 15 quadrature on a finite interval.

use alloc::{collections::BTreeMap, vec::Vec};

use crate::{
    Context, ConversionError, Decimal, DecimalDot, DecimalSum, Finite, Rounding, Small, Status,
};

/// Working digits beyond the requested output precision.
const GUARD: usize = 24;

/// Largest output precision served directly from the 90-digit checked-in table.
const TABLE_PRECISION: usize = 64;

/// Number of nodes in the 15-point Kronrod rule.
const NODE_COUNT: usize = 15;

/// Number of non-negative nodes (zero plus the seven positive nodes).
const HALF_NODES: usize = 8;

/// Maximum Newton updates at full working precision after precision doubling.
const NEWTON_LIMIT: u32 = 16;

/// Common numerator factor 512 × D for the closed-form Kronrod weight formulas,
/// where D = 4,854,324,041 clears denominators of the monic Stieltjes polynomial E₈.
const KRONROD_NUMERATOR: i64 = 2_485_413_908_992;

/// Denominator constant (2n + 1) × 16 lc(P₇) = 15 × 429 for n = 7.
const KRONROD_DENOMINATOR: i64 = 6_435;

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
fn table_nodes() -> Result<Vec<Node>, ConversionError> {
    let mut result = Vec::new();
    result
        .try_reserve_exact(NODE_COUNT)
        .map_err(|_| ConversionError::Range)?;
    for line in include_str!("kronrod.txt").lines() {
        let mut parts = line.split_ascii_whitespace();
        let mut number = || {
            parts
                .next()
                .ok_or(ConversionError::Invalid)?
                .parse()
                .map_err(|_| ConversionError::Invalid)
        };
        result.push(Node {
            offset: number()?,
            gauss: number()?,
            kronrod: number()?,
        });
    }
    if result.len() != NODE_COUNT {
        return Err(ConversionError::Invalid);
    }
    Ok(result)
}

/// Evaluate 16 P₇(x) and 16 P′₇(x) by Horner’s rule in x².
fn legendre_7(cx: &mut Context, x: &Decimal) -> Result<(Decimal, Decimal), ConversionError> {
    let u = cx.mul(x, x);
    let q = cx.fma(&Decimal::from(429_i64), &u, &Decimal::from(-693_i64));
    let q = cx.fma(&q, &u, &Decimal::from(315_i64));
    let q = cx.fma(&q, &u, &Decimal::from(-35_i64));
    let value = cx.mul(x, &q);

    let d = cx.fma(&Decimal::from(3_003_i64), &u, &Decimal::from(-3_465_i64));
    let d = cx.fma(&d, &u, &Decimal::from(945_i64));
    let derivative = cx.fma(&d, &u, &Decimal::from(-35_i64));
    check(cx)?;
    Ok((value, derivative))
}

/// Evaluate D E₈(x) and D E′₈(x), where D = 4,854,324,041 clears denominators
/// of the monic even degree-eight Stieltjes polynomial E₈ satisfying
/// ∫₋₁¹ P₇(x) E₈(x) xᵏ dx = 0 for k < 8.
fn stieltjes_8(cx: &mut Context, x: &Decimal) -> Result<(Decimal, Decimal), ConversionError> {
    let u = cx.mul(x, x);
    let v = cx.fma(
        &Decimal::from(4_854_324_041_i64),
        &u,
        &Decimal::from(-10_279_745_028_i64),
    );
    let v = cx.fma(&v, &u, &Decimal::from(6_890_293_494_i64));
    let v = cx.fma(&v, &u, &Decimal::from(-1_504_729_092_i64));
    let value = cx.fma(&v, &u, &Decimal::from(52_932_681_i64));

    let d = cx.fma(
        &Decimal::from(38_834_592_328_i64),
        &u,
        &Decimal::from(-61_678_470_168_i64),
    );
    let d = cx.fma(&d, &u, &Decimal::from(27_561_173_976_i64));
    let d = cx.fma(&d, &u, &Decimal::from(-3_009_458_184_i64));
    let derivative = cx.mul(x, &d);
    check(cx)?;
    Ok((value, derivative))
}

/// Build an ascending schedule of Newton working precisions ending at `target`,
/// starting from the 90-digit seeds in `kronrod.txt`.
fn precision_schedule(target: usize) -> ([usize; 64], usize) {
    let mut steps = [0_usize; 64];
    let mut count = 0_usize;
    let mut current = target;
    while current > 84 && count < steps.len() {
        if let Some(slot) = steps.get_mut(count) {
            *slot = current;
        }
        count += 1;
        current = current / 2 + 12;
    }
    if count == 0 {
        if let Some(first) = steps.first_mut() {
            *first = target;
        }
        count = 1;
    }
    if let Some(slice) = steps.get_mut(..count) {
        slice.reverse();
    }
    (steps, count)
}

/// Refine a positive root of 16 P₇ (when `gauss` is true) or D E₈ from its
/// 90-digit seed to `work` precision using precision-doubling Newton updates.
fn refine_root(
    mut x: Decimal,
    gauss: bool,
    work: Context,
    tolerance: &Decimal,
) -> Result<Decimal, ConversionError> {
    let eval = |cx: &mut Context, point: &Decimal| {
        if gauss {
            legendre_7(cx, point)
        } else {
            stieltjes_8(cx, point)
        }
    };
    let (schedule, count) = precision_schedule(work.precision());
    if let Some(coarse) = schedule.get(..count.saturating_sub(1)) {
        for &digits in coarse {
            let mut cx = Context::new(digits).map_err(|_| ConversionError::Range)?;
            let (value, derivative) = eval(&mut cx, &x)?;
            if derivative.is_zero() {
                return Err(ConversionError::Range);
            }
            let step = cx.div(&value, &derivative);
            x = cx.sub(&x, &step);
            check(&cx)?;
            if !(Decimal::ZERO < x && x < Decimal::ONE) {
                return Err(ConversionError::Range);
            }
        }
    }
    let mut cx = work;
    for _ in 0..NEWTON_LIMIT {
        let (value, derivative) = eval(&mut cx, &x)?;
        if derivative.is_zero() {
            return Err(ConversionError::Range);
        }
        let step = cx.div(&value, &derivative);
        let next = cx.sub(&x, &step);
        check(&cx)?;
        if !(Decimal::ZERO < next && next < Decimal::ONE) {
            return Err(ConversionError::Range);
        }
        if step.abs() <= *tolerance {
            return Ok(next);
        }
        if x == next {
            break;
        }
        x = next;
    }
    Err(ConversionError::Range)
}

/// Build the 15-node Gauss 7 / Kronrod 15 rule for `precision` significant
/// digits at working context `work`. Uses the checked-in 90-digit table
/// through 64 digits and refines the seven positive roots dynamically above
/// that threshold.
fn nodes(precision: usize, work: Context) -> Result<Vec<Node>, ConversionError> {
    if precision <= TABLE_PRECISION {
        return table_nodes();
    }
    if !crate::coeff::fits(work.precision() as u64) {
        return Err(ConversionError::Range);
    }
    let tolerance = Decimal::raw(false, Small(1), -(precision as i64) - 18);
    let mut non_negative = Vec::new();
    non_negative
        .try_reserve_exact(HALF_NODES)
        .map_err(|_| ConversionError::Range)?;
    let mut cx = work;
    let mut previous = Decimal::ZERO;
    for (index, line) in include_str!("kronrod.txt").lines().skip(7).enumerate() {
        let mut parts = line.split_ascii_whitespace();
        let seed: Decimal = parts
            .next()
            .ok_or(ConversionError::Invalid)?
            .parse()
            .map_err(|_| ConversionError::Invalid)?;
        let gauss_seed: Decimal = parts
            .next()
            .ok_or(ConversionError::Invalid)?
            .parse()
            .map_err(|_| ConversionError::Invalid)?;
        let is_gauss = !gauss_seed.is_zero();
        let x = if index == 0 {
            if !seed.is_zero() || !is_gauss {
                return Err(ConversionError::Invalid);
            }
            Decimal::ZERO
        } else {
            let root = refine_root(seed, is_gauss, work, &tolerance)?;
            if !(previous < root && root < Decimal::ONE) {
                return Err(ConversionError::Range);
            }
            previous = root.clone();
            root
        };
        let (p_val, dp) = legendre_7(&mut cx, &x)?;
        let (e_val, de) = stieltjes_8(&mut cx, &x)?;
        let (gauss, kronrod) = if is_gauss {
            let factor = cx.fma(&-&x, &x, &Decimal::ONE);
            let dp_sq = cx.mul(&dp, &dp);
            let g_denom = cx.mul(&factor, &dp_sq);
            let g = cx.div(&Decimal::from(512_i64), &g_denom);
            let k_base = cx.mul(&dp, &e_val);
            let k_denom = cx.mul(&Decimal::from(KRONROD_DENOMINATOR), &k_base);
            let shift = cx.div(&Decimal::from(KRONROD_NUMERATOR), &k_denom);
            let k = cx.add(&g, &shift);
            (g, k)
        } else {
            let k_base = cx.mul(&p_val, &de);
            let k_denom = cx.mul(&Decimal::from(KRONROD_DENOMINATOR), &k_base);
            let k = cx.div(&Decimal::from(KRONROD_NUMERATOR), &k_denom);
            (Decimal::ZERO, k)
        };
        check(&cx)?;
        if kronrod <= Decimal::ZERO || (is_gauss && gauss <= Decimal::ZERO) {
            return Err(ConversionError::Range);
        }
        non_negative.push(Node {
            offset: x,
            gauss,
            kronrod,
        });
    }
    if non_negative.len() != HALF_NODES {
        return Err(ConversionError::Invalid);
    }
    let mut all = Vec::new();
    all.try_reserve_exact(NODE_COUNT)
        .map_err(|_| ConversionError::Range)?;
    for node in non_negative.iter().skip(1).rev() {
        all.push(Node {
            offset: -&node.offset,
            gauss: node.gauss.clone(),
            kronrod: node.kronrod.clone(),
        });
    }
    all.extend(non_negative);
    let mut gauss_sum = Decimal::ZERO;
    let mut kronrod_sum = Decimal::ZERO;
    for node in &all {
        gauss_sum = cx.add(&gauss_sum, &node.gauss);
        kronrod_sum = cx.add(&kronrod_sum, &node.kronrod);
    }
    let two = Decimal::from(2_i64);
    let gauss_err = cx.sub(&gauss_sum, &two).abs();
    let kronrod_err = cx.sub(&kronrod_sum, &two).abs();
    check(&cx)?;
    let sum_tol = Decimal::raw(false, Small(1), -(precision as i64) - 6);
    if gauss_err > sum_tol || kronrod_err > sum_tol {
        return Err(ConversionError::Range);
    }
    Ok(all)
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
        // Scale before combining endpoints. The full span can overflow
        // even when the half-width and every mapped node fit.
        let scale = work.mul_sub_mul(&hi, &half, &lo, &half);
        check(&work)?;
        if scale <= Decimal::ZERO {
            return Ok(None);
        }
        let extra = [&lo, &hi]
            .into_iter()
            .filter(|x| !x.is_zero())
            .map(|x| x.adjusted().saturating_sub(scale.adjusted()))
            .max()
            .unwrap_or(0)
            .max(0);
        let Some(digits) = usize::try_from(extra)
            .ok()
            .and_then(|digits| work.precision().checked_add(digits))
        else {
            return Ok(None);
        };
        let Ok(mut cx) = Context::new(digits) else {
            return Ok(None);
        };
        if !crate::coeff::fits(digits as u64) {
            return Err(ConversionError::Range);
        }
        let mid = cx.mul_add_mul(&lo, &half, &hi, &half);
        check(&cx)?;
        if !(lo < mid && mid < hi) {
            return Ok(None);
        }
        let mut points = Vec::new();
        points
            .try_reserve_exact(self.nodes.len())
            .map_err(|_| ConversionError::Range)?;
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
        let mut absolute = None;
        for (x, node) in grid.points.iter().zip(&self.nodes) {
            let mut cx = self.base;
            let y = f(&mut cx, x)?;
            if !y.is_finite() {
                return Err(ConversionError::NonFinite);
            }
            if !node.gauss.is_zero() {
                gauss.add_product(&node.gauss, &y)?;
            }
            // Kronrod weights are positive. The signed and absolute sums
            // agree until the first negative sample, including signed zero.
            if y.is_sign_negative() && absolute.is_none() {
                absolute = Some(kronrod.clone());
            }
            kronrod.add_product(&node.kronrod, &y)?;
            if let Some(sum) = &mut absolute {
                sum.add_product(&node.kronrod, &y.with_sign(false))?;
            }
        }
        let mut cx = self.work;
        let k = kronrod.finish_round(&mut cx);
        let g = gauss.finish_round(&mut cx);
        let size = absolute.map(|sum| sum.finish_round(&mut cx));
        let area = cx.mul(&grid.half, &k);
        let difference = cx.sub(&k, &g);
        let error = cx.mul(&grid.half, &difference).abs();
        let norm = cx.mul(&grid.half, size.as_ref().unwrap_or(&k));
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
    /// Choose `max_splits` and `max_evaluations` according to the time and
    /// memory available; active panels stay queued in memory.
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
    /// tolerances, zero precision or insufficient room for 24 guard digits
    /// in [`Context::MAX_PRECISION`]. Arithmetic and storage limits can return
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
        if precision == 0 || precision > Context::MAX_PRECISION - GUARD {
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
        if max_evaluations < NODE_COUNT as u32 {
            return Ok(result);
        }
        let reversed = lower > upper;
        let (a, b) = if reversed {
            (upper, lower)
        } else {
            (lower, upper)
        };
        let base = Context::new(precision).map_err(|_| ConversionError::Range)?;
        let work = Context::new(precision + GUARD).map_err(|_| ConversionError::Range)?;
        let rule = Rule {
            base,
            work,
            nodes: nodes(precision, work)?,
        };
        let Some(first) = rule.grid(a, b)? else {
            result.stop = KronrodStop::Resolution;
            return Ok(result);
        };
        let mut panels = Partition::default();
        panels.insert(rule.sample(first, &mut f)?)?;
        result.evaluations = NODE_COUNT as u32;
        // The validated context precision fits i64.
        let epsilon = Self::raw(false, Small(1), 1 - precision as i64);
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
            if max_evaluations - result.evaluations < 2 * NODE_COUNT as u32 {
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
            result.evaluations += 2 * NODE_COUNT as u32;
        };
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::{GUARD, HALF_NODES, NODE_COUNT, Rule, nodes, precision_schedule, table_nodes};
    use crate::{Context, ConversionError, Decimal, DecimalDot};

    #[test]
    fn schedule_and_coordinate_overflow_boundaries() -> Result<(), ConversionError> {
        let (steps, count) = precision_schedule(Context::MAX_PRECISION);
        assert!((1..=steps.len()).contains(&count));
        assert_eq!(steps.get(count - 1), Some(&Context::MAX_PRECISION));
        let active = steps.get(..count).ok_or(ConversionError::Invalid)?;
        for pair in active.windows(2) {
            if let [prev, next] = pair {
                assert!(prev < next);
            }
        }

        let work = Context::new(Context::MAX_PRECISION - 10).map_err(|_| ConversionError::Range)?;
        let rule = Rule {
            base: Context::new(24).map_err(|_| ConversionError::Range)?,
            work,
            nodes: table_nodes()?,
        };
        let lo = Decimal::new(1, -20);
        let hi = &lo + &Decimal::ONE;
        assert!(rule.grid(lo, hi)?.is_none());
        Ok(())
    }

    #[test]
    fn dynamic_nodes_match_table_and_symmetry() -> Result<(), ConversionError> {
        let table = table_nodes()?;
        let p = 100;
        let work = Context::new(p + GUARD).map_err(|_| ConversionError::Range)?;
        let dynamic = nodes(p, work)?;
        assert_eq!(dynamic.len(), NODE_COUNT);
        let tol = Decimal::new(1, 88);
        for (a, b) in dynamic.iter().zip(&table) {
            assert!((&a.offset - &b.offset).abs() < tol);
            assert!((&a.gauss - &b.gauss).abs() < tol);
            assert!((&a.kronrod - &b.kronrod).abs() < tol);
        }
        for (left, right) in dynamic.iter().zip(dynamic.iter().rev()).take(HALF_NODES) {
            assert_eq!(left.offset, -&right.offset);
            assert_eq!(left.gauss, right.gauss);
            assert_eq!(left.kronrod, right.kronrod);
        }
        assert!(
            dynamic
                .get(HALF_NODES - 1)
                .is_some_and(|center| center.offset.is_zero())
        );
        Ok(())
    }

    /// Compare lazy magnitudes with a separate absolute dot for every panel.
    #[test]
    fn panel_magnitude_after_sign_change() -> Result<(), ConversionError> {
        let base = Context::new(34).map_err(|_| ConversionError::Range)?;
        let work = Context::new(34 + GUARD).map_err(|_| ConversionError::Range)?;
        let rule = Rule {
            base,
            work,
            nodes: table_nodes()?,
        };
        let a = -Decimal::ONE;
        let b = Decimal::ONE;
        for scenario in 0..5 {
            let samples = (0..NODE_COUNT).map(|i| match (scenario, i) {
                (1, j) if j + 1 == NODE_COUNT => -Decimal::ONE,
                (2, 7) => -Decimal::new(0, 1000),
                (2, _) => Decimal::ZERO,
                (3, 7) => Decimal::ZERO,
                (3, j) if j < 7 => -Decimal::ONE,
                (4, 1) => Decimal::new(-13, -1010),
                (4, 11) => Decimal::new(2, 1080),
                _ => Decimal::ONE,
            });
            let grid = rule
                .grid(a.clone(), b.clone())?
                .ok_or(ConversionError::Range)?;
            let half = grid.half.clone();
            let mut samples_for_callback = samples.clone();
            let panel = rule.sample(grid, &mut |cx, _| {
                assert_eq!(cx.precision(), 34);
                assert!(cx.status().is_empty());
                samples_for_callback.next().ok_or(ConversionError::Range)
            })?;
            assert!(samples_for_callback.next().is_none());

            let [mut gauss, mut kronrod, mut absolute] = [const { DecimalDot::new() }; 3];
            for (node, y) in rule.nodes.iter().zip(samples) {
                if !node.gauss.is_zero() {
                    gauss.add_product(&node.gauss, &y)?;
                }
                kronrod.add_product(&node.kronrod, &y)?;
                absolute.add_product(&node.kronrod, &y.abs())?;
            }
            let mut cx = work;
            let k = kronrod.finish_round(&mut cx);
            let g = gauss.finish_round(&mut cx);
            let size = absolute.finish_round(&mut cx);
            let area = cx.mul(&half, &k);
            let difference = cx.sub(&k, &g);
            let error = cx.mul(&half, &difference).abs();
            let norm = cx.mul(&half, &size);
            for (actual, expected) in [
                (&panel.area, area),
                (&panel.norm, norm),
                (&panel.error, error),
            ] {
                assert!(actual.total_cmp(&expected).is_eq(), "scenario {scenario}");
            }
        }
        Ok(())
    }
}

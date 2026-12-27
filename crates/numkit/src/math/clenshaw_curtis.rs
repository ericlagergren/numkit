//! Nested Clenshaw–Curtis quadrature with cached endpoint samples.

use alloc::vec::Vec;

use crate::{Context, ConversionError, Decimal, DecimalDot, Rounding, Status};

/// Why [`Decimal::clenshaw_curtis`] stopped.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ClenshawCurtisStop {
    /// Equal bounds give an exact zero without sampling.
    ZeroWidth,
    /// Two successive changes and the current roundoff indicator met
    /// the tolerance. This is a heuristic test.
    Converged,
    /// The next complete grid would exceed the evaluation budget.
    EvaluationLimit,
    /// The final degree of 256 was reached.
    DegreeLimit,
    /// Coordinates could not be separated, or the roundoff indicator
    /// exceeded the tolerance after the estimate stabilized.
    Resolution,
}

/// Last complete grid of [`Decimal::clenshaw_curtis`].
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct ClenshawCurtisReport {
    /// Signed estimate, absent when no grid could be formed.
    pub estimate: Option<Decimal>,
    /// Absolute difference of two successive estimates at working precision.
    pub change: Option<Decimal>,
    /// Weighted absolute sample sum times 10 raised to 1 − output precision.
    pub roundoff: Option<Decimal>,
    /// Interpolation degree, or zero before the initial grid.
    pub degree: u32,
    /// Total callback invocations, counting reused samples only once.
    pub evaluations: u32,
    /// Inspect this even if an estimate is available.
    pub stop: ClenshawCurtisStop,
}

/// Working digits beyond the requested output precision.
const GUARD: usize = 24;

/// Avoid treating arithmetic failure as a small change.
fn check(cx: &Context) -> Result<(), ConversionError> {
    if cx.status().intersects(
        Status::INVALID_OPERATION
            | Status::DIVISION_BY_ZERO
            | Status::OVERFLOW
            | Status::UNDERFLOW
            | Status::INSUFFICIENT_STORAGE,
    ) {
        return Err(ConversionError::Range);
    }
    Ok(())
}

/// One of n + 1 Lobatto samples, sorted by increasing x.
struct Sample {
    /// cos(j π / n) for index j, starting at +1.
    cosine: Decimal,
    /// Actual callback argument.
    x: Decimal,
    /// Cached response.
    y: Decimal,
}

/// Evaluate one new argument in a fresh callback context.
fn sample(
    mut cx: Context,
    cosine: Decimal,
    x: Decimal,
    f: &mut impl FnMut(&mut Context, &Decimal) -> Result<Decimal, ConversionError>,
) -> Result<Sample, ConversionError> {
    let y = f(&mut cx, &x)?;
    if !y.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    check(&cx)?;
    Ok(Sample { cosine, x, y })
}

/// Affine map from the cosine grid to the ordered input interval.
struct Map {
    /// Midpoint, keeping low digits on translated intervals.
    mid: Decimal,
    /// Positive half-width.
    half: Decimal,
    /// Extra precision for coordinates.
    coordinates: Context,
    /// Fresh working context for coefficients and samples.
    work: Context,
}

impl Map {
    /// Scale before addition or subtraction to allow a full width that
    /// would overflow. Limit extra digits when the panel is far from zero.
    fn new(lo: &Decimal, hi: &Decimal, work: Context) -> Result<Option<Self>, ConversionError> {
        let mut cx = work;
        let scale = Decimal::new(5, 1);
        let half = cx.mul_sub_mul(hi, &scale, lo, &scale);
        check(&cx)?;
        if half <= Decimal::ZERO {
            return Ok(None);
        }
        let extra = [lo, hi]
            .into_iter()
            .filter(|x| !x.is_zero())
            .map(|x| x.adjusted() - half.adjusted())
            .max()
            .unwrap_or(0)
            .max(0);
        if extra > 512 {
            return Ok(None);
        }
        let mut coordinates =
            Context::new(work.precision() + extra as usize).map_err(|_| ConversionError::Range)?;
        let mid = coordinates.mul_add_mul(lo, &scale, hi, &scale);
        check(&coordinates)?;
        if !(lo < &mid && &mid < hi) {
            return Ok(None);
        }
        Ok(Some(Self {
            mid,
            half,
            coordinates,
            work,
        }))
    }

    /// Generate odd-index nodes for degree 2n. The old grid gives
    /// cos(jπ/n) for the positive branch of the half-angle identity.
    /// Reflect the other half exactly. Even-index nodes stay unchanged.
    fn refine(
        &self,
        grid: &mut Vec<Sample>,
        f: &mut impl FnMut(&mut Context, &Decimal) -> Result<Decimal, ConversionError>,
    ) -> Result<bool, ConversionError> {
        let n = grid.len() - 1;
        let mut cx = self.work;
        let mut coord = self.coordinates;
        let mut odd: Vec<(Decimal, Decimal)> = Vec::with_capacity(n);
        let negative_half = -&self.half;
        for (i, pair) in grid.windows(2).enumerate() {
            let j = 2 * i + 1;
            let cosine = if j < n {
                let old = &grid.get(j).ok_or(ConversionError::Invalid)?.cosine;
                let sum = cx.add(&Decimal::ONE, old);
                let half = cx.mul(&sum, &Decimal::new(5, 1));
                cx.sqrt(&half)
            } else {
                -&odd.get(n - 1 - i).ok_or(ConversionError::Invalid)?.0
            };
            let x = coord.fma(&negative_half, &cosine, &self.mid);
            check(&cx)?;
            check(&coord)?;
            let [a, b] = pair else {
                return Err(ConversionError::Invalid);
            };
            if !(a.x < x && x < b.x) {
                return Ok(false);
            }
            odd.push((cosine, x));
        }
        // No callbacks on a grid whose geometry has already failed.
        let mut old = core::mem::take(grid).into_iter();
        grid.reserve(2 * n + 1);
        for (cosine, x) in odd {
            grid.push(old.next().ok_or(ConversionError::Invalid)?);
            grid.push(sample(self.work, cosine, x, f)?);
        }
        grid.extend(old);
        Ok(true)
    }

    /// Integrate the even Chebyshev modes. The endpoint and highest
    /// frequency have half weight in the discrete cosine transform.
    fn sums(&self, grid: &[Sample]) -> Result<(DecimalDot, DecimalDot), ConversionError> {
        let n = grid.len() - 1;
        let mut cx = self.work;
        let mut coefficients = Vec::with_capacity(n / 2);
        for k in 1..=n / 2 {
            let top = if 2 * k == n { -1 } else { -2 };
            coefficients.push(cx.div(&Decimal::from(top), &Decimal::from((4 * k * k - 1) as u32)));
        }
        let endpoint = cx.div(&self.half, &Decimal::from((n * n - 1) as u32));
        let divisor = Decimal::from((n / 2) as u32);
        let (mut area, mut norm) = (DecimalDot::new(), DecimalDot::new());
        for j in 0..=n / 2 {
            let w = if j == 0 {
                endpoint.clone()
            } else {
                let mut sum = Decimal::ONE;
                for (index, c) in coefficients.iter().enumerate() {
                    let phase = (2 * (index + 1) * j) % (2 * n);
                    let cosine = &grid
                        .get(phase.min(2 * n - phase))
                        .ok_or(ConversionError::Invalid)?
                        .cosine;
                    sum = cx.fma(c, cosine, &sum);
                }
                cx.mul_div(&sum, &self.half, &divisor)
            };
            check(&cx)?;
            if w <= Decimal::ZERO {
                return Err(ConversionError::Range);
            }
            for i in [j, n - j] {
                let value = &grid.get(i).ok_or(ConversionError::Invalid)?.y;
                area.add_product(&w, value)?;
                norm.add_product(&w, &value.abs())?;
                if 2 * j == n {
                    break;
                }
            }
        }
        Ok((area, norm))
    }
}

impl Decimal {
    /// Estimate a finite integral on nested Chebyshev grids, including
    /// **both endpoints**. Supply a deterministic integrand finite
    /// everywhere on the interval. Equal limits return zero without
    /// sampling and reversed limits negate the estimate.
    ///
    /// Start with the two endpoints and midpoint. Double the degree from
    /// 2 up to 256, sampling only new points after the initial three. Each
    /// callback gets a fresh half-even context with 24 guard digits beyond
    /// `precision`. Nodes can have extra digits on translated intervals.
    /// Use `max_evaluations` to limit the total number of samples. Only
    /// complete grids are attempted.
    ///
    /// A positive absolute tolerance enables a heuristic stop after two
    /// small changes. Oscillations or narrow features can be missed.
    /// A zero tolerance disables this test, so a budget of n + 1 for
    /// dyadic n selects a fixed degree. Inspect the report's stopping reason.
    ///
    /// ```
    /// use numkit::{ClenshawCurtisStop, Decimal};
    /// let report = Decimal::clenshaw_curtis(
    ///     Decimal::ZERO, Decimal::ONE, 32, &Decimal::new(1,20), 65,
    ///     |cx,x| Ok(cx.powi(x,3)),
    /// )?;
    /// assert_eq!(report.stop, ClenshawCurtisStop::Converged);
    /// assert_eq!(report.evaluations, 9);
    /// assert_eq!(report.estimate, Some(Decimal::new(25,2)));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects nonfinite limits, tolerances and samples, negative
    /// tolerance, precision outside 1 through 4096 significant digits
    /// and arithmetic or storage limits. Propagates callback errors.
    /// Callback flags for overflow, underflow, invalid arithmetic,
    /// division by zero or exhausted storage cause a range failure.
    pub fn clenshaw_curtis(
        lower: Self,
        upper: Self,
        precision: usize,
        tolerance: &Self,
        max_evaluations: u32,
        mut f: impl FnMut(&mut Context, &Self) -> Result<Self, ConversionError>,
    ) -> Result<ClenshawCurtisReport, ConversionError> {
        if !lower.is_finite() || !upper.is_finite() || !tolerance.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if *tolerance < Self::ZERO {
            return Err(ConversionError::Invalid);
        }
        if !(1..=4096).contains(&precision) {
            return Err(ConversionError::Range);
        }
        let mut report = ClenshawCurtisReport {
            estimate: None,
            change: None,
            roundoff: None,
            degree: 0,
            evaluations: 0,
            stop: ClenshawCurtisStop::EvaluationLimit,
        };
        if lower == upper {
            report.estimate = Some(Self::ZERO);
            report.stop = ClenshawCurtisStop::ZeroWidth;
            return Ok(report);
        }
        if max_evaluations < 3 {
            return Ok(report);
        }
        let reverse = lower > upper;
        let (lo, hi) = if reverse {
            (upper, lower)
        } else {
            (lower, upper)
        };
        let mut work = Context::new(precision + GUARD).map_err(|_| ConversionError::Range)?;
        let mut output = Context::new(precision).map_err(|_| ConversionError::Range)?;
        let Some(map) = Map::new(&lo, &hi, work)? else {
            report.stop = ClenshawCurtisStop::Resolution;
            return Ok(report);
        };
        let mut grid = alloc::vec![
            sample(work, Self::ONE, lo, &mut f)?,
            sample(work, Self::ZERO, map.mid.clone(), &mut f)?,
            sample(work, -Self::ONE, hi, &mut f)?,
        ];
        let unit = Self::new(1, precision as i32 - 1);
        let mut previous = None;
        let mut stable = false;
        report.stop = loop {
            let (area, norm) = map.sums(&grid)?;
            let estimate = area.finish_round(&mut output);
            let value = area.finish_round(&mut work);
            let mut up = work.with_rounding(Rounding::Ceiling);
            let magnitude = norm.finish_round(&mut up);
            let noise = up.mul(&magnitude, &unit);
            check(&output)?;
            check(&work)?;
            check(&up)?;
            report.evaluations = grid.len() as u32;
            report.degree = report.evaluations - 1;
            report.estimate = Some(if reverse { -estimate } else { estimate });
            report.roundoff = Some(noise.clone());
            if let Some(old) = previous {
                let change = work.sub(&value, &old).abs();
                check(&work)?;
                let small = !tolerance.is_zero() && change <= *tolerance;
                report.change = Some(change);
                if stable && small {
                    break if noise <= *tolerance {
                        ClenshawCurtisStop::Converged
                    } else {
                        ClenshawCurtisStop::Resolution
                    };
                }
                stable = small;
            }
            previous = Some(value);
            if report.degree == 256 {
                break ClenshawCurtisStop::DegreeLimit;
            }
            if 2 * report.degree + 1 > max_evaluations {
                break ClenshawCurtisStop::EvaluationLimit;
            }
            if !map.refine(&mut grid, &mut f)? {
                break ClenshawCurtisStop::Resolution;
            }
        };
        Ok(report)
    }
}

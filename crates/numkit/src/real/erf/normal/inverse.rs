//! Monotone inversion of the direct standard normal tail.
use super::{endpoint, tail_power};
#[cfg(feature = "real")]
use crate::real::{RealSet, SetImage};
use crate::{
    ConversionError, FloatContext,
    real::{Bounds, Limits, Real, RealEndpoint, RealError, adaptive::Meter, series},
};

/// Working digits beyond the output precision.
#[cfg(feature = "real")]
const GUARDS: usize = 72;

impl<T: RealEndpoint> Real<T> {
    /// Inverse standard normal CDF Φ⁻¹(p). Requires 0 < p < 1.
    /// An enclosure touching either endpoint needs refinement.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::DecimalReal;
    /// let p = DecimalReal::try_from(Decimal::new(975, 3))?;
    /// assert_eq!(p.normal_inv().enclose(5)?.to_string(), "[1.95996, 1.95997]");
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn normal_inv(self) -> Self {
        self.unary(crate::real::UnaryOp::NormalInv)
    }

    /// Inverse standard normal survival function. Pass the right-tail
    /// probability directly, especially near zero. The domain and range
    /// limits are those of [`Self::normal_inv`].
    pub fn normal_isf(self) -> Self {
        self.unary(crate::real::UnaryOp::NormalIsf)
    }
}

#[cfg(feature = "real")]
impl<T: RealEndpoint> RealSet<T> {
    /// Enclose standard normal quantiles of every measured probability.
    /// The output grid is rounded outward, with no adjacency guarantee.
    /// A measurement wholly outside (0, 1) gives [`SetImage::Undefined`].
    ///
    /// # Errors
    ///
    /// Requires positive precision and room for working digits. A set
    /// touching 0 or 1 from the interior exceeds this range. Indecisive
    /// domain or range tests give [`RealError::Unresolved`]. Arithmetic
    /// and series limits propagate.
    pub fn normal_inv_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.quantiles(precision, inv)
    }

    /// Enclose decreasing inverse survival probabilities over an interval or ball.
    ///
    /// # Errors
    ///
    /// The same domain and work limits apply as for [`Self::normal_inv_at`].
    pub fn normal_isf_at(&self, precision: usize) -> Result<SetImage<T>, RealError> {
        self.quantiles(precision, isf)
    }

    /// Apply a monotone quantile function on (0, 1).
    fn quantiles(
        &self,
        precision: usize,
        op: crate::real::Unary<T>,
    ) -> Result<SetImage<T>, RealError> {
        if !(1..=T::MAX_WORK).contains(&precision) {
            return Err(RealError::Limit);
        }
        let work = precision + GUARDS;
        let mut cx = T::Context::new(work).map_err(|_| RealError::Limit)?;
        let Some(p) = self.bounds(&mut cx)? else {
            return Ok(SetImage::Empty);
        };
        let (lo, hi) = p.as_bounds();
        if *hi <= T::ZERO || *lo >= T::ONE {
            return Ok(SetImage::Undefined);
        }
        // Rounded endpoints alone cannot prove the original set met 0 or 1.
        if *lo <= T::ZERO || *hi >= T::ONE {
            let contains = |v: &T| match self {
                Self::Empty => false,
                Self::Interval(i) => i.contains(v.clone()),
                Self::Ball(b) => b.contains(v),
            };
            if contains(&T::ZERO) || contains(&T::ONE) {
                return Err(RealError::Limit);
            }
            return Err(RealError::Unresolved);
        }
        let mut meter = Meter::new(Limits::new(work));
        let result = op(&p, &mut cx, &mut meter)?;
        let mut output = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        Ok(SetImage::Defined(result.round_with(&mut output)?))
    }
}

/// Enclose the lower tail quantile.
pub(in crate::real) fn inv<T: RealEndpoint>(
    p: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    crate::real::adaptive::run!(quantile_kernel(p, false, cx, meter))
}

/// Reflect only probabilities above 1/2. Require exact subtraction
/// at the current precision before inverting the reflected endpoint.
fn small<T: RealEndpoint>(p: &T, cx: &mut T::Context) -> Result<T, RealError> {
    if *p <= T::from(0.5) {
        return Ok(p.clone());
    }
    let q = Bounds::singleton(T::ONE)?.sub_with(&Bounds::singleton(p.clone())?, cx)?;
    if !q.is_singleton() {
        return Err(RealError::Unresolved);
    }
    Ok(q.into_bounds().0)
}

/// Enclose the upper tail quantile.
pub(in crate::real) fn isf<T: RealEndpoint>(
    p: &Bounds<T>,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    crate::real::adaptive::run!(quantile_kernel(p, true, cx, meter))
}

/// Enclose the normal quantile of the lower or upper tail.
pub(in crate::real) async fn quantile_kernel<T: RealEndpoint>(
    p: &Bounds<T>,
    survival: bool,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    let (lo, hi) = p.as_bounds();
    let Some([(a, reflect_a), (b, reflect_b)]) = quantile_arguments(lo, hi, cx)? else {
        return Ok(Bounds::singleton(T::ZERO)?);
    };
    let singleton = lo == hi;
    let mut q = &a;
    let mut reflect = reflect_a;
    let mut upper = None;
    let result = loop {
        let mut x = positive(q, cx, meter).await?;
        if reflect {
            x = x.try_neg()?;
        }
        if singleton {
            break x;
        }
        if let Some(u) = upper {
            break Bounds::new(x.into_bounds().0, u)?;
        }
        upper = Some(x.into_bounds().1);
        q = &b;
        reflect = reflect_b;
    };
    if survival || (result.is_singleton() && result.contains_zero()) {
        Ok(result)
    } else {
        Ok(result.try_neg()?)
    }
}

/// Check the probability domain and reflect both endpoints before inversion.
fn quantile_arguments<T: RealEndpoint>(
    lo: &T,
    hi: &T,
    cx: &mut T::Context,
) -> Result<Option<[(T, bool); 2]>, RealError> {
    if *hi <= T::ZERO || *lo >= T::ONE {
        return Err(RealError::Domain);
    }
    if *lo <= T::ZERO || *hi >= T::ONE {
        return Err(RealError::Unresolved);
    }
    let half = T::from(0.5);
    if lo == hi && *lo == half {
        return Ok(None);
    }
    Ok(Some([
        (small(lo, cx)?, *lo > half),
        (small(hi, cx)?, *hi > half),
    ]))
}

/// Intersect two enclosures of the same value.
fn intersect<T: RealEndpoint>(a: Bounds<T>, b: Bounds<T>) -> Result<Bounds<T>, RealError> {
    a.intersection(b)
        .ok_or(RealError::Arithmetic(ConversionError::Invalid))
}

/// Invert Q on a certified positive bracket. Every accepted
/// contraction either uses a separated probability or encloses the
/// inverse displacement by the mean value theorem.
async fn positive<T: RealEndpoint>(
    q: &T,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<Bounds<T>, RealError> {
    if *q == T::from(0.5) {
        return Ok(Bounds::singleton(T::ZERO)?);
    }
    // Since Q(u) < exp(-u²/2) < 10^(-u²/6), an exact power
    // of two with u² >= 6|adjusted(q)| brackets either radix.
    let mut upper = 64u64;
    {
        let needed = 6 * u128::from(q.adjusted().unsigned_abs());
        while u128::from(upper).pow(2) < needed {
            upper *= 2;
        }
    }
    let mut bracket = Bounds::new(T::ZERO, T::from(upper))?;
    let tolerance = T::unit(cx.precision().saturating_sub(6) as i64)?;
    loop {
        meter.term().await?;
        let Some(mid) = midpoint(&bracket, cx)? else {
            break;
        };
        let tail = endpoint(&mid, cx, meter).await?;
        let (next, refinement) = contract(bracket, q, &mid, &tail, &tolerance, cx)?;
        bracket = next;
        let delta = match refinement {
            Refinement::Finish => break,
            Refinement::Bisect => continue,
            Refinement::Newton(delta) => delta,
        };
        let (next, finished) = refine(bracket, mid, delta, &tolerance, cx, meter).await?;
        bracket = next;
        if finished {
            break;
        }
    }
    Ok(bracket)
}

/// Enclose the density for a Newton contraction after the tail is known.
async fn refine<T: RealEndpoint>(
    bracket: Bounds<T>,
    mid: T,
    delta: Bounds<T>,
    tolerance: &T,
    cx: &mut T::Context,
    meter: &Meter,
) -> Result<(Bounds<T>, bool), RealError> {
    let power = tail_power(&bracket, cx)?;
    let pi = series::pi_kernel(cx, meter).await?;
    let normalizer = Bounds::singleton(T::from(2))?
        .mul_with(&pi, cx)?
        .sqrt_with(cx)?;
    if normalizer.contains_zero() {
        return Ok((bracket, true));
    }
    let exponential = series::exp_kernel(&power, cx, meter).await?;
    newton(
        bracket,
        mid,
        &delta,
        &exponential,
        &normalizer,
        tolerance,
        cx,
    )
}

/// A strictly interior midpoint leaves room for another contraction.
fn midpoint<T: RealEndpoint>(
    bracket: &Bounds<T>,
    cx: &mut T::Context,
) -> Result<Option<T>, RealError> {
    let (lo, hi) = bracket.as_bounds();
    let mid = cx.midpoint(&[lo.clone(), hi.clone()])?;
    Ok((mid > *lo && mid < *hi).then_some(mid))
}

/// The next step after evaluating the tail at the midpoint.
enum Refinement<T> {
    /// The requested tolerance or the arithmetic grid prevents further contraction.
    Finish,
    /// Continue bisection on a separated tail probability.
    Bisect,
    /// Use the tail displacement in a Newton step on a short bracket.
    Newton(Bounds<T>),
}

/// Contract a bracket using the tail value at its midpoint.
fn contract<T: RealEndpoint>(
    mut bracket: Bounds<T>,
    q: &T,
    mid: &T,
    tail: &Bounds<T>,
    tolerance: &T,
    cx: &mut T::Context,
) -> Result<(Bounds<T>, Refinement<T>), RealError> {
    let target = Bounds::singleton(q.clone())?;
    let delta = tail.sub_with(&target, cx)?;
    let (a, b) = tail.as_bounds();
    if a > q {
        bracket = Bounds::new(mid.clone(), bracket.into_bounds().1)?;
    } else if b < q {
        bracket = Bounds::new(bracket.into_bounds().0, mid.clone())?;
    } else {
        // Q(t)/φ(t) ≤ Q(0)/φ(0) < 2 for t ≥ 0. Between the
        // midpoint and root Q(t) ≥ a, so 1/φ(t) ≤ 2/a.
        if *a > T::ZERO {
            let inverse =
                Bounds::new(T::ZERO, T::from(2))?.div_with(&Bounds::singleton(a.clone())?, cx)?;
            let center = Bounds::singleton(mid.clone())?;
            let image = delta.mul_add_with(&inverse, &center, cx)?;
            bracket = intersect(bracket, image)?;
        }
        return Ok((bracket, Refinement::Finish));
    }
    let width = bracket.width_with(cx)?;
    // Restrict Newton to short brackets where the density changes
    // slowly. The width heuristic affects speed only.
    let refinement = if &width <= tolerance {
        Refinement::Finish
    } else if cx.mul(&width, bracket.as_bounds().1) <= T::ONE {
        Refinement::Newton(delta)
    } else {
        Refinement::Bisect
    };
    Ok((bracket, refinement))
}

/// Use the normal density to enclose the quantile displacement.
fn newton<T: RealEndpoint>(
    mut bracket: Bounds<T>,
    mid: T,
    delta: &Bounds<T>,
    exponential: &Bounds<T>,
    normalizer: &Bounds<T>,
    tolerance: &T,
    cx: &mut T::Context,
) -> Result<(Bounds<T>, bool), RealError> {
    let density = exponential.div_with(normalizer, cx)?;
    if density.as_bounds().0 <= &T::ZERO {
        return Ok((bracket, false));
    }
    let center = Bounds::singleton(mid)?;
    let image = center.add_with(&delta.div_with(&density, cx)?, cx)?;
    bracket = intersect(bracket, image)?;
    let finished = &bracket.width_with(cx)? <= tolerance;
    Ok((bracket, finished))
}

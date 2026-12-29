//! Monotone inversion of the direct standard normal tail.
use super::endpoint;
use crate::{
    ConversionError, FloatContext,
    real::{
        Bounds, Limits, Real, RealEndpoint, RealError, RealSet, SetImage, adaptive::Meter, series,
    },
};

/// Working digits beyond the output precision.
const GUARDS: usize = 72;
/// Most bisections, each with an optional Newton step.
const STEPS: usize = 64;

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

impl<T: RealEndpoint> RealSet<T> {
    /// Enclose standard normal quantiles of every measured probability.
    /// The output grid is rounded outward, with no adjacency guarantee.
    /// A measurement wholly outside (0, 1) gives [`SetImage::Undefined`].
    ///
    /// # Errors
    ///
    /// Requires 1 to 4,096 digits and quantiles in [−64, 64]. A set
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
        if !(1..=4096).contains(&precision) {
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
    let x = isf(p, cx, meter)?;
    if x.is_singleton() && x.contains_zero() {
        Ok(x)
    } else {
        Ok(x.try_neg()?)
    }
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
    let (lo, hi) = p.as_bounds();
    if *hi <= T::ZERO || *lo >= T::ONE {
        return Err(RealError::Domain);
    }
    if *lo <= T::ZERO || *hi >= T::ONE {
        return Err(RealError::Unresolved);
    }
    if p.is_singleton() && *lo == T::from(0.5) {
        return Ok(Bounds::singleton(T::ZERO)?);
    }
    if !meter.is_point() && cx.precision() > 4096 + GUARDS {
        return Err(RealError::Limit);
    }
    let a = small(lo, cx)?;
    let b = small(hi, cx)?;
    // Q(64) < exp(-2048) < 10^-768 < 2^-768 since exp(8) > 1000.
    // Reject only if the whole input misses the supported range.
    let least = if a < b { &a } else { &b };
    if !meter.is_point() && *least < T::unit(768)? {
        let edge = endpoint(&T::from(64), cx, meter)?;
        let (l, h) = edge.as_bounds();
        if (*hi < T::from(0.5) && b < *l) || (*lo > T::from(0.5) && a < *l) {
            return Err(RealError::Limit);
        }
        if least < h {
            return Err(RealError::Unresolved);
        }
    }
    let mut solve = |q: &T, reflect: bool| {
        let x = positive(q, cx, meter)?;
        if reflect {
            Ok::<_, RealError>(x.try_neg()?)
        } else {
            Ok(x)
        }
    };
    let upper = solve(&a, *lo > T::from(0.5))?;
    if lo == hi {
        return Ok(upper);
    }
    let lower = solve(&b, *hi > T::from(0.5))?;
    Ok(Bounds::new(lower.into_bounds().0, upper.into_bounds().1)?)
}

/// Intersect two enclosures of the same value.
fn intersect<T: RealEndpoint>(a: Bounds<T>, b: Bounds<T>) -> Result<Bounds<T>, RealError> {
    a.intersection(b)
        .ok_or(RealError::Arithmetic(ConversionError::Invalid))
}

/// Invert Q on a certified positive bracket. Every accepted
/// contraction either uses a separated probability or encloses the
/// inverse displacement by the mean value theorem.
fn positive<T: RealEndpoint>(
    q: &T,
    cx: &mut T::Context,
    meter: &mut Meter,
) -> Result<Bounds<T>, RealError> {
    if *q == T::from(0.5) {
        return Ok(Bounds::singleton(T::ZERO)?);
    }
    // Since Q(u) < exp(-u²/2) < 10^(-u²/6), an exact power
    // of two with u² >= 6|adjusted(q)| brackets either radix.
    let mut upper = 64u64;
    if meter.is_point() {
        let needed = 6 * u128::from(q.adjusted().unsigned_abs());
        while u128::from(upper).pow(2) < needed {
            upper *= 2;
        }
    }
    let mut bracket = Bounds::new(T::ZERO, T::from(upper))?;
    let target = Bounds::singleton(q.clone())?;
    let two = Bounds::singleton(T::from(2))?;
    let tolerance = T::unit(cx.precision().saturating_sub(6) as i64)?;
    let steps = if meter.is_point() { usize::MAX } else { STEPS };
    for _ in 0..steps {
        meter.term()?;
        let (lo, hi) = bracket.as_bounds();
        let mid = cx.midpoint(&[lo.clone(), hi.clone()])?;
        if mid <= *lo || mid >= *hi {
            break;
        }
        let tail = endpoint(&mid, cx, meter)?;
        let delta = tail.sub_with(&target, cx)?;
        let center = Bounds::singleton(mid.clone())?;
        let (a, b) = tail.as_bounds();
        if a > q {
            bracket = Bounds::new(mid, hi.clone())?;
        } else if b < q {
            bracket = Bounds::new(lo.clone(), mid)?;
        } else {
            // Q(t)/φ(t) ≤ Q(0)/φ(0) < 2 for t ≥ 0. Between the
            // midpoint and root Q(t) ≥ a, so 1/φ(t) ≤ 2/a.
            if *a > T::ZERO {
                let inverse = Bounds::new(T::ZERO, T::from(2))?
                    .div_with(&Bounds::singleton(a.clone())?, cx)?;
                let image = delta.mul_add_with(&inverse, &center, cx)?;
                bracket = intersect(bracket, image)?;
            }
            break;
        }
        let width = bracket.width_with(cx)?;
        if width <= tolerance {
            break;
        }
        // Restrict Newton to short brackets where the density changes
        // slowly. The width heuristic affects speed only.
        if cx.mul(&width, bracket.as_bounds().1) <= T::ONE {
            let power = bracket.square_with(cx)?.div_with(&two, cx)?.try_neg()?;
            let normalizer = two.mul_with(&series::pi(cx, meter)?, cx)?.sqrt_with(cx)?;
            if normalizer.contains_zero() {
                break;
            }
            let density = series::exp(&power, cx, meter)?.div_with(&normalizer, cx)?;
            if density.as_bounds().0 > &T::ZERO {
                let image = center.add_with(&delta.div_with(&density, cx)?, cx)?;
                bracket = intersect(bracket, image)?;
                if bracket.width_with(cx)? <= tolerance {
                    break;
                }
            }
        }
    }
    Ok(bracket)
}

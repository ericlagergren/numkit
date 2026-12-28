//! Monotone inversion of the direct standard normal tail.
use super::{LIMIT, endpoint};
use crate::{
    Context, ConversionError, Decimal,
    real::{Bounds, Limits, Real, RealError, RealSet, SetImage, adaptive::Meter, series},
};

/// The probability with quantile zero.
const HALF: Decimal = Decimal::new(5, 1);
/// Working digits beyond the output precision.
const GUARDS: usize = 72;
/// Most bisections, each with an optional Newton step.
const STEPS: usize = 64;

impl Real {
    /// Inverse standard normal CDF Φ⁻¹(p). Requires 0 < p < 1.
    /// The result must lie in [−64, 64]. An uncertain domain or range
    /// test needs refinement. Check the precision and work stops on
    /// [`Self::evaluate`] before relying on the requested accuracy.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::Real;
    /// let p = Real::try_from(Decimal::new(975, 3))?;
    /// assert_eq!(p.normal_inv().enclose(5)?.to_string(), "[1.95996, 1.95997]");
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn normal_inv(self) -> Self {
        self.unary(inv)
    }

    /// Inverse standard normal survival function. Pass the right-tail
    /// probability directly, especially near zero. The domain and range
    /// limits are those of [`Self::normal_inv`].
    pub fn normal_isf(self) -> Self {
        self.unary(isf)
    }
}

impl RealSet {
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
    pub fn normal_inv_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.quantiles(precision, inv)
    }

    /// Enclose decreasing inverse survival probabilities over an interval or ball.
    ///
    /// # Errors
    ///
    /// The same domain and work limits apply as for [`Self::normal_inv_at`].
    pub fn normal_isf_at(&self, precision: usize) -> Result<SetImage, RealError> {
        self.quantiles(precision, isf)
    }

    /// Apply a monotone quantile function on (0, 1).
    fn quantiles(&self, precision: usize, op: crate::real::Unary) -> Result<SetImage, RealError> {
        if !(1..=4096).contains(&precision) {
            return Err(RealError::Limit);
        }
        let work = precision + GUARDS;
        let mut cx = Context::new(work).map_err(|_| RealError::Limit)?;
        let Some(p) = self.bounds(&mut cx)? else {
            return Ok(SetImage::Empty);
        };
        let (lo, hi) = p.as_bounds();
        if *hi <= Decimal::ZERO || *lo >= Decimal::ONE {
            return Ok(SetImage::Undefined);
        }
        // Rounded endpoints alone cannot prove the original set met 0 or 1.
        if *lo <= Decimal::ZERO || *hi >= Decimal::ONE {
            let contains = |v: &Decimal| match self {
                Self::Empty => false,
                Self::Interval(i) => i.contains(v.clone()),
                Self::Ball(b) => b.contains(v),
            };
            if contains(&Decimal::ZERO) || contains(&Decimal::ONE) {
                return Err(RealError::Limit);
            }
            return Err(RealError::Unresolved);
        }
        let mut meter = Meter::new(Limits::new(work));
        let result = op(&p, &mut cx, &mut meter)?;
        let mut output = Context::new(precision).map_err(|_| RealError::Limit)?;
        Ok(SetImage::Defined(result.round_with(&mut output)?))
    }
}

/// Enclose the lower tail quantile.
fn inv(p: &Bounds, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    let x = isf(p, cx, meter)?;
    if x.is_singleton() && x.contains_zero() {
        Ok(x)
    } else {
        Ok(x.try_neg()?)
    }
}

/// Reflect only probabilities above 1/2. Require exact subtraction
/// at the current precision before inverting the reflected endpoint.
fn small(p: &Decimal, cx: &mut Context) -> Result<Decimal, RealError> {
    if *p <= HALF {
        return Ok(p.clone());
    }
    let q = Bounds::singleton(Decimal::ONE)?.sub_with(&Bounds::singleton(p.clone())?, cx)?;
    if !q.is_singleton() {
        return Err(RealError::Unresolved);
    }
    Ok(q.into_bounds().0)
}

/// Enclose the upper tail quantile.
fn isf(p: &Bounds, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    let (lo, hi) = p.as_bounds();
    if *hi <= Decimal::ZERO || *lo >= Decimal::ONE {
        return Err(RealError::Domain);
    }
    if *lo <= Decimal::ZERO || *hi >= Decimal::ONE {
        return Err(RealError::Unresolved);
    }
    if p.is_singleton() && *lo == HALF {
        return Ok(Bounds::singleton(Decimal::ZERO)?);
    }
    if cx.precision() > 4096 + GUARDS {
        return Err(RealError::Limit);
    }
    let a = small(lo, cx)?;
    let b = small(hi, cx)?;
    // Q(64) < exp(-2048) < 10^-768 since exp(8) > 1000.
    // Reject only if the whole input misses the supported range.
    let least = if a < b { &a } else { &b };
    if *least < Decimal::new(1, 768) {
        let edge = endpoint(&LIMIT, cx, meter)?;
        let (l, h) = edge.as_bounds();
        if (*hi < HALF && b < *l) || (*lo > HALF && a < *l) {
            return Err(RealError::Limit);
        }
        if least < h {
            return Err(RealError::Unresolved);
        }
    }
    let mut solve = |q: &Decimal, reflect: bool| {
        let x = positive(q, cx, meter)?;
        if reflect {
            Ok::<_, RealError>(x.try_neg()?)
        } else {
            Ok(x)
        }
    };
    let upper = solve(&a, *lo > HALF)?;
    if lo == hi {
        return Ok(upper);
    }
    let lower = solve(&b, *hi > HALF)?;
    Ok(Bounds::new(lower.into_bounds().0, upper.into_bounds().1)?)
}

/// Intersect two enclosures of the same value.
fn intersect(a: Bounds, b: Bounds) -> Result<Bounds, RealError> {
    a.intersection(b)
        .ok_or(RealError::Arithmetic(ConversionError::Invalid))
}

/// Invert Q on [0,64] after proving the solution exists. Every accepted
/// contraction either uses a separated probability or encloses the
/// inverse displacement by the mean value theorem.
fn positive(q: &Decimal, cx: &mut Context, meter: &mut Meter) -> Result<Bounds, RealError> {
    if *q == HALF {
        return Ok(Bounds::singleton(Decimal::ZERO)?);
    }
    let mut bracket = Bounds::new(Decimal::ZERO, LIMIT)?;
    let target = Bounds::singleton(q.clone())?;
    let two = Bounds::singleton(Decimal::from(2))?;
    let tolerance = Decimal::new(1, cx.precision().saturating_sub(6) as i32);
    for _ in 0..STEPS {
        meter.term()?;
        let (lo, hi) = bracket.as_bounds();
        let mid = cx.mul_add_mul(lo, &HALF, hi, &HALF);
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
            if *a > Decimal::ZERO {
                let inverse = Bounds::new(Decimal::ZERO, Decimal::from(2))?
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
        if cx.mul(&width, bracket.as_bounds().1) <= Decimal::ONE {
            let power = bracket.square_with(cx)?.div_with(&two, cx)?.try_neg()?;
            let normalizer = two.mul_with(&series::pi(cx, meter)?, cx)?.sqrt_with(cx)?;
            if normalizer.contains_zero() {
                break;
            }
            let density = series::exp(&power, cx, meter)?.div_with(&normalizer, cx)?;
            if density.as_bounds().0 > &Decimal::ZERO {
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

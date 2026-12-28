//! Univariate Taylor models with a uniform interval remainder.

mod inverse_circular;

use alloc::{rc::Rc, vec, vec::Vec};

pub(crate) use inverse_hyperbolic::{acosh_bounds, asinh_bounds};

use crate::{
    Context, ConversionError, Decimal, DecimalSum, Rounding,
    real::{Bounds, RealError, RealSet, newton::midpoint, polynomial::integral::add_powers},
};

pub(crate) mod minimum;
mod quadrature;
pub use quadrature::{TaylorIntegral, TaylorStop, integrate_taylor};

/// Check the order and precision, then make a context.
fn model_context(order: usize, precision: usize) -> Result<Context, RealError> {
    if !(1..=16).contains(&order) || !(1..=4096).contains(&precision) {
        return Err(RealError::Limit);
    }
    Context::new(precision).map_err(|_| RealError::Limit)
}

/// One independent measurement and the arithmetic used on its models.
#[derive(Debug)]
struct Axis {
    /// Values the measurement can take.
    domain: Bounds,
    /// Exact point the models expand about.
    center: Bounds,
    /// Context for model arithmetic.
    cx: Context,
}

pub(crate) mod arcsine;
mod arctangent;

/// A polynomial in the displacement from a common center plus a uniform
/// interval remainder. All coefficients are outward-rounded intervals.
/// Reuse a seed or its clones for repeated occurrences of one measurement.
/// Arithmetic requires a shared seed, even for equal domains. Use
/// [`Self::compose`] to substitute one model into another explicitly.
///
/// ```
/// use numkit::Decimal;
/// use numkit::real::{Bounds, RealSet};
/// let unit = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
/// let x = unit.taylor(2, 16)?.ok_or(numkit::real::RealError::Domain)?;
/// let y = x.mul(&x.constant(Decimal::ONE)?.sub(&x)?)?;
/// assert_eq!(y.range()?, Bounds::new(Decimal::ZERO, Decimal::new(25, 2))?);
/// assert_eq!(y.remainder(), &Bounds::singleton(Decimal::ZERO)?);
/// # Ok::<(), numkit::real::RealError>(())
/// ```
#[derive(Clone, Debug)]
#[must_use]
pub struct TaylorModel {
    /// The measurement. Only models with the same one can be combined.
    axis: Rc<Axis>,
    /// Coefficients in ascending powers of the distance from the center.
    /// There are always at least two.
    terms: Vec<Bounds>,
    /// Bounds on the error of the retained terms over the domain.
    remainder: Bounds,
}

mod trigonometric;

impl RealSet {
    /// Seed a model of the identity on the outward-rounded measurement.
    /// Return `None` for an empty set. The order is the highest retained
    /// power, including when its coefficient is zero.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] outside orders 1 through 16 or working
    /// precisions 1 through 4,096 significant digits. Propagates arithmetic
    /// failures while enclosing the input and choosing the center.
    #[expect(clippy::indexing_slicing, reason = "the order is at least one")]
    pub fn taylor(&self, order: usize, precision: usize) -> Result<Option<TaylorModel>, RealError> {
        let mut cx = model_context(order, precision)?;
        let Some(domain) = self.bounds(&mut cx)? else {
            return Ok(None);
        };
        let center = midpoint(&domain, &mut cx)?;
        let remainder = Bounds::singleton(Decimal::ZERO)?;
        let mut terms = vec![remainder.clone(); order + 1];
        terms[0] = center.clone();
        terms[1] = Bounds::singleton(Decimal::ONE)?;
        Ok(Some(TaylorModel {
            axis: Rc::new(Axis { domain, center, cx }),
            terms,
            remainder,
        }))
    }
}

mod reciprocal;

/// Enclose the sum of c[k] h^k for k at least `first`. Power ranges
/// preserve nonnegativity of even powers when h straddles zero.
fn evaluate(
    terms: &[Bounds],
    first: usize,
    h: &Bounds,
    cx: &mut Context,
) -> Result<Bounds, RealError> {
    let mut sum = Bounds::singleton(Decimal::ZERO)?;
    for (k, c) in terms.iter().enumerate().skip(first) {
        if c.is_singleton() && c.contains_zero() {
            continue;
        }
        let power = h.powi_with(k as i32, cx)?;
        sum = c.mul_add_with(&power, &sum, cx)?;
    }
    Ok(sum)
}

mod positive;

impl TaylorModel {
    /// Outward-rounded domain of the original measurement.
    pub fn domain(&self) -> &Bounds {
        &self.axis.domain
    }

    /// Center used for every power of the input displacement.
    pub fn center(&self) -> &Decimal {
        self.axis.center.as_bounds().0
    }

    /// Enclosures of the polynomial coefficients, in ascending order.
    /// After truncation the polynomial need not match derivatives of
    /// the original function. The remainder is a bound on values only.
    pub fn coefficients(&self) -> &[Bounds] {
        &self.terms
    }

    /// Uniform additive error over the full domain.
    pub const fn remainder(&self) -> &Bounds {
        &self.remainder
    }
}

mod tangents;

impl TaylorModel {
    /// Construct a constant on the same measurement.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite constants and unrepresentable bounds.
    pub fn constant(&self, value: Decimal) -> Result<Self, RealError> {
        let mut cx = self.axis.cx;
        self.constant_interval(Bounds::singleton(value)?.round_with(&mut cx)?)
    }

    /// A constant model whose value may be uncertain.
    #[expect(
        clippy::indexing_slicing,
        reason = "a model has at least two coefficients"
    )]
    fn constant_interval(&self, value: Bounds) -> Result<Self, RealError> {
        let remainder = Bounds::singleton(Decimal::ZERO)?;
        let mut terms = vec![remainder.clone(); self.terms.len()];
        terms[0] = value;
        Ok(Self {
            axis: self.axis.clone(),
            terms,
            remainder,
        })
    }

    /// Enclose all outputs on the original domain.
    ///
    /// # Errors
    ///
    /// Propagates arithmetic limits in power and range evaluation.
    pub fn range(&self) -> Result<Bounds, RealError> {
        self.range_on(self.domain())
    }

    /// Restrict the input to a subinterval, retaining the global remainder.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] outside the seed domain. Propagates
    /// arithmetic limits in power and range evaluation.
    pub fn range_on(&self, input: &Bounds) -> Result<Bounds, RealError> {
        if !self.domain().encloses(input.clone()) {
            return Err(RealError::Domain);
        }
        let mut cx = self.axis.cx;
        let h = input.sub_with(&self.axis.center, &mut cx)?;
        let p = evaluate(&self.terms, 0, &h, &mut cx)?;
        Ok(p.add_with(&self.remainder, &mut cx)?)
    }

    /// Enclose the integral on the full outward-rounded seed domain.
    /// The integrand must be integrable, as all built-in operations are.
    ///
    /// # Errors
    ///
    /// Propagates arithmetic limits of [`Self::integral_between`].
    pub fn integral(&self) -> Result<Bounds, RealError> {
        self.integral_on(self.domain())
    }

    /// Enclose the integral from the lower to the upper endpoint of a
    /// closed subinterval. The uniform remainder still applies throughout.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] outside the original seed domain.
    /// Propagates arithmetic limits of [`Self::integral_between`].
    pub fn integral_on(&self, input: &Bounds) -> Result<Bounds, RealError> {
        let (a, b) = input.as_bounds();
        self.integral_between(a, b)
    }

    /// Enclose the signed integral between exact decimal endpoints on
    /// the original domain. Reversing the endpoints negates the integral.
    /// The remainder contributes its interval times the signed width.
    /// This operation keeps the model's original working precision.
    ///
    /// ```
    /// use numkit::Decimal as D;
    /// use numkit::real::{Bounds, RealError, RealSet};
    ///
    /// let seed = RealSet::from(Bounds::new(-D::ONE, D::ONE)?);
    /// let x = seed.taylor(1, 16)?.ok_or(RealError::Domain)?;
    /// let square = x.mul(&x)?;
    /// // At order one, x² is entirely in the remainder [0,1].
    /// let half = D::new(5, 1);
    /// let reverse = square.integral_between(&half, &D::ZERO)?;
    /// assert_eq!(reverse, Bounds::new(-half, D::ZERO)?);
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] for nonfinite or out-of-domain
    /// endpoints, including equal endpoints. Propagates arithmetic
    /// limits on intermediate powers and the final integral.
    #[expect(
        clippy::indexing_slicing,
        reason = "a model has at least two coefficients"
    )]
    pub fn integral_between(&self, from: &Decimal, to: &Decimal) -> Result<Bounds, RealError> {
        for x in [from, to] {
            if !x.is_finite() || !self.domain().contains(x.clone()) {
                return Err(RealError::Domain);
            }
        }
        if from == to {
            return Ok(Bounds::singleton(Decimal::ZERO)?);
        }
        let mut out = self.axis.cx;
        let mut cx = Context::new(out.precision() + 24).map_err(|_| RealError::Limit)?;
        let a = Bounds::singleton(from.clone())?;
        let b = Bounds::singleton(to.clone())?;
        let width = b.sub_with(&a, &mut cx)?;

        // Avoid powers beyond the last nonzero coefficient. In particular
        // a constant model does not require any endpoint translation.
        let higher = &self.terms[1..];
        let nonzero = |c: &Bounds| !(c.is_singleton() && c.contains_zero());
        let last = higher.iter().rposition(nonzero);
        let mut average = match self.terms[0].add_with(&self.remainder, &mut cx) {
            // A narrow interval can bring both contributions into range
            // even when the unscaled enclosure overflows.
            Err(ConversionError::Range) if last.is_none() => {
                let constant = self.terms[0].mul_with(&width, &mut cx)?;
                let tail = self.remainder.mul_with(&width, &mut cx)?;
                return Ok(constant.add_with(&tail, &mut cx)?.round_with(&mut out)?);
            }
            result => result?,
        };
        if let Some(last) = last {
            let left = a.sub_with(&self.axis.center, &mut cx)?;
            let right = b.sub_with(&self.axis.center, &mut cx)?;
            let sum = shifted_sum(from, to, self.center(), cx)
                .or_else(|_| left.add_with(&right, &mut cx))?;
            // The larger absolute displacement normally goes last. Either
            // ordering is valid if the sign is unresolved by rounding.
            let (lo, hi) = if from < to {
                (left, right)
            } else {
                (right, left)
            };
            let (u, v) = if sum.as_bounds().1 < &Decimal::ZERO {
                (hi, lo)
            } else {
                (lo, hi)
            };
            average = add_powers(average, &higher[..=last], &u, &v, &sum, &mut cx)?;
        }
        Ok(average.mul_with(&width, &mut cx)?.round_with(&mut out)?)
    }

    /// The common context. Models of different measurements are an error.
    fn shared(&self, rhs: &Self) -> Result<Context, RealError> {
        if !Rc::ptr_eq(&self.axis, &rhs.axis) {
            return Err(RealError::Domain);
        }
        Ok(self.axis.cx)
    }

    /// Add `rhs`, or subtract it.
    fn combine(&self, rhs: &Self, subtract: bool) -> Result<Self, RealError> {
        let mut cx = self.shared(rhs)?;
        let mut op = |a: &Bounds, b: &Bounds| {
            if subtract {
                a.sub_with(b, &mut cx)
            } else {
                a.add_with(b, &mut cx)
            }
        };
        let mut z = self.clone();
        for (a, b) in z.terms.iter_mut().zip(&rhs.terms) {
            *a = op(a, b)?;
        }
        z.remainder = op(&self.remainder, &rhs.remainder)?;
        Ok(z)
    }

    /// Add models coefficient by coefficient.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] for distinct seeds. Propagates
    /// arithmetic limits.
    pub fn add(&self, rhs: &Self) -> Result<Self, RealError> {
        self.combine(rhs, false)
    }

    /// Subtract coefficients and bound the remainder difference.
    ///
    /// # Errors
    ///
    /// As for [`Self::add`].
    pub fn sub(&self, rhs: &Self) -> Result<Self, RealError> {
        self.combine(rhs, true)
    }

    /// Multiply, enclosing discarded high powers and every product
    /// involving a remainder on the entire input domain.
    ///
    /// # Errors
    ///
    /// As for [`Self::add`], including arithmetic limits on the tail.
    pub fn mul(&self, rhs: &Self) -> Result<Self, RealError> {
        let mut cx = self.shared(rhs)?;
        let n = self.terms.len();
        let mut terms = vec![Bounds::singleton(Decimal::ZERO)?; 2 * n - 1];
        for (i, a) in self.terms.iter().enumerate() {
            for (out, b) in terms.iter_mut().skip(i).zip(&rhs.terms) {
                *out = a.mul_add_with(b, out, &mut cx)?;
            }
        }
        let h = self.domain().sub_with(&self.axis.center, &mut cx)?;
        let mut remainder = evaluate(&terms, n, &h, &mut cx)?;
        terms.truncate(n);
        // (P+r)(Q+s) = PQ + P s + (Q+s) r.
        if !(rhs.remainder.is_singleton() && rhs.remainder.contains_zero()) {
            let p = evaluate(&self.terms, 0, &h, &mut cx)?;
            remainder = p.mul_add_with(&rhs.remainder, &remainder, &mut cx)?;
        }
        if !(self.remainder.is_singleton() && self.remainder.contains_zero()) {
            remainder = rhs
                .range()?
                .mul_add_with(&self.remainder, &remainder, &mut cx)?;
        }
        Ok(Self {
            axis: self.axis.clone(),
            terms,
            remainder,
        })
    }
}

mod inverse_hyperbolic;
pub(crate) use inverse_hyperbolic::atanh_bounds;

impl TaylorModel {
    /// Evaluate a polynomial in this model by Horner's rule. Supply
    /// coefficients in descending order. An empty slice denotes zero.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for more than 65 coefficients.
    /// Propagates errors from [`Self::constant`] and [`Self::mul`].
    pub fn polynomial(&self, coefficients: &[Decimal]) -> Result<Self, RealError> {
        if coefficients.len() > 65 {
            return Err(RealError::Limit);
        }
        let mut p = self.constant(Decimal::ZERO)?;
        for c in coefficients {
            p = p.mul(self)?.add(&self.constant(c.clone())?)?;
        }
        Ok(p)
    }

    /// Substitute `inner` into this model over the full inner domain.
    ///
    /// The result shares the inner seed, domain, center, order and
    /// precision. The two input seeds may be independent. Require the
    /// complete inner [range](Self::range), including its remainder, to
    /// lie inside the outer domain. Endpoints are included.
    ///
    /// Evaluate every outer coefficient in the displacement of the inner
    /// model from the outer center. Enclose truncation at each product and
    /// add the outer uniform remainder once. The result bounds values
    /// throughout the inner domain, including on later subintervals.
    ///
    /// ```
    /// use numkit::Decimal as D;
    /// use numkit::real::{Bounds, RealError, RealSet};
    ///
    /// let seed = RealSet::from(Bounds::new(-D::ONE, D::ONE)?);
    /// let x = seed.taylor(4, 16)?.ok_or(RealError::Domain)?;
    /// let inner = x.mul(&x)?.add(&x.constant(D::from(3))?)?;
    /// let other = RealSet::from(Bounds::new(D::from(2), D::from(8))?);
    /// let y = other.taylor(2, 12)?.ok_or(RealError::Domain)?;
    /// let z = y.mul(&y)?.compose(&inner)?;
    /// // (x² + 3)² = 9 + 6x² + x⁴
    /// assert_eq!(z.range()?, Bounds::new(D::from(9), D::from(16))?);
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] for disjoint intervals and
    /// [`RealError::Unresolved`] for overlap without proved containment.
    /// Arithmetic limits in range evaluation and substitution propagate.
    #[expect(
        clippy::indexing_slicing,
        reason = "a model has at least two coefficients"
    )]
    pub fn compose(&self, inner: &Self) -> Result<Self, RealError> {
        let range = inner.range()?;
        let (lo, hi) = range.as_bounds();
        let (a, b) = self.domain().as_bounds();
        if hi < a || lo > b {
            return Err(RealError::Domain);
        }
        if lo < a || hi > b {
            return Err(RealError::Unresolved);
        }

        let mut cx = inner.axis.cx;
        let mut delta = inner.clone();
        delta.terms[0] = delta.terms[0].sub_with(&self.axis.center, &mut cx)?;
        let mut p = inner.constant(Decimal::ZERO)?;
        // A nonzero constant in delta lets even high outer powers
        // contribute to low-degree coefficients in the inner variable.
        for c in self.terms.iter().rev() {
            p = p.mul(&delta)?;
            p.terms[0] = p.terms[0].add_with(c, &mut cx)?;
        }
        p.remainder = p.remainder.add_with(&self.remainder, &mut cx)?;
        Ok(p)
    }

    /// Enclose the exponential by a Taylor polynomial in this model.
    /// Add a Lagrange remainder using a certified exponential bound on
    /// the hull of the expansion point and the full argument range.
    ///
    /// # Errors
    ///
    /// Propagates arithmetic and exponential certification limits.
    #[expect(
        clippy::indexing_slicing,
        reason = "a model has at least two coefficients"
    )]
    pub fn exp(&self) -> Result<Self, RealError> {
        let mut cx = self.axis.cx;
        let c = midpoint(&self.terms[0], &mut cx)?;
        let delta = self.sub(&self.constant_interval(c.clone())?)?;
        let one = self.constant(Decimal::ONE)?;
        let mut p = one.clone();
        let n = self.terms.len();
        for k in (1..n).rev() {
            p = delta.mul(&p)?;
            let divisor = Bounds::singleton(Decimal::from(k))?;
            for t in p.terms.iter_mut().chain(core::iter::once(&mut p.remainder)) {
                *t = t.div_with(&divisor, &mut cx)?;
            }
            p = p.add(&one)?;
        }
        p = p.mul(&self.constant_interval(c.exp_with(&mut cx)?)?)?;
        let slope = c.hull(self.range()?).exp_with(&mut cx)?;
        let mut tail = delta.range()?.powi_with(n as i32, &mut cx)?;
        for k in 2..=n {
            tail = tail.div_with(&Bounds::singleton(Decimal::from(k))?, &mut cx)?;
        }
        p.remainder = slope.mul_add_with(&tail, &p.remainder, &mut cx)?;
        Ok(p)
    }
}

/// Enclose `from` + `to` − 2 `center`.
/// Sum the original coordinates before rounding. Separately rounded
/// displacements can lose a small odd moment near symmetry. A span beyond
/// the exact accumulator limit falls back to ordinary interval addition.
fn shifted_sum(
    from: &Decimal,
    to: &Decimal,
    center: &Decimal,
    cx: Context,
) -> Result<Bounds, ConversionError> {
    let mut total = DecimalSum::new();
    let minus = -center;
    for x in [from, to, &minus, &minus] {
        if !x.is_zero() {
            total.push(x)?;
        }
    }
    let lo = total.finish_round(&mut cx.with_rounding(Rounding::Floor));
    let hi = total.finish_round(&mut cx.with_rounding(Rounding::Ceiling));
    Bounds::new(lo, hi)
}

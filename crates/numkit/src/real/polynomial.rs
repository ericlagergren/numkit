//! Arithmetic of finite real polynomials with independent ball coefficients.

use alloc::vec::Vec;

use crate::{
    Ball, Context, ConversionError, Decimal,
    real::{Bounds, RealError, RealSet, SetImage},
};

mod inverse_sines;
mod roots;

mod formal;
pub(super) mod integral;
mod inverse_tangents;
mod quotient;
mod remainder;
mod tangent;

/// A univariate polynomial with real ball coefficients.
/// Supply coefficients in descending powers as for [`RealSet::polynomial_at`].
/// Leading singleton zeros are removed. A leading ball that merely includes
/// zero still contributes to the degree bound. The zero polynomial is empty.
///
/// Each result covers every coefficient of every admissible polynomial.
/// Treating the output coefficients as independent can widen subsequent
/// bounds. Arithmetic uses representable [`Context`] precisions.
///
/// ```
/// use numkit::{Ball, Decimal};
/// use numkit::real::BallPolynomial;
/// let point = |x: i32| Ball::new(Decimal::from(x), Decimal::ZERO);
/// let p = BallPolynomial::new(&[point(1)?, point(0)?, point(-1)?])?;
/// let shifted = p.taylor_shift_at(&point(2)?, 16)?;
/// // (x + 2)² − 1 = x² + 4x + 3.
/// assert_eq!(shifted.coefficients(), &[point(1)?, point(4)?, point(3)?]);
/// # Ok::<(), numkit::real::RealError>(())
/// ```
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct BallPolynomial {
    /// Coefficients in descending powers, with no exact leading zeros.
    coefficients: Vec<Ball<Decimal>>,
}

impl BallPolynomial {
    /// Copy a descending coefficient slice.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] if coefficient storage overflows
    /// capacity.
    pub fn new(coefficients: &[Ball<Decimal>]) -> Result<Self, RealError> {
        let rest = coefficients
            .iter()
            .position(|c| !(c.is_singleton() && c.center().is_zero()))
            .and_then(|start| coefficients.get(start..))
            .unwrap_or(&[]);
        let mut out = Vec::new();
        out.try_reserve_exact(rest.len())
            .map_err(|_| RealError::Limit)?;
        out.extend_from_slice(rest);
        Ok(Self { coefficients: out })
    }

    /// Normalized coefficients in descending powers, suitable for
    /// [`RealSet::polynomial_at`] or [`RealSet::polynomial_derivative_at`].
    pub fn coefficients(&self) -> &[Ball<Decimal>] {
        &self.coefficients
    }

    /// Enclose the full polynomial product.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for invalid precision or if the
    /// product degree overflows supported order limits or storage.
    /// Propagates unrepresentable intermediate or final bounds.
    pub fn mul_at(&self, rhs: &Self, precision: usize) -> Result<Self, RealError> {
        let order = if self.coefficients.is_empty() || rhs.coefficients.is_empty() {
            0
        } else {
            self.degree_bound()
                .checked_add(rhs.degree_bound())
                .ok_or(RealError::Limit)?
        };
        self.mul_truncated_at(rhs, order, precision)
    }

    /// Formal product modulo x^(order + 1). Order zero retains the constant
    /// term. This makes no guarantee about the value of discarded terms.
    /// Use [`Self::truncated_product_on`] for a bound on a specified domain.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for invalid precision, unsupported order,
    /// or coefficient storage that overflows capacity.
    /// Propagates unrepresentable intermediate or final bounds.
    pub fn mul_truncated_at(
        &self,
        rhs: &Self,
        order: usize,
        precision: usize,
    ) -> Result<Self, RealError> {
        let mut cx = context(precision, order)?;
        let a = self.terms(order, &mut cx)?;
        let b = rhs.terms(order, &mut cx)?;
        Self::from_terms(convolve(&a, &b, order, &mut cx)?, &mut cx)
    }

    /// Truncate the product after degree `order` and bound its discarded
    /// terms everywhere in `domain`. Both inputs are finite polynomials.
    /// Any error of an underlying analytic approximation is separate.
    ///
    /// ```
    /// use numkit::{Ball, Decimal};
    /// use numkit::real::{BallPolynomial, Bounds};
    /// let one = Ball::new(Decimal::ONE, Decimal::ZERO)?;
    /// let p = BallPolynomial::new(&[one.clone(), one])?;
    /// let domain = Bounds::new(-Decimal::ONE, Decimal::ONE)?;
    /// let result = p.truncated_product_on(&p, 1, &domain, 16)?;
    /// // (1 + x)² = 1 + 2x + x². The discarded square lies in [0, 1].
    /// assert_eq!(result.tail(), &Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for invalid precision, unsupported order,
    /// or coefficient storage that overflows capacity.
    /// Propagates unrepresentable intermediate or final bounds.
    pub fn truncated_product_on(
        &self,
        rhs: &Self,
        order: usize,
        domain: &Bounds,
        precision: usize,
    ) -> Result<TruncatedProduct, RealError> {
        let mut cx = context(precision, order)?;
        let a = self.all_terms(&mut cx)?;
        let b = rhs.all_terms(&mut cx)?;
        let polynomial = Self::from_terms(convolve(&a, &b, order, &mut cx)?, &mut cx)?;
        let tail = discarded(&a, &b, order, domain, &mut cx)?;
        Ok(TruncatedProduct {
            polynomial,
            tail,
            domain: domain.clone(),
        })
    }

    /// Enclose the coefficients of `self(inner(x))` by polynomial Horner
    /// evaluation. The inner polynomial can have any constant term.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for invalid precision or a product of
    /// degree bounds that overflows supported order limits or storage.
    /// Propagates unrepresentable bounds.
    pub fn compose_at(&self, inner: &Self, precision: usize) -> Result<Self, RealError> {
        let order = self
            .degree_bound()
            .checked_mul(inner.degree_bound())
            .ok_or(RealError::Limit)?;
        let mut cx = context(precision, order)?;
        let argument = inner.all_terms(&mut cx)?;
        let mut result = Vec::new();
        for coefficient in &self.coefficients {
            result = convolve(&result, &argument, order, &mut cx)?;
            let c = coefficient.interval_with(&mut cx)?;
            if let Some(constant) = result.first_mut() {
                *constant = constant.add_with(&c, &mut cx)?;
            } else {
                result.try_reserve(1).map_err(|_| RealError::Limit)?;
                result.push(c);
            }
        }
        Self::from_terms(result, &mut cx)
    }

    /// Enclose the Taylor shift `self(x + shift)`. The coefficient of xᵏ
    /// encloses the k-th derivative at each allowed shift divided by k!.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for invalid precision or storage overflow.
    /// Propagates unrepresentable intermediate or final bounds.
    pub fn taylor_shift_at(
        &self,
        shift: &Ball<Decimal>,
        precision: usize,
    ) -> Result<Self, RealError> {
        let one = Ball::new(Decimal::ONE, Decimal::ZERO)?;
        self.compose_at(&Self::new(&[one, shift.clone()])?, precision)
    }

    /// Largest possible degree. The leading ball may still contain zero.
    const fn degree_bound(&self) -> usize {
        self.coefficients.len().saturating_sub(1)
    }

    /// Coefficients in ascending powers through `order`, as intervals.
    /// Use ascending powers during convolution.
    fn terms(&self, order: usize, cx: &mut Context) -> Result<Vec<Bounds>, RealError> {
        let count = order
            .checked_add(1)
            .ok_or(RealError::Limit)?
            .min(self.coefficients.len());
        let mut out = Vec::new();
        out.try_reserve_exact(count).map_err(|_| RealError::Limit)?;
        for c in self.coefficients.iter().rev().take(count) {
            out.push(c.interval_with(cx)?);
        }
        Ok(out)
    }

    /// All coefficients in ascending powers, as intervals.
    fn all_terms(&self, cx: &mut Context) -> Result<Vec<Bounds>, RealError> {
        self.terms(self.degree_bound(), cx)
    }

    /// Build from ascending powers, dropping exact leading zeros.
    fn from_terms(terms: Vec<Bounds>, cx: &mut Context) -> Result<Self, RealError> {
        let trimmed = terms
            .iter()
            .rposition(|c| !(c.is_singleton() && c.contains_zero()))
            .map_or(0, |last| last + 1);
        let mut coefficients = Vec::new();
        coefficients
            .try_reserve_exact(trimmed)
            .map_err(|_| RealError::Limit)?;
        for c in terms.into_iter().take(trimmed).rev() {
            coefficients.push(Ball::from_interval_with(c, cx)?);
        }
        Ok(Self { coefficients })
    }
}

/// A function enclosed by a polynomial and an additive interval tail on
/// one closed domain. The tail bounds values only. Differentiating the
/// retained polynomial does not account for derivatives of discarded terms.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct TruncatedPolynomial {
    /// The retained terms.
    polynomial: BallPolynomial,
    /// An interval containing every value of the discarded terms.
    tail: Bounds,
    /// Where the tail is valid.
    domain: Bounds,
}

/// A [`TruncatedPolynomial`] enclosing a finite polynomial product.
pub type TruncatedProduct = TruncatedPolynomial;

impl TruncatedPolynomial {
    /// Coefficients of the retained powers, rounded outward.
    pub const fn polynomial(&self) -> &BallPolynomial {
        &self.polynomial
    }

    /// Uniform enclosure for the discarded powers on [`Self::domain`].
    pub const fn tail(&self) -> &Bounds {
        &self.tail
    }

    /// Original domain supplied when bounding the tail.
    pub const fn domain(&self) -> &Bounds {
        &self.domain
    }

    /// Enclose the full function over the original domain. Bound the
    /// retained powers with [`RealSet::polynomial_at`], then add the tail.
    /// More precision here cannot refine the original coefficients or tail.
    ///
    /// # Errors
    ///
    /// Rejects invalid precision and propagates the Bernstein subdivision
    /// work limit and arithmetic errors.
    pub fn bounds_at(&self, precision: usize, depth: u32) -> Result<Bounds, RealError> {
        self.bounds_on(&self.domain, precision, depth)
    }

    /// Restrict the evaluation to a subinterval of [`Self::domain`].
    /// The tail remains the original uniform bound.
    ///
    /// # Errors
    ///
    /// In addition to the errors of [`Self::bounds_at`], returns
    /// [`RealError::Domain`] if the requested domain extends outside
    /// the interval on which the tail was established.
    pub fn bounds_on(
        &self,
        input: &Bounds,
        precision: usize,
        depth: u32,
    ) -> Result<Bounds, RealError> {
        let mut cx = context(precision, 0)?;
        let (lo, hi) = self.domain.as_bounds();
        let (a, b) = input.as_bounds();
        if a < lo || hi < b {
            return Err(RealError::Domain);
        }
        let domain = RealSet::from(input.clone());
        let SetImage::Defined(value) =
            domain.polynomial_at(self.polynomial.coefficients(), precision, depth)?
        else {
            return Err(RealError::Arithmetic(ConversionError::Invalid));
        };
        Ok(value.add_with(&self.tail, &mut cx)?)
    }
}

/// Check the order and precision, then make a context.
/// Require `order + 1` to fit in `i32` for remainder power bounds.
pub(super) fn context(precision: usize, order: usize) -> Result<Context, RealError> {
    if order >= i32::MAX as usize {
        return Err(RealError::Limit);
    }
    Context::new(precision).map_err(|_| RealError::Limit)
}

/// Make a working context with up to 24 guard digits within context capacity.
pub(super) fn guard_context(cx: &Context) -> Result<Context, RealError> {
    Context::new(
        cx.precision()
            .saturating_add(24)
            .min(Context::MAX_PRECISION),
    )
    .map_err(|_| RealError::Limit)
}

/// Multiply ascending coefficients, keeping powers through `order`.
fn convolve(
    a: &[Bounds],
    b: &[Bounds],
    order: usize,
    cx: &mut Context,
) -> Result<Vec<Bounds>, RealError> {
    if a.is_empty() || b.is_empty() {
        return Ok(Vec::new());
    }
    let degree = (a.len() - 1).saturating_add(b.len() - 1).min(order);
    let len = degree.checked_add(1).ok_or(RealError::Limit)?;
    let mut out = Vec::new();
    out.try_reserve_exact(len).map_err(|_| RealError::Limit)?;
    out.resize(len, Bounds::singleton(Decimal::ZERO)?);
    for (i, left) in a.iter().take(len).enumerate() {
        for (slot, right) in out.iter_mut().skip(i).zip(b) {
            *slot = left.mul_add_with(right, slot, cx)?;
        }
    }
    Ok(out)
}

/// Write A_k(x) = a_k + x a_{k+1} + ... and similarly for B_k.
/// With m = order + 1, the discarded product divided formally by x^m
/// is A_m B_0 + sum_{i<m} a_i B_{m-i}. No division by x is needed.
#[expect(
    clippy::indexing_slicing,
    reason = "the loop condition gives i < a.len()"
)]
fn discarded(
    a: &[Bounds],
    b: &[Bounds],
    order: usize,
    domain: &Bounds,
    cx: &mut Context,
) -> Result<Bounds, RealError> {
    let zero = Bounds::singleton(Decimal::ZERO)?;
    let m = order.checked_add(1).ok_or(RealError::Limit)?;
    if a.is_empty()
        || b.is_empty()
        || (a.len() - 1)
            .checked_add(b.len() - 1)
            .is_some_and(|deg| deg <= order)
        || (domain.is_singleton() && domain.contains_zero())
    {
        return Ok(zero);
    }
    let mut suffix = zero.clone();
    let mut sum = zero.clone();
    for (j, right) in b.iter().enumerate().rev() {
        if j.checked_add(a.len()).is_some_and(|sum| sum <= m) {
            break;
        }
        suffix = suffix.mul_add_with(domain, right, cx)?;
        if j == 0 {
            let mut high = zero.clone();
            for left in a.iter().skip(m).rev() {
                high = high.mul_add_with(domain, left, cx)?;
            }
            sum = high.mul_add_with(&suffix, &sum, cx)?;
        } else if let Some(i) = m.checked_sub(j) {
            sum = a[i].mul_add_with(&suffix, &sum, cx)?;
        }
    }
    if sum.is_singleton() && sum.contains_zero() {
        return Ok(zero);
    }
    let power = domain.powi_with(i32::try_from(m).map_err(|_| RealError::Limit)?, cx)?;
    Ok(sum.mul_with(&power, cx)?)
}

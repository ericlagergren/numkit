//! Bernstein range bounds for one measured variable with real ball coefficients.

use alloc::vec::Vec;
use core::mem;

use super::{RealSet, SetImage};
use crate::{
    Ball, ConversionError, FloatContext, Rounding,
    real::{Bounds, RealEndpoint, RealError},
};

impl<T: RealEndpoint> RealSet<T> {
    /// Enclose a polynomial in one measured variable. Supply independent
    /// balls in descending power order, as for [`crate::Polynomial`].
    /// Radius zero represents an exact coefficient. An empty slice gives
    /// the zero polynomial. The result is [`SetImage::Empty`] for an empty
    /// input set and [`SetImage::Defined`] otherwise.
    ///
    /// A Bernstein control hull enforces the same input value across all
    /// powers. Each level of `depth` permits a further bisection in the
    /// Bernstein parameter. The algorithm keeps the intersection with
    /// ancestor bounds and stops early when the two endpoint controls
    /// already span the hull. Use zero for the unsubdivided hull.
    ///
    /// ```
    /// use numkit::{Ball, Decimal};
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// let c = [-1, 1, 0].map(|n| Ball::new(Decimal::from(n), Decimal::ZERO));
    /// let [a, b, c] = c;
    /// let range = x.polynomial_at(&[a?, b?, c?], 16, 1)?;
    /// let exact = Bounds::new(Decimal::ZERO, Decimal::new(25, 2))?;
    /// assert_eq!(range, SetImage::Defined(exact));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for invalid precision, `depth` above 16,
    /// or coefficient storage that overflows capacity. Propagates arithmetic
    /// limits including unrepresentable endpoints.
    pub fn polynomial_at(
        &self,
        coefficients: &[Ball<T>],
        precision: usize,
        depth: u32,
    ) -> Result<SetImage<T>, RealError> {
        self.polynomial(coefficients, precision, depth, false)
    }

    /// Enclose the formal first derivative of the polynomial described
    /// by [`Self::polynomial_at`]. Differentiate the coefficients before
    /// constructing the Bernstein controls. Singleton domains are valid.
    ///
    /// # Errors
    ///
    /// The same limits apply to the supplied polynomial as for
    /// [`Self::polynomial_at`], before differentiation.
    pub fn polynomial_derivative_at(
        &self,
        coefficients: &[Ball<T>],
        precision: usize,
        depth: u32,
    ) -> Result<SetImage<T>, RealError> {
        self.polynomial(coefficients, precision, depth, true)
    }

    /// Enclose a polynomial, or its derivative if `derivative`.
    fn polynomial(
        &self,
        coefficients: &[Ball<T>],
        precision: usize,
        depth: u32,
        derivative: bool,
    ) -> Result<SetImage<T>, RealError> {
        let mut cx = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        if depth > 16 {
            return Err(RealError::Limit);
        }
        if matches!(self, Self::Empty) {
            return Ok(SetImage::Empty);
        }
        let mut terms = Vec::new();
        for (k, ball) in coefficients.iter().rev().enumerate().rev() {
            if derivative && k == 0 {
                break;
            }
            let mut c = ball.interval_with(&mut cx)?;
            if derivative {
                c = c.mul_with(&integer(k)?, &mut cx)?;
            }
            if !terms.is_empty() || !(c.is_singleton() && c.contains_zero()) {
                terms.try_reserve(1).map_err(|_| RealError::Limit)?;
                terms.push(c);
            }
        }
        let Some((first, rest)) = terms.split_first() else {
            return Ok(SetImage::Defined(integer(0)?));
        };
        if rest.is_empty() {
            return Ok(SetImage::Defined(first.clone()));
        }
        let Some(x) = self.bounds(&mut cx)? else {
            return Ok(SetImage::Empty);
        };
        if x.is_singleton() {
            let mut y = first.clone();
            for c in rest {
                y = y.mul_add_with(&x, c, &mut cx)?;
            }
            return Ok(SetImage::Defined(y));
        }
        let (lo, hi) = x.into_bounds();
        let a = Bounds::singleton(lo)?;
        let b = Bounds::singleton(hi)?;
        let mut controls = alloc::vec![first.clone()];
        for c in rest {
            controls = extend(&controls, &a, &b, c, &mut cx)?;
        }
        Ok(SetImage::Defined(range(controls, depth, &cx)?))
    }
}

/// An exact integer.
fn integer<T: RealEndpoint>(n: usize) -> Result<Bounds<T>, ConversionError> {
    Bounds::singleton(T::from(n))
}

/// One Horner step xP+c in the Bernstein basis, with x=(1-t)a+tb.
/// For the new degree d, interior control k is the convex combination
/// (1-k/d)(a P_k+c) + (k/d)(b P_{k-1}+c). Form both weights outward.
fn extend<T: RealEndpoint>(
    controls: &[Bounds<T>],
    a: &Bounds<T>,
    b: &Bounds<T>,
    c: &Bounds<T>,
    cx: &mut T::Context,
) -> Result<Vec<Bounds<T>>, RealError> {
    let d = controls.len();
    let len = d.checked_add(1).ok_or(RealError::Limit)?;
    let degree = integer(d)?;
    let mut next = Vec::new();
    next.try_reserve_exact(len).map_err(|_| RealError::Limit)?;
    let first = controls
        .first()
        .ok_or(RealError::Arithmetic(ConversionError::Invalid))?;
    next.push(first.mul_add_with(a, c, cx)?);
    for (i, (previous, current)) in controls.iter().zip(controls.iter().skip(1)).enumerate() {
        let k = i + 1;
        let left = current.mul_add_with(a, c, cx)?;
        let right = previous.mul_add_with(b, c, cx)?;
        let u = integer(d - k)?.div_with(&degree, cx)?;
        let v = integer(k)?.div_with(&degree, cx)?;
        let sum = left.mul_add_with(&u, &right.mul_with(&v, cx)?, cx)?;
        // The two weights add to one even when their intervals are wide.
        next.push(
            sum.intersection(left.hull(right))
                .ok_or(RealError::Arithmetic(ConversionError::Invalid))?,
        );
    }
    let last = controls
        .last()
        .ok_or(RealError::Arithmetic(ConversionError::Invalid))?;
    next.push(last.mul_add_with(b, c, cx)?);
    Ok(next)
}

/// Bernstein control ranges in order.
type Polygon<T> = Vec<Bounds<T>>;

/// Split the parameter at exactly 1/2. The left and right edges of
/// the de Casteljau triangle are the two child polygons.
fn split<T: RealEndpoint>(
    mut row: Vec<Bounds<T>>,
    cx: &T::Context,
) -> Result<(Polygon<T>, Polygon<T>), RealError> {
    let mut left = Vec::new();
    left.try_reserve_exact(row.len())
        .map_err(|_| RealError::Limit)?;
    let mut right = Vec::new();
    right
        .try_reserve_exact(row.len())
        .map_err(|_| RealError::Limit)?;
    let mut floor = cx.with_rounding(Rounding::Floor);
    let mut ceiling = cx.with_rounding(Rounding::Ceiling);
    while let Some(mut next) = row.pop() {
        right.push(next.clone());
        let Some(first) = row.first() else {
            left.push(next);
            break;
        };
        left.push(first.clone());
        for current in row.iter_mut().rev() {
            let (lo, hi) = current.as_bounds();
            let (a, b) = next.into_bounds();
            let lower = floor.midpoint(&[lo.clone(), a])?;
            let upper = ceiling.midpoint(&[hi.clone(), b])?;
            if !lower.is_finite() || !upper.is_finite() {
                return Err(RealError::Arithmetic(ConversionError::Range));
            }
            next = mem::replace(current, Bounds::new(lower, upper)?);
        }
    }
    right.reverse();
    Ok((left, right))
}

/// Nonnegative Bernstein basis weights sum to one on the unit interval.
fn range<T: RealEndpoint>(
    controls: Vec<Bounds<T>>,
    depth: u32,
    cx: &T::Context,
) -> Result<Bounds<T>, RealError> {
    let first = controls
        .first()
        .ok_or(RealError::Arithmetic(ConversionError::Invalid))?;
    let last = controls
        .last()
        .ok_or(RealError::Arithmetic(ConversionError::Invalid))?;
    let endpoints = first.clone().hull(last.clone());
    let hull = controls
        .iter()
        .cloned()
        .fold(endpoints.clone(), Bounds::hull);
    if depth == 0 || hull == endpoints {
        return Ok(hull);
    }
    let (left, right) = split(controls, cx)?;
    let a = range(left, depth - 1, cx)?;
    let b = range(right, depth - 1, cx)?;
    hull.intersection(a.hull(b))
        .ok_or(RealError::Arithmetic(ConversionError::Invalid))
}

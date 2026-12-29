//! Inverse hyperbolic functions on one measurement.

use alloc::vec::Vec;

use super::{Bounds, RealError, TaylorModel, guard_context, midpoint};
use crate::{
    Context, Decimal, FloatContext,
    real::{Limits, RealEndpoint, adaptive::Meter, endpoint::ElementaryBounds, series},
};

impl<T: RealEndpoint> TaylorModel<T> {
    /// Enclose the inverse hyperbolic tangent on the original seed.
    ///
    /// Use an odd series around zero and directed logarithms farther
    /// away. The full input range must lie strictly inside (−1, 1).
    ///
    /// ```
    /// use numkit::Decimal as D;
    /// use numkit::real::{Bounds, RealError, RealSet};
    ///
    /// let r = D::new(1, 2);
    /// let input = RealSet::from(Bounds::new(-&r, r)?);
    /// let x = input.taylor(3, 24)?.ok_or(RealError::Domain)?;
    /// let error = x.atanh()?.sub(&x)?.range()?;
    /// let limit = D::new(4, 7);
    /// assert!(Bounds::new(-&limit, limit)?.encloses(error));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] if the range misses (−1, 1) and
    /// [`RealError::Unresolved`] if it contains both valid and invalid
    /// points. Propagates arithmetic and point evaluation limits.
    pub fn atanh(&self) -> Result<Self, RealError> {
        Function::Atanh.apply(self)
    }

    /// Enclose the inverse hyperbolic sine on the original seed.
    ///
    /// # Errors
    ///
    /// Propagates arithmetic and point evaluation limits.
    pub fn asinh(&self) -> Result<Self, RealError> {
        Function::Asinh.apply(self)
    }

    /// Enclose the nonnegative inverse hyperbolic cosine.
    ///
    /// If the full range starts at one, the derivative is singular.
    /// Return the whole angle range in the remainder of a zero polynomial.
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] for a range entirely below one
    /// and [`RealError::Unresolved`] for a range containing both valid
    /// and invalid points. Propagates arithmetic and point evaluation limits.
    pub fn acosh(&self) -> Result<Self, RealError> {
        Function::Acosh.apply(self)
    }
}

/// The inverse hyperbolic functions.
#[derive(Clone, Copy)]
enum Function {
    /// Inverse hyperbolic tangent.
    Atanh,
    /// Inverse hyperbolic sine.
    Asinh,
    /// Inverse hyperbolic cosine.
    Acosh,
}

/// An exact integer.
fn point<T: RealEndpoint>(k: usize) -> Result<Bounds<T>, RealError> {
    Ok(Bounds::singleton(T::from(k))?)
}

/// Check that a range lies strictly inside (−1, 1).
fn check_atanh(lo: &Decimal, hi: &Decimal) -> Result<(), RealError> {
    if hi <= &-Decimal::ONE || lo >= &Decimal::ONE {
        return Err(RealError::Domain);
    }
    if lo <= &-Decimal::ONE || hi >= &Decimal::ONE {
        return Err(RealError::Unresolved);
    }
    Ok(())
}

/// Enclose the increasing inverse hyperbolic tangent at both endpoints.
pub(crate) fn atanh_bounds(x: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
    let (lo, hi) = x.as_bounds();
    check_atanh(lo, hi)?;
    let left = Function::Atanh.value(lo, cx)?;
    if x.is_singleton() {
        Ok(left)
    } else {
        Ok(left.hull(Function::Atanh.value(hi, cx)?))
    }
}

impl Function {
    /// Compose this function with a model.
    #[expect(
        clippy::indexing_slicing,
        reason = "a model has at least two coefficients"
    )]
    fn apply<T: RealEndpoint>(self, y: &TaylorModel<T>) -> Result<TaylorModel<T>, RealError> {
        let mut cx = y.axis.cx;
        let mut work = guard_context::<T>(&cx)?;
        let range = y.range()?;
        let (lo, hi) = range.as_bounds();
        match self {
            Self::Atanh => {
                if hi <= &-T::ONE || lo >= &T::ONE {
                    return Err(RealError::Domain);
                }
                if lo <= &-T::ONE || hi >= &T::ONE {
                    return Err(RealError::Unresolved);
                }
            }
            Self::Acosh => {
                if hi < &T::ONE {
                    return Err(RealError::Domain);
                }
                if lo < &T::ONE {
                    return Err(RealError::Unresolved);
                }
                if lo == &T::ONE {
                    let mut p = y.constant(T::ZERO)?;
                    let upper = self.value(hi, &mut work)?;
                    p.remainder = point(0)?.hull(upper).round_with(&mut cx)?;
                    return Ok(p);
                }
            }
            Self::Asinh => {}
        }
        if range.is_singleton() {
            let value = self.value(lo, &mut work)?;
            return y.constant_interval(value.round_with(&mut cx)?);
        }

        let mut a = midpoint(&y.terms[0], &mut cx)?;
        if !range.encloses(a.clone()) {
            a = midpoint(&range, &mut cx)?;
        }
        let center = a.as_bounds().0;
        let constant = self.value(center, &mut work)?;
        let scale = if center.abs() > T::ONE {
            Bounds::singleton(center.abs())?
        } else {
            point(1)?
        };
        // d = (Y − a)/scale with the entire signed input remainder.
        let mut d = y.sub(&y.constant_interval(a.clone())?)?;
        if scale.as_bounds().0 != &T::ONE {
            for t in d.terms.iter_mut().chain(core::iter::once(&mut d.remainder)) {
                *t = t.div_with(&scale, &mut cx)?;
            }
        }
        let m = y.terms.len();
        let coefficients = self.coefficients(&a, &scale, m - 1, &mut work)?;
        let mut p = y.constant(T::ZERO)?;
        for c in coefficients.iter().rev() {
            p.terms[0] = p.terms[0].add_with(c, &mut cx)?;
            p = p.mul(&d)?;
        }
        p.terms[0] = p.terms[0].add_with(&constant, &mut cx)?;

        // The same recurrence on the complete input range encloses
        // the coefficient at every possible Lagrange point.
        let weight = self
            .coefficients(&range, &scale, m, &mut work)?
            .pop()
            .ok_or(RealError::Limit)?;
        let power = d
            .range()?
            .powi_with(i32::try_from(m).map_err(|_| RealError::Limit)?, &mut work)?;
        p.remainder = weight.mul_add_with(&power, &p.remainder, &mut cx)?;
        Ok(p)
    }

    /// Taylor coefficients in t for degrees 1 through `n`.
    /// Let b_k be the coefficient of t^k in the derivative of f(x+s t)
    /// for s = scale, with x ranging over the supplied interval. The
    /// derivative is D(t)^−1 for atanh and D(t)^−1/2 otherwise.
    fn coefficients<T: RealEndpoint>(
        self,
        x: &Bounds<T>,
        scale: &Bounds<T>,
        n: usize,
        cx: &mut T::Context,
    ) -> Result<Vec<Bounds<T>>, RealError> {
        let one = point(1)?;
        let t = x.div_with(scale, cx)?;
        let gap = match self {
            Self::Atanh => one.sub_with(x, cx)?.mul_with(&one.add_with(x, cx)?, cx)?,
            Self::Asinh => {
                let u = one.div_with(scale, cx)?;
                t.square_with(cx)?.add_with(&u.square_with(cx)?, cx)?
            }
            Self::Acosh => {
                let lo = x.sub_with(&one, cx)?.div_with(scale, cx)?;
                let hi = x.add_with(&one, cx)?.div_with(scale, cx)?;
                lo.mul_with(&hi, cx)?
            }
        };
        if gap.as_bounds().0 <= &T::ZERO {
            return Err(RealError::Unresolved);
        }
        let tangent = matches!(self, Self::Atanh);
        let mut previous = point(0)?;
        let mut current = if tangent {
            one.div_with(&gap, cx)?
        } else {
            one.div_with(&gap.sqrt_with(cx)?, cx)?
        };
        let mut result = Vec::new();
        result
            .try_reserve_exact(n)
            .map_err(|_| RealError::Limit)?;
        result.push(current.clone());
        for k in 1..n {
            let (a, b, c) = if tangent {
                (2, 1, 1)
            } else {
                let odd = k
                    .checked_mul(2)
                    .and_then(|v| v.checked_sub(1))
                    .ok_or(RealError::Limit)?;
                (odd, k - 1, k)
            };
            let first = point(a)?.mul_with(&t, cx)?;
            let second = point(b)?.mul_with(&previous, cx)?;
            let denominator = point(c)?.mul_with(&gap, cx)?;
            let numerator = first.mul_add_with(&current, &second, cx)?;
            let next = numerator.div_with(&denominator, cx)?;
            previous = current;
            current = if tangent { next } else { next.try_neg()? };
            result.push(current.div_with(&point(k + 1)?, cx)?);
        }
        Ok(result)
    }

    /// Enclose the function at one point in its domain.
    fn value<T: RealEndpoint>(self, x: &T, cx: &mut T::Context) -> Result<Bounds<T>, RealError> {
        let one = point(1)?;
        let two = point(2)?;
        let t = Bounds::singleton(x.abs())?;
        let y = match self {
            Self::Atanh if x.abs() <= T::from(0.5) => small(t, cx)?,
            Self::Atanh => {
                let hi = one.add_with(&t, cx)?.ln_bounds(cx)?;
                let lo = one.sub_with(&t, cx)?.ln_bounds(cx)?;
                hi.sub_with(&lo, cx)?.div_with(&two, cx)?
            }
            Self::Asinh if x.abs() <= T::ONE => {
                let root = one.add_with(&t.square_with(cx)?, cx)?.sqrt_with(cx)?;
                let half = t.div_with(&one.add_with(&root, cx)?, cx)?;
                small(half, cx)?.mul_with(&two, cx)?
            }
            Self::Acosh if x <= &T::from(1.5) => {
                let ratio = t.sub_with(&one, cx)?.div_with(&t.add_with(&one, cx)?, cx)?;
                small(ratio.sqrt_with(cx)?, cx)?.mul_with(&two, cx)?
            }
            Self::Asinh | Self::Acosh => {
                // Split the log of the product before multiplying by t.
                let square = one.div_with(&t, cx)?.square_with(cx)?;
                let factor = if matches!(self, Self::Asinh) {
                    one.add_with(&square, cx)?
                } else {
                    one.sub_with(&square, cx)?
                };
                let log = one.add_with(&factor.sqrt_with(cx)?, cx)?.ln_bounds(cx)?;
                t.ln_bounds(cx)?.add_with(&log, cx)?
            }
        };
        if x.is_sign_negative() {
            Ok(y.try_neg()?)
        } else {
            Ok(y)
        }
    }
}

/// Real inverse hyperbolic sine on a finite interval.
pub(crate) fn asinh_bounds(x: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
    increasing(Function::Asinh, x, cx)
}

/// Nonnegative inverse hyperbolic cosine, including the value at one.
pub(crate) fn acosh_bounds(x: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
    let (lo, hi) = x.as_bounds();
    if hi < &Decimal::ONE {
        return Err(RealError::Domain);
    }
    if lo < &Decimal::ONE {
        return Err(RealError::Unresolved);
    }
    increasing(Function::Acosh, x, cx)
}

/// Enclose an increasing function from its values at both endpoints.
fn increasing(f: Function, x: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
    let (lo, hi) = x.as_bounds();
    let left = f.value(lo, cx)?;
    if x.is_singleton() {
        Ok(left)
    } else {
        Ok(left.hull(f.value(hi, cx)?))
    }
}

/// Enclose atanh(x) for 0 ≤ x ≤ 1/2.
/// The input is nonnegative. Direct atanh stops at 1/2. For asinh,
/// t ≤ 1 and the denominator is at least 2. For acosh, the radicand
/// is at most (1/2)/2. Clip rounding excess by these exact inequalities.
fn small<T: RealEndpoint>(x: Bounds<T>, cx: &mut T::Context) -> Result<Bounds<T>, RealError> {
    let domain = Bounds::new(T::ZERO, T::from(0.5))?;
    let x = x.intersection(domain).ok_or(RealError::Unresolved)?;
    let mut meter = Meter::new(Limits::new(cx.precision()));
    series::odd_series(&x, false, cx, &mut meter)
}

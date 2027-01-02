//! Principal arctangent by a scaled derivative recurrence.

use alloc::vec::Vec;

use super::{Bounds, RealError, TaylorModel, guard_context, midpoint};
use crate::{
    FloatContext,
    real::{Limits, RealEndpoint, adaptive::Meter, series::Inverse},
};

impl<T: RealEndpoint> TaylorModel<T> {
    /// Enclose the principal arctangent in radians on the original seed.
    ///
    /// The model is valid across zero and for displacements outside the
    /// convergence disk of the infinite series. A finite derivative identity
    /// bounds the omitted terms. For expansion points larger than one in
    /// magnitude, relative displacements avoid squaring the expansion point.
    ///
    /// ```
    /// use numkit::Decimal as D;
    /// use numkit::real::{Bounds, RealError, RealSet};
    ///
    /// let r = D::new(1, 1);
    /// let input = RealSet::from(Bounds::new(-&r, r)?);
    /// let x = input.taylor(3, 20)?.ok_or(RealError::Domain)?;
    /// let error = x.atan()?.sub(&x)?.range()?;
    /// let limit = D::new(4, 4);
    /// assert!(Bounds::new(-&limit, limit)?.encloses(error));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Propagates arithmetic and point evaluation limits. Wide domains
    /// can still exceed the range of the displacement powers.
    #[expect(
        clippy::indexing_slicing,
        reason = "a model has at least two coefficients"
    )]
    pub fn atan(&self) -> Result<Self, RealError> {
        let mut cx = self.axis.cx;
        let mut work = guard_context::<T>(&cx)?;
        let mut meter = Meter::new(Limits::new(work.precision()));
        let a = midpoint(&self.terms[0], &mut cx)?;
        let relative = a.as_bounds().0.abs() > T::ONE;
        let mut d = self.try_clone()?;
        if relative {
            // d = Y/a − 1, including every contribution to Y.
            for t in d.terms.iter_mut().chain(core::iter::once(&mut d.remainder)) {
                *t = t.div_with(&a, &mut cx)?;
            }
            d.terms[0] = d.terms[0].sub_with(&Bounds::singleton(T::ONE)?, &mut cx)?;
        } else {
            d.terms[0] = d.terms[0].sub_with(&a, &mut cx)?;
        }

        let m = self.terms.len();
        let angle = Inverse::Atan.enclose(&a, &mut work, &mut meter)?;
        let mut p = self.constant(T::ZERO)?;
        for c in coefficients(&a, relative, m, &mut work)?.iter().rev() {
            p.terms[0] = p.terms[0].add_with(c, &mut cx)?;
            p = p.mul(&d)?;
        }
        p.terms[0] = p.terms[0].add_with(&angle, &mut cx)?;

        let error = tail(&a, relative, &d.range()?, m, &mut work)?;
        let signs = Bounds::new(-T::ONE, T::ONE)?;
        p.remainder = signs.mul_add_with(&error, &p.remainder, &mut cx)?;
        Ok(p)
    }
}

/// Taylor coefficients of degrees one through `m` − 1 at `a`.
/// Write atan(a + s t) = atan(a) + sum c_k t^k locally. Comparing
/// coefficients in (1 + (a+s t)²) f'(t) = s gives a two-term recurrence
/// for b_k = k c_k, starting from b_0 = 0 and b_1 = s/(1+a²).
fn coefficients<T: RealEndpoint>(
    a: &Bounds<T>,
    relative: bool,
    m: usize,
    cx: &mut T::Context,
) -> Result<Vec<Bounds<T>>, RealError> {
    let one = Bounds::singleton(T::ONE)?;
    let u = if relative {
        one.div_with(a, cx)?
    } else {
        a.clone()
    };
    let q = one.div_with(&one.add_with(&u.square_with(cx)?, cx)?, cx)?;
    // s = 1 or a. In both coordinates q = s²/(1+a²).
    let mut current = if relative {
        u.mul_with(&q, cx)?
    } else {
        q.clone()
    };
    let mut previous = Bounds::singleton(T::ZERO)?;
    let second = q.try_neg()?;
    let mut first = second.add_with(&second, cx)?;
    if !relative {
        first = first.mul_with(a, cx)?;
    }
    let mut result = Vec::new();
    result
        .try_reserve_exact(m - 1)
        .map_err(|_| RealError::Limit)?;
    for k in 1..m {
        result.push(current.div_with(&Bounds::singleton(T::from(k))?, cx)?);
        if k + 1 < m {
            let older = second.mul_with(&previous, cx)?;
            let next = first.mul_add_with(&current, &older, cx)?;
            previous = current;
            current = next;
        }
    }
    Ok(result)
}

/// Bound the error after degree `m` − 1.
/// Expand each 1/(a ± i + s t) in the derivative by the finite geometric
/// identity. Since |s/(a ± i)| ≤ 1, the omitted derivative is bounded by
/// |s| |t|^(m−1) / |a + s t ± i|. Integrate from 0 to d, in either direction.
/// The caller symmetrizes the result to cover both signs of the error.
fn tail<T: RealEndpoint>(
    a: &Bounds<T>,
    relative: bool,
    d: &Bounds<T>,
    m: usize,
    cx: &mut T::Context,
) -> Result<Bounds<T>, RealError> {
    let divisor = Bounds::singleton(T::from(m))?;
    let integral = d
        .powi_with(i32::try_from(m).map_err(|_| RealError::Limit)?, cx)?
        .div_with(&divisor, cx)?;
    if !relative {
        return Ok(integral);
    }
    let scale = Bounds::singleton(a.as_bounds().0.abs())?;
    let one = Bounds::singleton(T::ONE)?;
    let path = one.clone().hull(one.add_with(d, cx)?);
    let (lower, _) = path.into_bounds();
    // |a + a t ± i| ≥ max(1, |a| (1+t)). If the path can reach
    // zero, including by outward rounding, keep the universal |a| bound.
    let reciprocal = one.div_with(&scale, cx)?;
    if &lower > reciprocal.as_bounds().1 {
        Ok(integral.div_with(&Bounds::singleton(lower)?, cx)?)
    } else {
        Ok(integral.mul_with(&scale, cx)?)
    }
}

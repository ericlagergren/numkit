//! Local real Weierstrass ℘ with independent measured invariants.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

/// At most 7 × 1024 decimal digits in an exact scaled-domain product.
const DIGITS: usize = 1024;

/// Preserve precise interval endpoints and singleton balls, especially
/// when cancellation of the first Laurent terms is exact.
fn project(x: &RealSet, work: Context) -> Result<Bounds, RealError> {
    match x {
        RealSet::Empty => Err(RealError::Domain),
        RealSet::Interval(i) => Ok(i.clone()),
        RealSet::Ball(b) if b.is_singleton() => Ok(Bounds::singleton(b.center().clone())?),
        RealSet::Ball(b) => {
            let lo = work
                .with_rounding(Rounding::Floor)
                .sub(b.center(), b.radius());
            let hi = work
                .with_rounding(Rounding::Ceiling)
                .add(b.center(), b.radius());
            if !lo.is_finite() || !hi.is_finite() {
                return Err(RealError::Limit);
            }
            Ok(Bounds::new(lo, hi)?)
        }
    }
}

/// Order endpoints by distance to the origin. For a set containing
/// zero the nearer endpoint is never used to bound the maximum.
fn radial(x: &Bounds) -> (&Decimal, &Decimal) {
    let (a, b) = x.as_bounds();
    if a.total_cmp_abs(b).is_gt() {
        (b, a)
    } else {
        (a, b)
    }
}

/// Require |g x^k| ≤ 4. For nonzero inputs the product lies in
/// [10^e, 10^(e+k+1)). Near the boundary compare the exact product.
fn check(x: &Decimal, g: &Decimal, k: u32) -> Result<(), RealError> {
    if g.is_zero() {
        return Ok(());
    }
    let e = i128::from(g.adjusted()) + i128::from(k) * i128::from(x.adjusted());
    if e < -i128::from(k) {
        return Ok(());
    }
    if e > 0 || x.precision() > DIGITS || g.precision() > DIGITS {
        return Err(RealError::Limit);
    }
    let exponent = i128::from(g.exponent()) + i128::from(k) * i128::from(x.exponent());
    let exponent = i64::try_from(exponent).map_err(|_| RealError::Limit)?;
    let coefficient = x.coefficient().pow(k) * g.coefficient();
    if Decimal::from_parts(false, coefficient, exponent)? > Decimal::from(4) {
        return Err(RealError::Limit);
    }
    Ok(())
}

/// The scalar kernel bounds a Laurent remainder and applies directed
/// duplication. Two zero invariants use the reciprocal square directly.
fn endpoint(
    x: &Decimal,
    g2: &Decimal,
    g3: &Decimal,
    mut out: Context,
) -> Result<Decimal, RealError> {
    let y = out.weierstrass_p(x, g2, g3);
    if !y.is_finite() || out.status().contains(Status::OVERFLOW) {
        return Err(RealError::Limit);
    }
    Ok(y)
}

impl RealSet {
    /// Enclose real ℘(x; g₂, g₃) over three independent measurements.
    /// The local work window requires |g₂ x⁴| ≤ 4 and |g₃ x⁶| ≤ 4
    /// throughout the box. The only pole there is the double pole at
    /// zero. A measurement containing zero and a nonzero point gives
    /// a ray unbounded above.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(Decimal::from(-2), Decimal::ONE)?);
    /// let z = RealSet::from(Bounds::singleton(Decimal::ZERO)?);
    /// // With both invariants zero the function is 1/x².
    /// let ray = PartialRange::AtLeast(Decimal::new(25, 2));
    /// assert_eq!(x.weierstrass_p_at(&z, &z, 8)?, SetImage::Partial(ray));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Supports 1 through 96 digits. Each ambiguous scaled-domain
    /// comparison permits 1024 coefficient digits per operand.
    /// Unsupported work, scalar failure and overflow give [`RealError::Limit`].
    /// A zero introduced only by projection gives [`RealError::Unresolved`].
    /// Arithmetic errors propagate.
    pub fn weierstrass_p_at(
        &self,
        g2: &Self,
        g3: &Self,
        precision: usize,
    ) -> Result<SetImage, RealError> {
        if !(1..=96).contains(&precision) {
            return Err(RealError::Limit);
        }
        if [self, g2, g3].iter().any(|v| matches!(v, Self::Empty)) {
            return Ok(SetImage::Empty);
        }
        let work = Context::new(precision + 24).map_err(|_| RealError::Limit)?;
        let x = project(self, work)?;
        let (near, far) = radial(&x);
        if far.is_zero() {
            return Ok(SetImage::Undefined);
        }
        let pole = self.contains_zero();
        if x.contains_zero() && !pole {
            return Err(RealError::Unresolved);
        }
        let a = project(g2, work)?;
        let b = project(g3, work)?;
        // The corner with largest scaled magnitude can differ from
        // both corners that attain the range endpoints.
        check(far, radial(&a).1, 4)?;
        check(far, radial(&b).1, 6)?;
        let (al, ah) = a.as_bounds();
        let (bl, bh) = b.as_bounds();
        let out = Context::new(precision).map_err(|_| RealError::Limit)?;
        // Laurent coefficient majorants give strict decrease with
        // |x| and increase with each invariant in this work window.
        let lo = endpoint(far, al, bl, out.with_rounding(Rounding::Floor))?;
        if pole {
            return Ok(SetImage::Partial(PartialRange::AtLeast(lo)));
        }
        let hi = endpoint(near, ah, bh, out.with_rounding(Rounding::Ceiling))?;
        Ok(SetImage::Defined(Bounds::new(lo, hi)?))
    }
}

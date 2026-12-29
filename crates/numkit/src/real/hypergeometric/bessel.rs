//! Measured integer-order Bessel functions of the first kind.

use crate::{
    Context, Decimal,
    real::{Bounds, RealError, RealSet, SetImage},
};

/// Work with one sign of x so that successive powers retain parity.
/// An interval on the negative side contributes a negative prefactor
/// exactly for odd order. The normalized J series can have either sign.
fn branch(x: &Bounds, m: u32, modified: bool, work: &mut Context) -> Result<Bounds, RealError> {
    let four = Bounds::singleton(Decimal::from(4))?;
    let t = x.square_with(work)?.div_with(&four, work)?;
    if *t.as_bounds().1 > super::LIMIT {
        return Err(RealError::Limit);
    }
    let arg = if modified { t } else { t.try_neg()? };
    let series = super::side(&arg, u64::from(m) + 1, work)?;
    let mut scale = Bounds::singleton(Decimal::ONE)?;
    for j in 1..=m {
        let divisor = Bounds::singleton(Decimal::from(2 * j))?;
        let step = x.div_with(&divisor, work)?;
        scale = scale.mul_with(&step, work)?;
    }
    let image = scale.mul_with(&series, work)?;
    if modified {
        return Ok(image);
    }
    // J_m(x) is a Fourier coefficient of exp(i x sin θ), of modulus one.
    let unit = Bounds::new(-Decimal::ONE, Decimal::ONE)?;
    image.intersection(unit).ok_or(RealError::Unresolved)
}

impl RealSet {
    /// Enclose the Bessel function Jₙ(x) over an interval or ball.
    /// Both the order and the measured argument can be negative.
    /// The result includes interior extrema even for oscillatory inputs.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::singleton(Decimal::ZERO)?);
    /// let one = Bounds::singleton(Decimal::ONE)?;
    /// assert_eq!(x.bessel_j_at(0, 16)?, SetImage::Defined(one));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires |n| ≤ 256, |x| ≤ 16 and 1 through 256 output digits.
    /// Exceeding a work bound gives [`RealError::Limit`]. Decimal
    /// arithmetic and series errors propagate.
    pub fn bessel_j_at(&self, n: i32, precision: usize) -> Result<SetImage, RealError> {
        self.bessel(n, precision, false)
    }

    /// Enclose the modified Bessel function Iₙ(x) of the first kind.
    /// Negative orders have the same value as positive orders. Negative
    /// arguments reverse the sign for odd orders.
    ///
    /// # Errors
    ///
    /// The work limits and errors are the same as for [`Self::bessel_j_at`].
    pub fn bessel_i_at(&self, n: i32, precision: usize) -> Result<SetImage, RealError> {
        self.bessel(n, precision, true)
    }

    /// Evaluate at the absolute order, then correct J for negative order.
    fn bessel(&self, n: i32, precision: usize, modified: bool) -> Result<SetImage, RealError> {
        let m = n.unsigned_abs();
        if m > 256 || !(1..=256).contains(&precision) {
            return Err(RealError::Limit);
        }
        let mut work = Context::new(precision + 24).map_err(|_| RealError::Limit)?;
        let Some(x) = super::argument(self, &Decimal::from(16), &mut work)? else {
            return Ok(SetImage::Empty);
        };
        let (lo, hi) = x.as_bounds();
        let mut image = if *lo < Decimal::ZERO && *hi > Decimal::ZERO {
            let left = Bounds::new(lo.clone(), Decimal::ZERO)?;
            let right = Bounds::new(Decimal::ZERO, hi.clone())?;
            let negative = branch(&left, m, modified, &mut work)?;
            negative.hull(branch(&right, m, modified, &mut work)?)
        } else {
            branch(&x, m, modified, &mut work)?
        };
        if !modified && n < 0 && !m.is_multiple_of(2) {
            image = image.try_neg()?;
        }
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        Ok(SetImage::Defined(image.round_with(&mut out)?))
    }
}

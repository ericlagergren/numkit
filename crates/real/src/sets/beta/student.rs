//! Standard Student t probabilities for even degrees of freedom.

use numkit::{Context, Decimal, Rounding};

use crate::{Bounds, RealError, RealSet, SetImage};

/// Return large and small beta coordinates for x = |t|. Use a scaled
/// square root above one. The smaller coordinate uses the conjugate
/// identity to avoid subtracting two nearly equal numbers.
fn coordinates(x: Decimal, df: u32, cx: &mut Context) -> Result<(Bounds, Bounds), RealError> {
    let nu = Bounds::singleton(Decimal::from(df))?;
    let arg = Bounds::singleton(x)?;
    let (v, r) = if *arg.as_bounds().0 > Decimal::ONE {
        let r = nu.div_with(&arg, cx)?.div_with(&arg, cx)?;
        (Bounds::singleton(Decimal::ONE)?, r)
    } else {
        (arg, nu)
    };
    let root = v.square_with(cx)?.add_with(&r, cx)?.sqrt_with(cx)?;
    let plus = root.add_with(&v, cx)?;
    let double = root.add_with(&root, cx)?;
    let large = plus.div_with(&double, cx)?;
    let small = r.div_with(&double.mul_with(&plus, cx)?, cx)?;
    Ok((large, small))
}

/// Use the opposite tail at negative t. At zero both probabilities
/// are exactly one half, independent of the degrees of freedom.
fn student_endpoint(
    t: &Decimal,
    df: u32,
    upper: bool,
    mut cx: Context,
) -> Result<Decimal, RealError> {
    if t.is_zero() {
        return Ok(Decimal::new(5, 1));
    }
    let (large, small) = coordinates(t.abs(), df, &mut cx)?;
    let (z, w) = if cx.rounding == Rounding::Floor {
        (large.into_bounds().0, small.into_bounds().0)
    } else {
        (large.into_bounds().1, small.into_bounds().1)
    };
    let reverse = upper ^ (*t < Decimal::ZERO);
    super::probability(z, w, df / 2, df / 2, reverse, cx)
}

impl RealSet {
    /// Enclose the standard Student t cumulative probability Pr(T ≤ t)
    /// over all measured t, with fixed positive even degrees of freedom.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit_real::{Bounds, RealSet, SetImage};
    /// let t = RealSet::from(Bounds::singleton(Decimal::ZERO)?);
    /// let half = Bounds::singleton(Decimal::new(5, 1))?;
    /// assert_eq!(t.student_t_cdf_at(64, 8)?, SetImage::Defined(half));
    /// # Ok::<(), numkit_real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Zero degrees of freedom gives [`RealError::Domain`]. Odd degrees
    /// of freedom, more than 64 degrees of freedom or precision outside
    /// 1 through 4,096 digits give [`RealError::Limit`]. Arithmetic
    /// errors propagate.
    pub fn student_t_cdf_at(&self, df: u32, precision: usize) -> Result<SetImage, RealError> {
        self.student_t_probability(df, precision, false)
    }

    /// Enclose the strict Student t survival probability Pr(T > t).
    /// Evaluate the small tail directly even when the other tail
    /// rounds to one.
    ///
    /// # Errors
    ///
    /// The same limits apply as for [`Self::student_t_cdf_at`].
    pub fn student_t_sf_at(&self, df: u32, precision: usize) -> Result<SetImage, RealError> {
        self.student_t_probability(df, precision, true)
    }

    /// Cumulative probability increases and survival decreases over
    /// the entire real line. Use outward measurement endpoints.
    fn student_t_probability(
        &self,
        df: u32,
        precision: usize,
        upper: bool,
    ) -> Result<SetImage, RealError> {
        if df == 0 {
            return Err(RealError::Domain);
        }
        if !df.is_multiple_of(2) || df > 64 || !(1..=4096).contains(&precision) {
            return Err(RealError::Limit);
        }
        let mut work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
        let Some(x) = self.bounds(&mut work)? else {
            return Ok(SetImage::Empty);
        };
        let (lo, hi) = x.as_bounds();
        let (left, right) = if upper { (hi, lo) } else { (lo, hi) };
        work.clear_status();
        let low = student_endpoint(left, df, upper, work.with_rounding(Rounding::Floor))?;
        let high = student_endpoint(right, df, upper, work.with_rounding(Rounding::Ceiling))?;
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let range = Bounds::new(low, high)?.round_with(&mut out)?;
        Ok(SetImage::Defined(range))
    }
}

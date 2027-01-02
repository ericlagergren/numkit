//! Standard Student t probabilities for integer degrees of freedom.

use crate::{
    Context, Decimal, Rounding,
    real::{Bounds, RealError, RealSet, SetImage},
};

pub(super) mod odd;

/// Ratio v² : r = x² : ν without ever squaring a large input.
pub(super) fn scaled(x: Decimal, df: u32, cx: &mut Context) -> Result<(Bounds, Bounds), RealError> {
    let nu = Bounds::singleton(Decimal::from(df))?;
    let arg = Bounds::singleton(x)?;
    let (v, r) = if *arg.as_bounds().0 > Decimal::ONE {
        let r = nu.div_with(&arg, cx)?.div_with(&arg, cx)?;
        (Bounds::singleton(Decimal::ONE)?, r)
    } else {
        (arg, nu)
    };
    Ok((v, r))
}

/// C_m = choose(2m,m) / 4^m. Here m ≤ 32.
pub(super) fn cosine_factor(m: u32, cx: &mut Context) -> Result<Bounds, RealError> {
    let numerator = Bounds::singleton(Decimal::from(super::choose(2 * m, m)))?;
    let denominator = Bounds::singleton(Decimal::from(4u128.pow(m)))?;
    Ok(numerator.div_with(&denominator, cx)?)
}

/// Return large and small beta coordinates for x = |t|. Use a scaled
/// square root above one. The smaller coordinate uses the conjugate
/// identity to avoid subtracting two nearly equal numbers.
fn coordinates(x: Decimal, df: u32, cx: &mut Context) -> Result<(Bounds, Bounds), RealError> {
    let (v, r) = scaled(x, df, cx)?;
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
    /// over all measured t, with fixed positive integer degrees of freedom.
    /// Even degrees use a finite beta sum. Odd degrees use a cosine
    /// integral near the origin and a direct positive series in the tails.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let t = RealSet::from(Bounds::singleton(Decimal::ZERO)?);
    /// let half = Bounds::singleton(Decimal::new(5, 1))?;
    /// assert_eq!(t.student_t_cdf_at(64, 8)?, SetImage::Defined(half));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Zero degrees of freedom gives [`RealError::Domain`]. More than
    /// 64 degrees of freedom or precision outside 1 through 4,096 digits
    /// (1 through 256 for odd degrees) gives [`RealError::Limit`].
    /// Arithmetic errors propagate.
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
        let even = df.is_multiple_of(2);
        let (limit, guard) = if even { (4096, 16) } else { (256, 32) };
        if df > 64 || !(1..=limit).contains(&precision) {
            return Err(RealError::Limit);
        }
        let mut work = Context::new(precision + guard).map_err(|_| RealError::Limit)?;
        let Some(x) = self.bounds(&mut work)? else {
            return Ok(SetImage::Empty);
        };
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        if !even {
            let range = odd::bounds(&x, df, upper, &mut work)?;
            return Ok(SetImage::Defined(range.round_with(&mut out)?));
        }
        let (lo, hi) = x.as_bounds();
        let (left, right) = if upper { (hi, lo) } else { (lo, hi) };
        work.clear_status();
        let low = student_endpoint(left, df, upper, work.with_rounding(Rounding::Floor))?;
        let high = student_endpoint(right, df, upper, work.with_rounding(Rounding::Ceiling))?;
        let range = Bounds::new(low, high)?.round_with(&mut out)?;
        Ok(SetImage::Defined(range))
    }
}

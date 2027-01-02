//! Measured generalized hypergeometric series with bounded integer parameters.

use crate::{
    Context, Decimal, Rounding,
    real::{Bounds, RealError, RealSet, SetImage},
};

/// Validated parameters and the first terminating degree, if any.
struct Series<'a> {
    /// Numerator parameters.
    top: &'a [i32],
    /// Denominator parameters.
    bottom: &'a [i32],
    /// Last nonzero degree of a terminating series.
    degree: Option<i64>,
}

impl<'a> Series<'a> {
    /// Check the lengths before inspecting any parameters. Reject lower
    /// poles even when a terminating numerator would hide the division.
    fn new(top: &'a [i32], bottom: &'a [i32]) -> Result<Self, RealError> {
        if top.len() > 4 || bottom.len() > 4 {
            return Err(RealError::Limit);
        }
        if bottom.iter().any(|&b| b <= 0) {
            return Err(RealError::Domain);
        }
        if top.iter().any(|a| !(-64..=16).contains(a)) || bottom.iter().any(|&b| b > 16) {
            return Err(RealError::Limit);
        }
        let degree = top
            .iter()
            .filter(|&&a| a <= 0)
            .map(|&a| -i64::from(a))
            .min();
        if degree.is_none() && top.len() > bottom.len() + 1 {
            return Err(RealError::Limit);
        }
        Ok(Self {
            top,
            bottom,
            degree,
        })
    }

    /// Finite polynomials need no restriction from the ratio test.
    fn limit(&self) -> Decimal {
        if self.degree.is_none() && self.top.len() > self.bottom.len() {
            super::THREE_QUARTERS
        } else {
            Decimal::from(16)
        }
    }

    /// Exact factors from term j−1 to term j, excluding the argument.
    /// At j ≤ 4122 there are at most five factors of magnitude ≤ 4137,
    /// including the factorial step, so both products fit in i64.
    fn factors(&self, j: i64) -> (Decimal, Decimal) {
        let step = |product: i64, &a: &i32| product * (i64::from(a) + j - 1);
        let n = self.top.iter().fold(1, step);
        let d = self.bottom.iter().fold(j, step);
        (Decimal::from(n), Decimal::from(d))
    }

    /// Degree to evaluate and uniform absolute tail bound on |x| ≤ r.
    /// For k ≥ 96 pair each upper factor with one lower factor or k+1.
    /// Each pair costs ≤ 112/97. At p ≤ q one denominator remains,
    /// so both (16/97)(112/97)^4 and (1/4)(112/97)^4 bound their
    /// respective successive ratios strictly below one half. For larger
    /// p = q+1 arguments use (3/4)(400/385)^4 < 7/8 after k ≥ 384.
    fn truncate(&self, r: &Decimal, work: &Context) -> Result<(i64, Decimal), RealError> {
        if let Some(degree) = self.degree {
            return Ok((degree, Decimal::ZERO));
        }
        let mut up = work.with_rounding(Rounding::Ceiling);
        let places = work.precision() - 96;
        let target = Decimal::new(1, places as i32);
        let (start, factor) = if self.top.len() > self.bottom.len() && *r > Decimal::new(25, 2) {
            (384, 8)
        } else {
            (96, 2)
        };
        let mut term = Decimal::ONE;
        for j in 1..=i64::from(super::series_steps(places)) {
            let (n, d) = self.factors(j);
            let product = up.mul(&term, r);
            term = up.mul_div(&product, &n, &d);
            if !term.is_finite() || term.is_zero() {
                return Err(RealError::Limit);
            }
            if j >= start && term <= target {
                return Ok((j - 1, up.mul(&term, &Decimal::from(factor))));
            }
        }
        Err(RealError::Limit)
    }

    /// Interval Horner evaluation on one side of zero. Negative numerator
    /// factors reverse the endpoints in the terminating case.
    fn side(&self, x: &Bounds, work: &mut Context) -> Result<Bounds, RealError> {
        let (lo, hi) = x.as_bounds();
        let r = if *hi <= Decimal::ZERO {
            lo.abs()
        } else {
            hi.clone()
        };
        let one = Bounds::singleton(Decimal::ONE)?;
        if r.is_zero() {
            return Ok(one);
        }
        let (degree, error) = self.truncate(&r, work)?;
        let mut down = work.with_rounding(Rounding::Floor);
        let mut up = work.with_rounding(Rounding::Ceiling);
        let mut sum = one.clone();
        for j in (1..=degree).rev() {
            let (n, d) = self.factors(j);
            let (lo, hi) = sum.as_bounds();
            let (l, h) = if n.is_sign_negative() {
                (hi, lo)
            } else {
                (lo, hi)
            };
            let scaled = Bounds::new(down.mul_div(l, &n, &d), up.mul_div(h, &n, &d))?;
            sum = scaled.mul_add_with(x, &one, work)?;
        }
        if error.is_zero() {
            return Ok(sum);
        }
        Ok(sum.add_with(&Bounds::new(-&error, error)?, work)?)
    }
}

impl RealSet {
    /// Enclose the generalized hypergeometric series pFq(top; bottom; x)
    /// over the whole measurement. The first terminating upper parameter
    /// fixes the polynomial degree. Otherwise the series uses a geometric
    /// bound on its omitted terms. Wide inputs and cancellation can give
    /// wide results even at high precision.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::singleton(Decimal::new(5, 1))?);
    /// // ₁F₀(−2; ; x) = (1 − x)²
    /// let quarter = Bounds::singleton(Decimal::new(25, 2))?;
    /// assert_eq!(x.hyp_pfq_at(&[-2], &[], 16)?, SetImage::Defined(quarter));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Nonpositive lower parameters give [`RealError::Domain`], even in
    /// a polynomial. Each list may contain up to four integers, upper
    /// in −64..=16 and lower in 1..=16. Terminating series and p ≤ q
    /// require |x| ≤ 16. Other nonterminating series require p = q+1
    /// and |x| ≤ 3/4. Uses 1 through 256 output digits, 128 guard digits
    /// and at most 9 × (digits + 202) steps per side. Unsupported work gives
    /// [`RealError::Limit`]. Decimal arithmetic failures propagate.
    pub fn hyp_pfq_at(
        &self,
        top: &[i32],
        bottom: &[i32],
        precision: usize,
    ) -> Result<SetImage, RealError> {
        let series = Series::new(top, bottom)?;
        if !(1..=256).contains(&precision) {
            return Err(RealError::Limit);
        }
        let mut work = Context::new(precision + 128).map_err(|_| RealError::Limit)?;
        let Some(x) = super::argument(self, &series.limit(), &mut work)? else {
            return Ok(SetImage::Empty);
        };
        let (lo, hi) = x.as_bounds();
        let range = if *lo < Decimal::ZERO && *hi > Decimal::ZERO {
            let left = Bounds::new(lo.clone(), Decimal::ZERO)?;
            let right = Bounds::new(Decimal::ZERO, hi.clone())?;
            series
                .side(&left, &mut work)?
                .hull(series.side(&right, &mut work)?)
        } else {
            series.side(&x, &mut work)?
        };
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        Ok(SetImage::Defined(range.round_with(&mut out)?))
    }
}

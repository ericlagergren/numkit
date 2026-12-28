//! Direct positive sums for half-integer gamma probabilities.

use crate::{
    Context, Decimal, Status,
    real::{Bounds, Limits, PartialRange, RealError, RealSet, SetImage, adaptive::Meter, series},
};

/// At s = n + 1/2, P is the sum of t_j for j ≥ n and Q is
/// erfc(√x) plus t_j for j < n, with t_j = exp(−x) x^(j+1/2) / Γ(j+3/2).
/// Inverse probes beyond 64 use only the finite Q recurrence and
/// a Mills ratio for the erfc term. The forward work limit stays 64.
pub(super) fn endpoint(
    x: &Decimal,
    n: u32,
    upper: bool,
    cx: &mut Context,
) -> Result<Bounds, RealError> {
    if x.is_zero() {
        let value = if upper { Decimal::ONE } else { Decimal::ZERO };
        return Ok(Bounds::singleton(value)?);
    }
    let arg = Bounds::singleton(x.clone())?;
    let root = arg.sqrt_with(cx)?;
    let large = *x > Decimal::from(64);
    let via_q = upper || large;
    let mut sum = if upper && !large {
        let image = RealSet::from(root.clone()).erfc_at(cx.precision())?;
        let SetImage::Defined(q) = image else {
            return Err(RealError::Unresolved);
        };
        if n == 0 {
            return Ok(q);
        }
        q
    } else {
        Bounds::singleton(Decimal::ZERO)?
    };
    let mut meter = Meter::new(Limits::new(cx.precision()));
    let sqrt_pi = series::pi(cx, &mut meter)?.sqrt_with(cx)?;
    let weight = arg.clone().try_neg()?.exp_with(cx)?;
    if large {
        // erfc(√x) = 2 SF_normal(√(2x))
        //          = √2 exp(−x) M(√(2x)) / √π.
        let z = arg.add_with(&arg, cx)?.sqrt_with(cx)?;
        let ratio = crate::real::erf::mills_ratio(&z, cx, &mut meter)?;
        let sqrt_two = Bounds::singleton(Decimal::from(2))?.sqrt_with(cx)?;
        sum = weight
            .mul_with(&ratio, cx)?
            .mul_with(&sqrt_two, cx)?
            .div_with(&sqrt_pi, cx)?;
    }
    let mut term = root
        .add_with(&root, cx)?
        .mul_with(&weight, cx)?
        .div_with(&sqrt_pi, cx)?;
    let w = cx.precision() as u32;
    let steps = if via_q { n } else { 128 + 4 * w };
    for j in 0..steps {
        if j != 0 {
            let divisor = Decimal::new(i128::from(10 * j + 5), 1);
            let product = term.mul_with(&arg, cx)?;
            term = product.div_with(&Bounds::singleton(divisor)?, cx)?;
        }
        if !via_q && j < n {
            continue;
        }
        // For j ≥ 127 every subsequent ratio is at most 64/128.5.
        // The stopping tests influence the width only.
        if !via_q && j >= 127 {
            let hi = term.as_bounds().1;
            let small = hi.adjusted() + i64::from(w) < sum.as_bounds().1.adjusted();
            if small || j + 1 == steps || cx.status().contains(Status::UNDERFLOW) {
                let error = Bounds::new(Decimal::ZERO, hi.clone())?;
                let tail = error.add_with(&error, cx)?;
                sum = sum.add_with(&tail, cx)?;
                break;
            }
        }
        sum = sum.add_with(&term, cx)?;
    }
    if large && !upper {
        sum = Bounds::singleton(Decimal::ONE)?.sub_with(&sum, cx)?;
    }
    let unit = Bounds::new(Decimal::ZERO, Decimal::ONE)?;
    sum.intersection(unit).ok_or(RealError::Unresolved)
}

impl RealSet {
    /// Enclose P(n + 1/2, x) on the nonnegative part of the measurement.
    /// Use n = 0 for shape 1/2. The lower probability uses only positive
    /// terms, even for tiny x. Starting at index j ≥ 127, the omitted
    /// tail is at most twice term j since 64/(j + 3/2) < 1/2.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::singleton(Decimal::ZERO)?);
    /// let zero = Bounds::singleton(Decimal::ZERO)?;
    /// assert_eq!(x.gamma_p_half_at(0, 16)?, SetImage::Defined(zero));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires n ≤ 63, x ≤ 64 on the valid portion and 1 to 256
    /// output digits. At most 1,216 terms per endpoint. Exceeding
    /// a work limit gives [`RealError::Limit`]. Measurement arithmetic
    /// and certification errors propagate.
    pub fn gamma_p_half_at(&self, n: u32, precision: usize) -> Result<SetImage, RealError> {
        self.gamma_half(n, precision, false)
    }

    /// Enclose Q(n + 1/2, x) using [`Self::erfc_at`] at √x plus
    /// n positive terms. The probability decreases with x.
    ///
    /// # Errors
    ///
    /// The same parameter, measurement and precision limits apply
    /// as for [`Self::gamma_p_half_at`].
    pub fn gamma_q_half_at(&self, n: u32, precision: usize) -> Result<SetImage, RealError> {
        self.gamma_half(n, precision, true)
    }

    /// Reuse integer gamma coverage and the direction of monotonicity.
    fn gamma_half(&self, n: u32, precision: usize, upper: bool) -> Result<SetImage, RealError> {
        if n > 63 || !(1..=256).contains(&precision) {
            return Err(RealError::Limit);
        }
        let mut work = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
        let (x, partial) = match self.gamma_input(&mut work)? {
            SetImage::Defined(x) => (x, false),
            SetImage::Partial(PartialRange::Bounded(x)) => (x, true),
            other => return Ok(other),
        };
        let (lo, hi) = x.as_bounds();
        if *hi > Decimal::from(64) {
            return Err(RealError::Limit);
        }
        work.clear_status();
        let (a, b) = if upper { (hi, lo) } else { (lo, hi) };
        let left = endpoint(a, n, upper, &mut work)?;
        let range = if a == b {
            left
        } else {
            work.clear_status();
            let right = endpoint(b, n, upper, &mut work)?;
            Bounds::new(left.into_bounds().0, right.into_bounds().1)?
        };
        let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
        let result = range.round_with(&mut out)?;
        Ok(if partial {
            SetImage::Partial(PartialRange::Bounded(result))
        } else {
            SetImage::Defined(result)
        })
    }
}

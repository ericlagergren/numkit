//! Dirichlet law on the simplex, distinct from the Dirichlet beta function.

use super::{Pass, log_gamma, point};
use crate::{
    Coeff, Context, Decimal, DecimalDot, DecimalSum, Rounding, Status,
    math::{
        certified_exp::{Rational, rational_power},
        gamma::factorial,
    },
};

/// Original dense exponent window. Preserve it for small inputs and
/// expand it when a coefficient or requested precision already warrants it.
const DENSE: usize = 256;
/// Small products can be evaluated exactly even at low precision.
const DIRECT: u64 = 64;

/// Shared validation. Preserve the usual left-to-right NaN priority
/// across variates and parameters before any endpoint shortcut.
fn check(cx: &mut Context, alpha: &[Decimal], x: &[Decimal]) -> Option<Decimal> {
    if alpha.len() < 2 {
        return Some(cx.invalid());
    }
    let all = x.iter().chain(alpha);
    if let Some(n) = all
        .clone()
        .find(|a| a.is_signaling())
        .or_else(|| all.clone().find(|a| a.is_nan()))
    {
        return cx.nan(&[n]);
    }
    if alpha.iter().any(|a| !a.is_finite() || a <= &Decimal::ZERO)
        || x.iter()
            .any(|v| !v.is_finite() || v < &Decimal::ZERO || v > &Decimal::ONE)
    {
        return Some(cx.invalid());
    }
    None
}

/// Do not turn a short exponent into an unbounded dense allocation.
/// Rising products require alignment with the integer one. Means can
/// first remove a common power of ten.
fn dense(cx: &Context, alpha: &[Decimal], shift: i64) -> bool {
    let digits = alpha.iter().map(Decimal::precision).max().unwrap_or(0);
    let width = digits.max(DENSE).max(if cx.exact { 0 } else { cx.p });
    alpha
        .iter()
        .all(|a| a.adjusted().abs_diff(shift) <= width as u64)
}

/// Keep gaps sparse. Equality to one requires both the right rounded
/// value and no discarded nonzero digit, even below the smallest subnormal.
fn simplex(x: &[Decimal]) -> Option<bool> {
    let mut sum = DecimalSum::new();
    for v in x.iter().filter(|v| !v.is_zero()) {
        sum.push(v).ok()?;
    }
    let mut check = Context::DEFAULT;
    let result = sum.finish_round(&mut check);
    result
        .is_finite()
        .then(|| result == Decimal::ONE && !check.status().contains(Status::INEXACT))
}

/// Center the scales to avoid a carry beyond the exponent range and
/// keep both tails of the original dense window available.
fn center(alpha: &[Decimal]) -> i64 {
    let exponents = alpha.iter().map(Decimal::adjusted);
    let lo = exponents.clone().min().unwrap_or(0);
    let hi = exponents.max().unwrap_or(lo);
    lo.midpoint(hi)
}

/// Sum positive shapes exactly after removing a common power of ten.
fn total(alpha: &[Decimal], shift: i64) -> Option<Decimal> {
    let mut sum = DecimalSum::new();
    for a in alpha {
        let mut v = a.clone();
        v.exp -= shift;
        sum.push(&v).ok()?;
    }
    let value = sum.finish_round(&mut { Context::UNLIMITED });
    value.is_finite().then_some(value)
}

/// For an extreme exponent gap the sum might need more digits than
/// addressable memory. Enclose the ratio tightly enough to meet at most
/// one (p+1)-digit grid point. Every p-digit rounding boundary, including
/// ties and subnormal thresholds, belongs to this finer grid.
fn sparse_ratio(cx: &mut Context, a: &Decimal, terms: &[Decimal]) -> Option<Decimal> {
    if cx.exact {
        return None;
    }
    // Work near exponent zero even when the result is subnormal.
    let shift = terms.iter().map(Decimal::adjusted).max()?;
    let mut sum = DecimalSum::new();
    for v in terms {
        let mut normalized = v.clone();
        normalized.exp -= shift;
        sum.push(&normalized).ok()?;
    }
    let mut numerator = a.abs();
    let scale = a.adjusted() - shift;
    numerator.exp -= a.adjusted();
    let work = Context::new(cx.p + 8).ok()?;
    let mut up = work.with_rounding(Rounding::Ceiling);
    let mut down = work.with_rounding(Rounding::Floor);
    let lo = down.div(&numerator, &sum.finish_round(&mut up));
    let hi = up.div(&numerator, &sum.finish_round(&mut down));
    if !lo.is_finite() || !hi.is_finite() || hi.is_zero() {
        return None;
    }
    if hi.adjusted() + scale < cx.etiny() - 1 {
        return Some(cx.extreme(a.neg, false));
    }
    let mut grid = Context::new(cx.p + 1).ok()?;
    let mut q = grid.round(&lo);
    if q.is_zero() || grid.next_minus(&q) >= lo || grid.next_plus(&q) <= hi {
        return None;
    }
    q.exp += scale;
    // Compare q times the denominator with the exact magnitude. The sparse dot
    // keeps the sign of even a residual that underflows to signed zero.
    let mut residual = DecimalDot::new();
    for v in terms {
        residual.add_product(&q, v).ok()?;
    }
    residual.add_product(&-Decimal::ONE, &a.abs()).ok()?;
    let mut sign = Context::DEFAULT;
    let r = residual.finish_round(&mut sign);
    if r.is_nan() {
        return None;
    }
    q.neg = a.neg;
    if r.is_zero() && !sign.status().contains(Status::INEXACT) {
        Some(cx.round(&q.trim()))
    } else {
        Some(cx.near(&q, a.neg == r.is_sign_negative()))
    }
}

/// For long products use log (a)_k = log Γ(a+k) − log Γ(a).
/// Both arguments are exact. The caller rounds only after enclosing
/// the ratio and exponentiating.
fn log_rising(c: &mut Context, a: &Decimal, k: u64) -> Pass {
    let end = { Context::UNLIMITED }.add(a, &Decimal::from(k));
    log_gamma(*c, &end)?.sub_with(&log_gamma(*c, a)?, c)
}

/// Build a ratio of exact rising products without a global integer lift.
fn products(alpha: &[Decimal], orders: &[u32], total: &Decimal) -> Option<(Decimal, Decimal)> {
    let mut exact = Context::UNLIMITED;
    let mut numerator = Decimal::ONE;
    let mut denominator = Decimal::ONE;
    let mut sum = total.clone();
    for (value, &order) in alpha.iter().zip(orders) {
        let mut a = value.clone();
        for _ in 0..order {
            numerator = exact.mul(&numerator, &a);
            denominator = exact.mul(&denominator, &sum);
            if !numerator.is_finite() || !denominator.is_finite() {
                return None;
            }
            a = exact.add(&a, &Decimal::ONE);
            sum = exact.add(&sum, &Decimal::ONE);
        }
    }
    Some((numerator, denominator))
}

/// At positive integer shapes the normalizer (Σα−1)! / ∏(αᵢ−1)!
/// is integral, since the sum of the denominator orders is Σα−d.
/// Form the complete decimal before any destination rounding.
fn polynomial(x: &[Decimal], alpha: &[Decimal], sum: &Decimal) -> Option<Decimal> {
    if (sum > &Decimal::from(128) && !alpha.iter().all(|a| *a == Decimal::ONE))
        || !alpha.iter().all(Decimal::is_integer)
    {
        return None;
    }
    let mut coefficient = factorial(1, u32::try_from(sum).ok()?);
    let mut exponent = 0i64;
    for (v, a) in x.iter().zip(alpha) {
        if a == &Decimal::ONE {
            continue;
        }
        let n = u32::try_from(a).ok()?;
        coefficient /= factorial(1, n);
        coefficient *= v.coefficient().pow(n - 1);
        exponent = exponent.checked_add(v.exp.checked_mul(i64::from(n - 1))?)?;
    }
    let mut coeff = Coeff::from(coefficient);
    exponent += coeff.strip(usize::try_from(exponent.unsigned_abs()).ok()?) as i64;
    Some(Decimal::raw(false, coeff, exponent))
}

/// A finite nonzero density at vertex i requires αⱼ=1 for all j≠i.
/// Γ(αᵢ+d−1)/Γ(αᵢ) is then a rising product of d−1 factors.
fn vertex(shape: &Decimal, dimension: usize) -> Decimal {
    let mut exact = Context::UNLIMITED;
    let mut value = Decimal::ONE;
    for k in 0..dimension - 1 {
        let factor = exact.add(shape, &Decimal::from(k));
        value = exact.mul(&value, &factor);
    }
    value
}

/// For shapes (a,1), compute x^|a−1| exactly when the reduced
/// denominator of a divides all prime valuations of x. Taking the
/// absolute exponent keeps a terminating divisor for a < 1.
fn coordinate_power(x: &Decimal, a: &Decimal, work: usize) -> Option<Decimal> {
    // After stripping zeros, k decimal places require denominator ≥ 2^k.
    // The reduced numerator and denominator must both fit in u64.
    if !(-63..=19).contains(&a.exp) {
        return None;
    }
    let (m, d) = a.to_ratio().ok()?;
    let m = u64::try_from(m).ok()?;
    let d = u64::try_from(d).ok()?;
    let Rational::Exact(power) = rational_power(work, x, m.abs_diff(d), d, false) else {
        return None;
    };
    // A coefficient can extend below Emin and still yield a normal
    // product. Reject only exponents outside the storage range, which
    // also excludes the clipped sentinel used by rational_power.
    Decimal::check_exponent(power.exp).ok()?;
    Some(power)
}

/// Enclose each log term on the working grid. All gamma factors are positive.
fn log_density(c: &mut Context, x: &[Decimal], alpha: &[Decimal], sum: &Decimal) -> Pass {
    let mut log = log_gamma(*c, sum)?;
    for (v, a) in x.iter().zip(alpha) {
        if a == &Decimal::ONE {
            continue;
        }
        let exponent = point(a)?.sub_with(&point(&Decimal::ONE)?, c)?;
        log = log.sub_with(&log_gamma(*c, a)?, c)?;
        log = exponent.mul_add_with(&point(v)?.ln_with(c)?, &log, c)?;
    }
    Ok(log)
}

/// The Dirichlet law requires at least two positive finite concentrations.
/// Indices start at zero. Invalid inputs signal
/// [`Status::INVALID_OPERATION`], and work or size limits signal
/// [`Status::INSUFFICIENT_STORAGE`]. Both give a quiet NaN.
///
/// Means, covariance entries and mixed moments use exact products
/// or directed bounds before final rounding. For α=(1,1,2), the mean of the
/// first coordinate is 1/4 and `E[X₀X₁]` is 1/20.
///
/// ```
/// use numkit::{Context,Decimal as D};
/// let mut cx=Context::new(20)?;
/// let alpha=[D::ONE,D::ONE,D::from(2)];
/// let x=[D::new(25,2),D::new(25,2),D::new(5,1)];
/// assert_eq!(cx.dirichlet_mean(&alpha,0),x[0]);
/// assert_eq!(cx.dirichlet_moment(&alpha,&[1,1,0]),D::new(5,2));
/// assert_eq!(cx.dirichlet_pdf(&x,&alpha),D::from(3));
/// # Ok::<(),numkit::InvalidContext>(())
/// ```
impl Context {
    /// Probability density with respect to the first d−1 coordinates.
    /// Supply all d nonnegative coordinates. Their exact sum must be one.
    /// A zero with shape above one forces zero density, one below one
    /// gives a positive pole with [`Status::DIVISION_BY_ZERO`]. If both
    /// occur together the limit depends on the path and is invalid.
    /// Shape one contributes a unit factor even at signed zero.
    ///
    /// Finite vertex values and integer shapes of total at most 128
    /// use exact products before rounding. Other finite positive values
    /// use directed log-density bounds.
    pub fn dirichlet_pdf(&mut self, x: &[Decimal], alpha: &[Decimal]) -> Decimal {
        self.dirichlet_density(x, alpha, false)
    }

    /// Natural log density with the support and boundary rules of
    /// [`Self::dirichlet_pdf`]. A zero density gives negative infinity
    /// without a flag, as in [`Self::ln`]. A pole gives positive infinity
    /// with [`Status::DIVISION_BY_ZERO`]. Compute directly in the log
    /// domain, even if the density would overflow or underflow. Nontrivial
    /// values use directed enclosures.
    pub fn dirichlet_log_pdf(&mut self, x: &[Decimal], alpha: &[Decimal]) -> Decimal {
        self.dirichlet_density(x, alpha, true)
    }

    /// Expected value of coordinate i.
    pub fn dirichlet_mean(&mut self, alpha: &[Decimal], i: usize) -> Decimal {
        if let Some(n) = check(self, alpha, &[]) {
            return n;
        }
        let Some(a) = alpha.get(i) else {
            return self.invalid();
        };
        let shift = center(alpha);
        if !dense(self, alpha, shift) {
            return sparse_ratio(self, a, alpha).unwrap_or_else(|| self.limit());
        }
        let Some(sum) = total(alpha, shift) else {
            return self.limit();
        };
        let mut v = a.clone();
        v.exp -= shift;
        self.div(&v.trim(), &sum.trim())
    }

    /// Covariance of coordinates i and j. Use i=j for the variance.
    pub fn dirichlet_covariance(&mut self, alpha: &[Decimal], i: usize, j: usize) -> Decimal {
        if let Some(n) = check(self, alpha, &[]) {
            return n;
        }
        let Some((a, b)) = alpha.get(i).zip(alpha.get(j)) else {
            return self.invalid();
        };
        let shift = if dense(self, alpha, 0) {
            0
        } else {
            center(alpha)
        };
        if !dense(self, alpha, shift) {
            return self.limit();
        }
        let Some(sum) = total(alpha, shift) else {
            return self.limit();
        };
        let mut exact = Self::UNLIMITED;
        let mut left = a.clone();
        left.exp -= shift;
        let factor = if i == j {
            exact.sub(&sum, &left)
        } else {
            let mut right = -b;
            right.exp -= shift;
            right
        };
        let numerator = exact.mul(&left, &factor);
        let square = exact.mul(&sum, &sum);
        if !numerator.is_finite() || !square.is_finite() {
            return self.limit();
        }
        if shift != 0 {
            // For S = A / 10^shift the denominator is S² + 10^shift S³.
            // Keep its two terms separate even across a very large gap.
            let mut cube = exact.mul(&square, &sum);
            if !cube.is_finite() {
                return self.limit();
            }
            cube.exp += shift;
            return sparse_ratio(self, &numerator, &[square, cube]).unwrap_or_else(|| self.limit());
        }
        let next = exact.add(&sum, &Decimal::ONE);
        let denominator = exact.mul(&square, &next);
        if !denominator.is_finite() {
            return self.limit();
        }
        self.div(&numerator.trim(), &denominator.trim())
    }

    /// Raw mixed moment `E[∏ Xᵢ^ordersᵢ]` for one nonnegative exponent
    /// per concentration. Long products use directed log-gamma bounds
    /// when an exact product is unavailable at the working precision.
    pub fn dirichlet_moment(&mut self, alpha: &[Decimal], orders: &[u32]) -> Decimal {
        if alpha.len() != orders.len() {
            return self.invalid();
        }
        if let Some(n) = check(self, alpha, &[]) {
            return n;
        }
        let Some(order) = orders
            .iter()
            .try_fold(0u64, |s, &k| s.checked_add(u64::from(k)))
        else {
            return self.limit();
        };
        if order == 0 {
            return self.round(&Decimal::ONE);
        }
        if order == 1
            && let Some(i) = orders.iter().position(|&k| k == 1)
        {
            return self.dirichlet_mean(alpha, i);
        }
        // (a)_k / (a+1)_k = a/(a+k), including k = u32::MAX.
        if let ([a, b], [k, j]) = (alpha, orders) {
            for (v, other, n) in [(a, b, *k), (b, a, *j)] {
                if u64::from(n) == order && *other == Decimal::ONE {
                    return self.dirichlet_mean(&[v.clone(), Decimal::from(n)], 0);
                }
            }
        }
        if !dense(self, alpha, 0) {
            return self.limit();
        }
        let Some(sum) = total(alpha, 0) else {
            return self.limit();
        };
        if order <= DIRECT {
            let Some((n, d)) = products(alpha, orders, &sum) else {
                return self.limit();
            };
            return self.div(&n.trim(), &d.trim());
        }
        self.refine_positive(true, |c| {
            if order <= c.p as u64 {
                let (n, d) = products(alpha, orders, &sum).ok_or(crate::ConversionError::Range)?;
                return point(&n)?.div_with(&point(&d)?, c);
            }
            let mut log = log_rising(c, &sum, order)?.try_neg()?;
            for (a, &k) in alpha.iter().zip(orders) {
                if k > 0 {
                    log = log.add_with(&log_rising(c, a, u64::from(k))?, c)?;
                }
            }
            log.exp_with(c)
        })
    }

    /// Check the full simplex before resolving vanishing factors or poles.
    fn dirichlet_density(&mut self, x: &[Decimal], alpha: &[Decimal], logarithm: bool) -> Decimal {
        if x.len() != alpha.len() {
            return self.invalid();
        }
        if let Some(n) = check(self, alpha, x) {
            return n;
        }
        match simplex(x) {
            Some(false) => return self.invalid(),
            None => return self.limit(),
            Some(true) => {}
        }
        let mut zero = false;
        let mut pole = false;
        for (v, a) in x.iter().zip(alpha) {
            if v.is_zero() {
                zero |= a > &Decimal::ONE;
                pole |= a < &Decimal::ONE;
            }
        }
        if zero && pole {
            return self.invalid();
        }
        if pole {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY;
        }
        if zero {
            return if logarithm {
                -Decimal::INFINITY
            } else {
                self.round(&Decimal::ZERO)
            };
        }

        // At a finite two-dimensional vertex the product is just
        // the corresponding shape, regardless of its exponent.
        if x.len() == 2
            && let Some((_, shape)) = x.iter().zip(alpha).find(|(v, _)| **v == Decimal::ONE)
        {
            let a = &shape.trim();
            return if logarithm {
                self.ln_certified(a)
            } else {
                self.round(a)
            };
        }
        if !dense(self, alpha, 0) {
            return self.limit();
        }
        let Some(sum) = total(alpha, 0) else {
            return self.limit();
        };
        let exact = polynomial(x, alpha, &sum).or_else(|| {
            x.iter()
                .zip(alpha)
                .find(|(v, _)| **v == Decimal::ONE)
                .map(|(_, a)| vertex(a, x.len()))
        });
        if let Some(value) = &exact {
            if !value.is_finite() {
                return self.limit();
            }
            if !logarithm {
                return self.round(value);
            }
            if value == &Decimal::ONE {
                return self.round(&Decimal::ZERO);
            }
        }
        if let Some(value) = exact {
            return self.ln_certified(&value);
        }
        // For shapes (a,1) the density is a*x^(a−1). A log enclosure
        // cannot certify equality to a representable density or a tie.
        if let ([a, b], [u, v]) = (alpha, x) {
            for (shape, other, coord) in [(a, b, u), (b, a, v)] {
                if *other != Decimal::ONE {
                    continue;
                }
                let shape = shape.trim();
                let coord = coord.trim();
                // For a < 1 the stripped power is no wider than x.
                // For a > 1 multiplication can remove trailing zeros
                // from the power's product with a. Each removed zero
                // needs a factor of 2 or 5 from the shape coefficient,
                // so fewer than four per shape digit can disappear.
                // rational_power also allows one extra digit for ties.
                let work = if shape < Decimal::ONE {
                    coord.precision()
                } else if self.exact && !logarithm {
                    Self::MAX_PRECISION - 1
                } else {
                    let digits = if logarithm { 1 } else { self.p };
                    digits + 4 * shape.precision()
                };
                if let Some(power) = coordinate_power(&coord, &shape, work) {
                    if shape < Decimal::ONE {
                        if !logarithm {
                            return self.div(&shape, &power);
                        }
                        if shape == power {
                            return self.round(&Decimal::ZERO);
                        }
                    } else {
                        let value = self.product(&shape, &power).trim();
                        if !logarithm {
                            return self.round(&value);
                        }
                        if value == Decimal::ONE {
                            return self.round(&Decimal::ZERO);
                        }
                    }
                }
            }
        }
        self.refine_density(logarithm, |c| log_density(c, x, alpha, &sum))
    }
}

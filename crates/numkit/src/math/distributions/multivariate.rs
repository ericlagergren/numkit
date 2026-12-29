//! Multivariate Gaussian density and exact mixed moments.

use alloc::vec::Vec;

use super::{circle, point};
use crate::{BigInt, Context, Decimal, coeff};

mod wishart;

/// Principal minors, possibly paired with a derivative for an
/// infinitesimal symmetric perturbation of the matrix.
trait Minor: Clone {
    /// Determinant of the empty matrix.
    fn one() -> Self;
    /// Test the primal leading principal minor.
    fn positive(&self) -> bool;
    /// Update a trailing entry by the bordered minor identity.
    fn advance(&self, pivot: &Self, v: &Self, w: &Self, previous: &Self) -> Self;
}

impl Minor for BigInt {
    fn one() -> Self {
        Self::from(1)
    }
    fn positive(&self) -> bool {
        self > &Self::ZERO
    }
    fn advance(&self, pivot: &Self, v: &Self, w: &Self, previous: &Self) -> Self {
        (self * pivot - v * w) / previous
    }
}

/// Perform n fraction-free steps, leaving any border in the last row.
/// A nonpositive leading principal minor rejects the primal matrix.
fn eliminate<T: Minor>(a: &mut [Vec<T>], n: usize) -> Option<T> {
    let mut previous = T::one();
    for k in 0..n {
        let (head, tail) = a.split_at_mut(k + 1);
        let pivot = head.last()?.last()?;
        if !pivot.positive() {
            return None;
        }
        let column: Vec<_> = tail
            .iter()
            .map(|row| row.get(k).cloned())
            .collect::<Option<_>>()?;
        for (row, v) in tail.iter_mut().zip(&column) {
            for (entry, w) in row.iter_mut().skip(k + 1).zip(&column) {
                *entry = entry.advance(pivot, v, w, &previous);
            }
        }
        previous = pivot.clone();
    }

    Some(previous)
}

/// Check a single coefficient's arithmetic width and probe storage for
/// a dense table of such values before expanding any powers of ten.
fn fits(digits: u128, count: usize) -> bool {
    digits <= Context::MAX_PRECISION as u128
        && digits
            .checked_mul(count as u128)
            .and_then(|total| u64::try_from(total).ok())
            .is_some_and(coeff::fits)
}

/// Bound the exact integer lift, all minors and the temporary products
/// in both ordinary and differentiated Bareiss updates.
fn lift(values: &[&Decimal], n: usize) -> Option<(usize, usize)> {
    let mut lo = 0;
    let mut hi = 0;
    for v in values {
        if !v.is_zero() {
            lo = lo.min(v.exp);
            hi = hi.max(v.adjusted());
        }
    }
    // Every lifted entry and Q have at most width digits. The border
    // subtracts two such entries and can need one additional digit.
    let width = usize::try_from(hi - lo + 1).ok()?;
    let k = n + 1;
    let d = u128::from(k.ilog10()) + 1;
    // k! <= k^k, and a derivative can introduce another factor k.
    let minor = (k as u128) * (width as u128 + 1 + d) + d;
    // The differentiated update adds at most five products of minors.
    // The same bound covers Q times the determinant and Q^n.
    if !fits(2 * minor + 1, k.checked_mul(k)?) {
        return None;
    }
    Some((usize::try_from(-lo).ok()?, width))
}

/// Multiply a checked decimal by Q = 10^scale. Zero cohorts are
/// independent of the common scale, even at an extreme exponent.
fn integer(value: &Decimal, scale: usize) -> BigInt {
    if value.is_zero() {
        return BigInt::ZERO;
    }
    let places = (scale as i64 + value.exp) as usize;
    let a = BigInt::from(value.coefficient()) * BigInt::from(coeff::ten(places));
    if value.is_sign_negative() { -a } else { a }
}

/// Convert an exact integer over a power of ten back to a decimal,
/// stripping only fractional trailing zeros.
fn unscale(value: BigInt, places: usize) -> Decimal {
    if value == BigInt::ZERO {
        return Decimal::ZERO;
    }
    let mut z = Decimal::from(value);
    z.exp = z.coeff.strip(places) as i64 - places as i64;
    z
}

/// Checked row-major data in common units of 1/Q.
struct Model {
    /// Scaled mean components.
    mean: Vec<BigInt>,
    /// Symmetric scaled covariance entries.
    covariance: Vec<BigInt>,
    /// Number of decimal places in Q.
    scale: usize,
    /// Decimal digits sufficient for any lifted entry and Q.
    width: usize,
}

/// Determinant of Σ and a nonnegative exact quotient for zᵀΣ⁻¹z.
struct Geometry {
    /// Exact determinant, before logarithms.
    determinant: Decimal,
    /// Negated determinant of the scaled bordered matrix.
    numerator: Decimal,
    /// Q times the determinant of QΣ.
    denominator: Decimal,
}

impl Model {
    /// Check dimensions before allocating. Shape and symmetry are
    /// exact, independent of the requested precision.
    fn new(
        cx: &mut Context,
        mean: &[Decimal],
        covariance: &[Decimal],
        x: Option<&[Decimal]>,
    ) -> Result<Self, Decimal> {
        let n = mean.len();
        if n == 0 || n.checked_mul(n) != Some(covariance.len()) || x.is_some_and(|v| v.len() != n) {
            return Err(cx.invalid());
        }
        let values: Vec<_> = x
            .unwrap_or(&[])
            .iter()
            .chain(mean)
            .chain(covariance)
            .collect();
        if let Some(q) = cx.nan(&values) {
            return Err(q);
        }
        if values.iter().any(|v| !v.is_finite()) {
            return Err(cx.invalid());
        }
        let (scale, width) = lift(&values, n).ok_or_else(|| cx.limit())?;
        let mean = mean.iter().map(|v| integer(v, scale)).collect();
        let covariance: Vec<_> = covariance.iter().map(|v| integer(v, scale)).collect();
        for (i, row) in covariance.chunks_exact(n).enumerate() {
            for (j, v) in row.iter().enumerate().take(i) {
                if covariance.get(j * n + i) != Some(v) {
                    return Err(cx.invalid());
                }
            }
        }
        Ok(Self {
            mean,
            covariance,
            scale,
            width,
        })
    }

    /// Symmetric Bareiss elimination on QΣ, optionally bordered by
    /// Qz and a bottom-right zero, where z = x−mean. Every division
    /// is exact by the bordered minor identity. Each pivot is a
    /// leading principal minor, so a nonpositive pivot rejects the
    /// covariance before it can become a divisor.
    fn geometry(&self, x: Option<&[Decimal]>) -> Option<Geometry> {
        let n = self.mean.len();
        let mut a: Vec<Vec<_>> = self
            .covariance
            .chunks_exact(n)
            .enumerate()
            .map(|(i, row)| row.iter().take(i + 1).cloned().collect())
            .collect();
        if let Some(x) = x {
            let mut border: Vec<_> = x
                .iter()
                .zip(&self.mean)
                .map(|(v, m)| integer(v, self.scale) - m)
                .collect();
            border.push(BigInt::ZERO);
            a.push(border);
        }
        let previous = eliminate(&mut a, n)?;
        // det([[QΣ,Qz],[Qzᵀ,0]]) = −det(QΣ) Q zᵀΣ⁻¹z.
        let numerator = if x.is_some() {
            -a.last()?.last()?
        } else {
            BigInt::ZERO
        };
        if numerator < BigInt::ZERO {
            return None;
        }
        let denominator = Decimal::from(&previous * BigInt::from(coeff::ten(self.scale)));
        let determinant = unscale(previous, self.scale * n);
        Some(Geometry {
            determinant,
            numerator: Decimal::from(numerator),
            denominator,
        })
    }

    /// Gaussian integration by parts. Store Q^|k| times each moment as
    /// an integer. Removing one factor of coordinate i leaves powers b.
    /// M(k) = μᵢ M(b) + Σⱼ bⱼ Σᵢⱼ M(b−eⱼ). Each predecessor has a
    /// smaller mixed-radix index.
    fn moment(&self, orders: &[u32]) -> Option<Decimal> {
        let mut states = 1usize;
        let mut order = 0usize;
        let mut strides = Vec::with_capacity(orders.len());
        for &k in orders {
            strides.push(states);
            let k = usize::try_from(k).ok()?;
            states = states.checked_mul(k.checked_add(1)?)?;
            order = order.checked_add(k)?;
        }
        // At degree j, the multiplicities sum to j and each integer
        // multiplier is bounded by 10^(2*width). Induction bounds all
        // partial moments and the final decimal scale.
        let digits = u128::from(order.max(1).ilog10()) + 1;
        let growth = 2 * self.width as u128 + digits;
        if !fits(1 + order as u128 * growth, states) {
            return None;
        }
        let unit = BigInt::from(coeff::ten(self.scale));
        let mut values = Vec::new();
        values.try_reserve_exact(states).ok()?;
        values.push(BigInt::from(1));
        for index in 1..states {
            let (i, (&step, _)) = strides
                .iter()
                .zip(orders)
                .enumerate()
                .find(|(_, (stride, k))| index / **stride % (**k as usize + 1) != 0)?;
            let prior = index - step;
            let mut sum = self.mean.get(i)? * values.get(prior)?;
            for (j, (&stride, &k)) in strides.iter().zip(orders).enumerate() {
                let count = prior / stride % (k as usize + 1);
                if count != 0 {
                    let covariance = self.covariance.get(i * self.mean.len() + j)?;
                    sum += covariance * values.get(prior - stride)? * count * &unit;
                }
            }
            values.push(sum);
        }
        Some(unscale(values.pop()?, self.scale * order))
    }
}

/// Multivariate normal law with a positive number of coordinates. Supply the entire
/// covariance matrix in row-major order, including both triangles.
/// The matrix must be exactly symmetric and positive definite.
/// Every input must be finite. Malformed data signal
/// [`crate::Status::INVALID_OPERATION`]. Size limits, excessive precision
/// and unresolved cancellation signal [`crate::Status::INSUFFICIENT_STORAGE`].
/// Both return NaN.
///
/// Density operations use directed log-density bounds after an exact
/// determinant and quadratic form. Raw moments round once from exact
/// arithmetic.
///
/// ```
/// use numkit::{Context,Decimal as D};
/// let mean=[D::ONE,D::from(-2)];
/// let covariance=[4,1,1,2].map(D::from);
/// let mut cx=Context::new(20)?;
/// // E[XY] = μ₁ μ₂ + cov(X,Y).
/// assert_eq!(cx.multivariate_normal_moment(&mean,&covariance,&[1,1]),-D::ONE);
/// let density=cx.multivariate_normal_pdf(&mean,&mean,&covariance);
/// assert!(density>D::ZERO && density<D::ONE);
/// # Ok::<(),numkit::InvalidContext>(())
/// ```
impl Context {
    /// Joint probability density at x.
    pub fn multivariate_normal_pdf(
        &mut self,
        x: &[Decimal],
        mean: &[Decimal],
        covariance: &[Decimal],
    ) -> Decimal {
        self.multivariate_normal_density(x, mean, covariance, false)
    }

    /// Natural logarithm of the joint density. Compute in the log
    /// domain even if the density would underflow or overflow.
    pub fn multivariate_normal_log_pdf(
        &mut self,
        x: &[Decimal],
        mean: &[Decimal],
        covariance: &[Decimal],
    ) -> Decimal {
        self.multivariate_normal_density(x, mean, covariance, true)
    }

    /// Mixed raw moment `E[∏ Xᵢ^ordersᵢ]` with one nonnegative
    /// exponent per coordinate. The dense table stores the product of
    /// `orders[i] + 1` entries. Its size can grow exponentially.
    pub fn multivariate_normal_moment(
        &mut self,
        mean: &[Decimal],
        covariance: &[Decimal],
        orders: &[u32],
    ) -> Decimal {
        if orders.len() != mean.len() {
            return self.invalid();
        }
        let model = match Model::new(self, mean, covariance, None) {
            Ok(model) => model,
            Err(e) => return e,
        };
        if model.geometry(None).is_none() {
            return self.invalid();
        }
        let Some(value) = model.moment(orders) else {
            return self.limit();
        };
        self.round(&value)
    }

    /// Combine the exact determinant and distance only in logarithmic
    /// form. Cancellation near zero may require retries.
    fn multivariate_normal_density(
        &mut self,
        x: &[Decimal],
        mean: &[Decimal],
        covariance: &[Decimal],
        logarithm: bool,
    ) -> Decimal {
        let model = match Model::new(self, mean, covariance, Some(x)) {
            Ok(model) => model,
            Err(e) => return e,
        };
        let Some(g) = model.geometry(Some(x)) else {
            return self.invalid();
        };
        self.refine_density(logarithm, |c| {
            let distance = point(&g.numerator)?.div_with(&point(&g.denominator)?, c)?;
            let log_det = point(&g.determinant)?.ln_with(c)?;
            let two = point(&Decimal::from(2))?;
            let log_tau = circle(*c)?.mul_with(&two, c)?.ln_with(c)?;
            let n = point(&Decimal::from(mean.len()))?;
            let norm = n.mul_add_with(&log_tau, &log_det, c)?;
            norm.add_with(&distance, c)?.div_with(&two, c)?.try_neg()
        })
    }
}

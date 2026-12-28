//! Dirichlet law on the simplex, distinct from the Dirichlet beta function.

use alloc::vec::Vec;

use crate::{BigInt, BigUint, Coeff, Context, Decimal, Status, math::gamma::factorial};

/// Dimension bound before allocating any coordinate workspace.
const DIM: usize = 64;
/// Maximum total degree of a raw moment.
const ORDER: u64 = 64;
/// Maximum requested precision for a nontrivial log density or gamma path.
const PRECISION: usize = 96;

/// Shared validation. Preserve the usual left-to-right NaN priority
/// across variates and parameters before any endpoint shortcut.
fn check(cx: &mut Context, alpha: &[Decimal], x: &[Decimal]) -> Option<Decimal> {
    if alpha.len() < 2 {
        return Some(cx.invalid());
    }
    if alpha.len() > DIM {
        return Some(cx.limit());
    }
    let all: Vec<_> = x.iter().chain(alpha).collect();
    if let Some(n) = cx.nan(&all) {
        return Some(n);
    }
    if alpha.iter().any(|a| !a.is_finite() || a <= &Decimal::ZERO)
        || x.iter()
            .any(|v| !v.is_finite() || v < &Decimal::ZERO || v > &Decimal::ONE)
    {
        return Some(cx.invalid());
    }
    if all
        .iter()
        .any(|v| !v.is_zero() && (v.precision() > 256 || v.adjusted().unsigned_abs() > 256))
        || alpha.iter().any(|a| a > &Decimal::from(1_000_000))
    {
        return Some(cx.limit());
    }
    None
}

/// Sum the bounded positive values exactly. Even the finest input
/// exponent is at least −511. Ignore all zero cohorts before alignment.
fn total(xs: &[Decimal]) -> Decimal {
    let mut exact = Context::UNLIMITED;
    xs.iter()
        .filter(|v| !v.is_zero())
        .fold(Decimal::ZERO, |s, v| exact.add(&s, v))
}

/// Positive concentrations lifted to integers with one common unit.
struct Mass {
    /// Each αᵢ multiplied by the unit.
    values: Vec<BigUint>,
    /// Sum of the lifted values.
    sum: BigUint,
    /// Power of ten used to clear denominators.
    unit: BigUint,
}

impl Mass {
    /// Inputs have been checked, so powers are between 0 and 517.
    fn new(alpha: &[Decimal]) -> Self {
        let scale = alpha.iter().map(|a| -a.exp).max().unwrap_or(0).max(0);
        let ten = BigUint::from(10u8);
        let values: Vec<_> = alpha
            .iter()
            .map(|a| a.coefficient() * ten.pow((scale + a.exp) as u32))
            .collect();
        let sum = values.iter().sum();
        Self {
            values,
            sum,
            unit: ten.pow(scale as u32),
        }
    }
}

/// At positive integer shapes the normalizer (Σα−1)! / ∏(αᵢ−1)!
/// is integral, since the sum of the denominator orders is Σα−d.
/// Form the complete decimal before any destination rounding.
fn polynomial(x: &[Decimal], alpha: &[Decimal], sum: &Decimal) -> Option<Decimal> {
    if sum > &Decimal::from(128) || !alpha.iter().all(Decimal::is_integer) {
        return None;
    }
    let mut coefficient = factorial(1, u32::try_from(sum).ok()?);
    let mut exponent = 0;
    for (v, a) in x.iter().zip(alpha) {
        if a == &Decimal::ONE {
            continue;
        }
        let n = u32::try_from(a).ok()?;
        coefficient /= factorial(1, n);
        coefficient *= v.coefficient().pow(n - 1);
        exponent += v.exp * i64::from(n - 1);
    }
    let mut coeff = Coeff::from(coefficient);
    exponent += coeff.strip((-exponent) as usize) as i64;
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

/// Sum logs on a wide internal grid. Gamma factors have positive sign.
/// Recompute the whole expression if the residual loses the guard digits.
fn log_density(w: &mut Context, x: &[Decimal], alpha: &[Decimal], sum: &Decimal) -> Decimal {
    let mut log = w.log_gamma(sum).0;
    for (v, a) in x.iter().zip(alpha) {
        if a == &Decimal::ONE {
            continue;
        }
        let normalizer = w.log_gamma(a).0;
        log = w.sub(&log, &normalizer);
        let exponent = w.sub(a, &Decimal::ONE);
        let base = w.ln(v);
        log = w.fma(&exponent, &base, &log);
    }
    log
}

/// The Dirichlet law has 2–64 positive finite concentrations. Input
/// shapes are at most 10⁶. Every nonzero shape and coordinate has at
/// most 256 coefficient digits and absolute adjusted exponent at most
/// 256. Indices start at zero. Invalid inputs signal
/// [`Status::INVALID_OPERATION`], and work or size limits signal
/// [`Status::INSUFFICIENT_STORAGE`]. Both give a quiet NaN.
///
/// Means, covariance entries and mixed moments divide exact integers
/// once in the destination context. For α=(1,1,2), the mean of the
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
    /// use a guarded approximation at up to 96 requested digits.
    pub fn dirichlet_pdf(&mut self, x: &[Decimal], alpha: &[Decimal]) -> Decimal {
        self.dirichlet_density(x, alpha, false)
    }

    /// Natural log density with the support and boundary rules of
    /// [`Self::dirichlet_pdf`]. A zero density gives negative infinity
    /// without a flag, as in [`Self::ln`]. A pole gives positive infinity
    /// with [`Status::DIVISION_BY_ZERO`]. Compute directly in the log
    /// domain, even if the density would overflow or underflow. Nontrivial
    /// values use guard digits and at most 96 requested digits.
    pub fn dirichlet_log_pdf(&mut self, x: &[Decimal], alpha: &[Decimal]) -> Decimal {
        self.dirichlet_density(x, alpha, true)
    }

    /// Expected value of coordinate i.
    pub fn dirichlet_mean(&mut self, alpha: &[Decimal], i: usize) -> Decimal {
        if let Some(n) = check(self, alpha, &[]) {
            return n;
        }
        let mass = Mass::new(alpha);
        let Some(a) = mass.values.get(i) else {
            return self.invalid();
        };
        self.from_ratio(BigInt::from(a.clone()), mass.sum)
    }

    /// Covariance of coordinates i and j. Use i=j for the variance.
    pub fn dirichlet_covariance(&mut self, alpha: &[Decimal], i: usize, j: usize) -> Decimal {
        if let Some(n) = check(self, alpha, &[]) {
            return n;
        }
        let mass = Mass::new(alpha);
        let Some((a, b)) = mass.values.get(i).zip(mass.values.get(j)) else {
            return self.invalid();
        };
        let numerator = if i == j {
            BigInt::from(a * (&mass.sum - a) * &mass.unit)
        } else {
            -BigInt::from(a * b * &mass.unit)
        };
        let denominator = &mass.sum * &mass.sum * (&mass.sum + mass.unit);
        self.from_ratio(numerator, denominator)
    }

    /// Raw mixed moment `E[∏ Xᵢ^ordersᵢ]` for one nonnegative exponent
    /// per concentration. The total order must not exceed 64.
    pub fn dirichlet_moment(&mut self, alpha: &[Decimal], orders: &[u32]) -> Decimal {
        if alpha.len() != orders.len() {
            return self.invalid();
        }
        if let Some(n) = check(self, alpha, &[]) {
            return n;
        }
        if orders.iter().map(|&k| u64::from(k)).sum::<u64>() > ORDER {
            return self.limit();
        }
        let mass = Mass::new(alpha);
        let mut numerator = BigUint::from(1u8);
        let mut denominator = BigUint::from(1u8);
        let mut sum = mass.sum;
        for (mut a, &order) in mass.values.into_iter().zip(orders) {
            for _ in 0..order {
                numerator *= &a;
                denominator *= &sum;
                a += &mass.unit;
                sum += &mass.unit;
            }
        }
        self.from_ratio(BigInt::from(numerator), denominator)
    }

    /// Check the full simplex before resolving vanishing factors or poles.
    fn dirichlet_density(&mut self, x: &[Decimal], alpha: &[Decimal], logarithm: bool) -> Decimal {
        if x.len() != alpha.len() {
            return self.invalid();
        }
        if let Some(n) = check(self, alpha, x) {
            return n;
        }
        if total(x) != Decimal::ONE {
            return self.invalid();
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

        let sum = total(alpha);
        let exact = polynomial(x, alpha, &sum).or_else(|| {
            x.iter()
                .zip(alpha)
                .find(|(v, _)| **v == Decimal::ONE)
                .map(|(_, a)| vertex(a, x.len()))
        });
        if let Some(value) = &exact {
            if !logarithm {
                return self.round(value);
            }
            if value == &Decimal::ONE {
                return self.round(&Decimal::ZERO);
            }
        }
        if self.exact || self.p > PRECISION {
            return self.limit();
        }
        for guard in [48, 128, 320] {
            let mut work = Self {
                p: self.p + guard,
                ..Self::DEFAULT
            };
            let log = match &exact {
                Some(value) => work.ln(value),
                None => log_density(&mut work, x, alpha, &sum),
            };
            // The largest log terms are below 10^11. Keep another
            // margin after cancellation, including near unit density.
            if log.is_finite()
                && !log.is_zero()
                && (exact.is_some() || log.adjusted() >= 20 - guard as i64)
            {
                return if logarithm {
                    self.approximate(log, false)
                } else {
                    self.distribution_exp(&mut work, &log)
                };
            }
        }
        self.limit()
    }
}

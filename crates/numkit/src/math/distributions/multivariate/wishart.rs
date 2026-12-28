//! Wishart matrices with a real degrees-of-freedom parameter.

use alloc::{vec, vec::Vec};

use super::{DIM, Minor, Model, PRECISION, eliminate, unscale};
use crate::{BigInt, Context, Decimal, DecimalOperand};

/// A minor of A+tB and its derivative at t=0, both exact integers.
#[derive(Clone)]
struct Variation {
    /// Minor of A.
    value: BigInt,
    /// Coefficient of t.
    slope: BigInt,
}

impl Minor for Variation {
    fn one() -> Self {
        Self {
            value: BigInt::from(1),
            slope: BigInt::ZERO,
        }
    }
    fn positive(&self) -> bool {
        self.value > BigInt::ZERO
    }
    fn advance(&self, pivot: &Self, v: &Self, w: &Self, previous: &Self) -> Self {
        let value = self
            .value
            .advance(&pivot.value, &v.value, &w.value, &previous.value);
        // Differentiate previous × result = entry × pivot − v × w.
        // Each resulting minor is a polynomial with integer coefficients,
        // so this second division by the positive previous pivot is exact.
        let change = &self.slope * &pivot.value + &self.value * &pivot.slope
            - &v.slope * &w.value
            - &v.value * &w.slope
            - &value * &previous.slope;
        Self {
            value,
            slope: change / &previous.value,
        }
    }
}

/// Determinants of the observation and scale and exact trace ratio.
struct Factors {
    /// Number of rows and columns.
    n: usize,
    /// Determinant of X.
    observation: Decimal,
    /// Determinant of S.
    scale: Decimal,
    /// Numerator of tr(S⁻¹X).
    numerator: Decimal,
    /// Denominator of tr(S⁻¹X).
    denominator: Decimal,
}

/// Positive definiteness of X is checked separately. For A=QₛS,
/// B=QₓX, the logarithmic derivative of det(A+tB) is
/// tr(A⁻¹B)=(Qₓ/Qₛ) tr(S⁻¹X). Restore both scales before division.
fn factors(s: &Model, x: &Model) -> Option<Factors> {
    let n = s.mean.len();
    let observation = x.geometry(None)?.determinant;
    let mut a: Vec<Vec<_>> = s
        .covariance
        .chunks_exact(n)
        .zip(x.covariance.chunks_exact(n))
        .enumerate()
        .map(|(i, (sr, xr))| {
            sr.iter()
                .zip(xr)
                .take(i + 1)
                .map(|(v, w)| Variation {
                    value: v.clone(),
                    slope: w.clone(),
                })
                .collect()
        })
        .collect();
    let variation = eliminate(&mut a, n)?;
    if variation.slope <= BigInt::ZERO {
        return None;
    }
    Some(Factors {
        n,
        observation,
        numerator: unscale(variation.slope, x.scale),
        denominator: unscale(variation.value.clone(), s.scale),
        scale: unscale(variation.value, s.scale * n as u32),
    })
}

/// Validate the matrix order and ν before lifting scales to integers.
fn parameters(
    cx: &mut Context,
    s: &[Decimal],
    x: Option<&[Decimal]>,
    df: &Decimal,
) -> Result<Model, Decimal> {
    let n = s.len().isqrt();
    if n > DIM {
        return Err(cx.limit());
    }
    if n == 0 || n * n != s.len() || x.is_some_and(|v| v.len() != s.len()) {
        return Err(cx.invalid());
    }
    let values: Vec<_> = x.unwrap_or(&[]).iter().chain(s).chain([df]).collect();
    if let Some(q) = cx.nan(&values) {
        return Err(q);
    }
    if !df.is_finite() || df <= &Decimal::from(n - 1) {
        return Err(cx.invalid());
    }
    if df.precision() > 128 || df.adjusted().unsigned_abs() > 128 || df > &Decimal::from(1_000_000)
    {
        return Err(cx.limit());
    }
    Model::new(cx, &vec![Decimal::ZERO; n], s, None)
}

/// Gather one scaled matrix entry with checked coordinate indices.
fn entry(s: &Model, i: usize, j: usize) -> Option<&BigInt> {
    let n = s.mean.len();
    if i >= n || j >= n {
        return None;
    }
    s.covariance.get(i * n + j)
}

/// Combine determinant powers and the trace in log space. Form the
/// differences in ν exactly before any guarded division or log gamma.
fn log_density(w: &mut Context, f: &Factors, df: &Decimal) -> Decimal {
    let mut exact = Context::UNLIMITED;
    let two = Decimal::from(2);
    let four = Decimal::from(4);
    let n = Decimal::from(f.n);
    let exponent = exact.sub(df, &Decimal::from(f.n + 1));
    let ln_x = w.ln(&f.observation);
    let ln_s = w.ln(&f.scale);
    let ln_two = w.ln(&two);
    let trace = w.div(&f.numerator, &f.denominator);
    let mut log = w.mul(&exponent, &ln_x);
    log = w.fma(&-df, &ln_s, &log);
    let dimension = exact.mul(df, &n);
    log = w.fma(&-dimension, &ln_two, &log);
    log = w.div(&log, &two);
    if f.n > 1 {
        let pi = w.pi();
        let ln_pi = w.ln(&pi);
        let power = exact.div(&Decimal::from(f.n * (f.n - 1)), &four);
        log = w.fma(&-power, &ln_pi, &log);
    }
    for j in 0..f.n {
        let difference = exact.sub(df, &Decimal::from(j));
        let a = exact.div(&difference, &two);
        let gamma = w.log_gamma(&a).0;
        log = w.sub(&log, &gamma);
    }
    // Do not lose the normalization when the trace alone lands on a
    // directed rounding boundary. The input limits bound this alignment.
    let half_trace = exact.div(&trace, &two);
    exact.sub(&log, &half_trace)
}

/// Wishart law with scale matrix S and real degrees of freedom ν.
/// Supply full d by d matrices in row-major order. Both S and the
/// observation X must be symmetric positive definite. The density is
/// with respect to the independent upper-triangular entries of X.
/// In this parameterization the expected matrix is νS.
///
/// The dimension d is 1–16, with d−1 < ν ≤ 10⁶. Nonzero inputs
/// have at most 128 digits and absolute adjusted exponent at most 128.
/// The density and log density use guarded approximations for up to
/// 96 requested digits. Entry means and covariances round once.
///
/// Malformed data, including singular matrices, give NaN with
/// [`crate::Status::INVALID_OPERATION`]. Size and work limits or
/// unresolved cancellation give NaN with [`crate::Status::INSUFFICIENT_STORAGE`].
///
/// ```
/// use numkit::{Context,Decimal as D};
/// let mut cx=Context::new(20)?;
/// let scale=[2,1,1,3].map(D::from);
/// let df=D::from(4);
/// assert_eq!(cx.wishart_mean(&scale,&df,0,0),D::from(8));
/// assert_eq!(cx.wishart_covariance(&scale,&df,(0,1),(0,1)),D::from(28));
/// assert!(cx.wishart_pdf(&scale,&scale,&df)>D::ZERO);
/// # Ok::<(),numkit::InvalidContext>(())
/// ```
impl Context {
    /// Probability density at a positive definite observation.
    pub fn wishart_pdf(
        &mut self,
        x: &[Decimal],
        scale: &[Decimal],
        df: &impl DecimalOperand,
    ) -> Decimal {
        self.wishart_density(x, scale, &df.as_decimal(), false)
    }
    /// Natural log density, computed before applying the destination
    /// exponent range to the density.
    pub fn wishart_log_pdf(
        &mut self,
        x: &[Decimal],
        scale: &[Decimal],
        df: &impl DecimalOperand,
    ) -> Decimal {
        self.wishart_density(x, scale, &df.as_decimal(), true)
    }

    /// Mean ν Sᵢⱼ of the entry at zero-based row i and column j.
    pub fn wishart_mean(
        &mut self,
        scale: &[Decimal],
        df: &impl DecimalOperand,
        i: usize,
        j: usize,
    ) -> Decimal {
        let df = df.as_decimal();
        let s = match parameters(self, scale, None, &df) {
            Ok(s) => s,
            Err(e) => return e,
        };
        let Some(value) = entry(&s, i, j) else {
            return self.invalid();
        };
        if s.geometry(None).is_none() {
            return self.invalid();
        }
        self.mul(df.as_ref(), &unscale(value.clone(), s.scale))
    }

    /// Covariance between entries (i,j) and (k,l), with zero-based
    /// indices. Pass the same pair twice to obtain a variance.
    pub fn wishart_covariance(
        &mut self,
        scale: &[Decimal],
        df: &impl DecimalOperand,
        (i, j): (usize, usize),
        (k, l): (usize, usize),
    ) -> Decimal {
        let df = df.as_decimal();
        let s = match parameters(self, scale, None, &df) {
            Ok(s) => s,
            Err(e) => return e,
        };
        let (Some(a), Some(b), Some(c), Some(d)) = (
            entry(&s, i, k),
            entry(&s, j, l),
            entry(&s, i, l),
            entry(&s, j, k),
        ) else {
            return self.invalid();
        };
        if s.geometry(None).is_none() {
            return self.invalid();
        }
        self.mul(df.as_ref(), &unscale(a * b + c * d, 2 * s.scale))
    }

    /// Require the same strictly positive definite domain for both forms.
    fn wishart_density(
        &mut self,
        x: &[Decimal],
        scale: &[Decimal],
        df: &Decimal,
        logarithm: bool,
    ) -> Decimal {
        let s = match parameters(self, scale, Some(x), df) {
            Ok(s) => s,
            Err(e) => return e,
        };
        let x = match Model::new(self, &vec![Decimal::ZERO; s.mean.len()], x, None) {
            Ok(x) => x,
            Err(e) => return e,
        };
        let Some(f) = factors(&s, &x) else {
            return self.invalid();
        };
        if self.exact || self.p > PRECISION {
            return self.limit();
        }
        for guard in [48, 128, 320] {
            let mut work = Self {
                p: self.p + guard,
                ..Self::DEFAULT
            };
            let log = log_density(&mut work, &f, df);
            if log.is_finite() && !log.is_zero() && log.adjusted() >= 20 - guard as i64 {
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

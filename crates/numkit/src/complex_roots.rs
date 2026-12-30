//! Simultaneous complex root estimates and exact cluster certificates.
//!
//! See [`Polynomial::complex_roots`] for initialization and stopping rules.
//! Use [`Report::certify`] to prove root counts in connected groups of
//! disks by exact arithmetic on the original coefficients.

mod certificate;

use alloc::vec::Vec;

pub use certificate::{RootCover, RootDisk};

use crate::{Complex, Context, ConversionError, Decimal, Polynomial, Status};

/// A polynomial evaluation and simultaneous correction use this precision.
type Z = Complex<Decimal>;

/// Choice of simultaneous iteration. Every correction in a sweep uses
/// the same list of estimates.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Method {
    /// Divide P(z) by the leading coefficient times the product of
    /// differences from the other estimates.
    DurandKerner,
    /// Divide P(z) by P′(z) − P(z) times the sum of reciprocal differences.
    AberthEhrlich,
}

/// Why the iteration stopped. None of these certifies the number,
/// multiplicities or locations of the roots.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Stop {
    /// All residuals rounded to zero at the working precision.
    Zero,
    /// Every proposed correction met the absolute component tolerance.
    Tolerance,
    /// A complete sweep could no longer change any coordinate.
    Resolution,
    /// At least two estimates coincided. The last complete distinct
    /// estimates are retained if a proposed update caused the collision.
    Collision,
    /// A correction required division by zero at the working precision.
    Singular,
    /// The requested number of complete sweeps was exhausted.
    Limit,
}

/// Estimates after the last complete sweep, in initial seed order.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct Report {
    /// The current estimates. There is one entry per degree.
    pub roots: Vec<Complex<Decimal>>,
    /// P(z) evaluated by complex Horner arithmetic at each returned point.
    pub residuals: Vec<Complex<Decimal>>,
    /// Number of complete sweeps, excluding rejected trials.
    pub sweeps: u32,
    /// Largest absolute real or imaginary correction on the last
    /// complete sweep, before rounding the coordinate updates.
    pub last_step: Option<Decimal>,
    /// Stopping reason.
    pub stop: Stop,
}

/// Embed a real coefficient in the complex plane.
const fn real(x: Decimal) -> Z {
    Z::new(x, Decimal::ZERO)
}

/// Compare both coordinates against zero, including signed zeros.
const fn zero(z: &Z) -> bool {
    z.re.is_zero() && z.im.is_zero()
}

/// Detect indistinguishable iterates before computing reciprocal differences.
fn collision(points: &[Z]) -> bool {
    points
        .iter()
        .enumerate()
        .any(|(i, z)| points.iter().take(i).any(|w| z == w))
}

/// Reserve an exact vector capacity, reporting allocation failure as range.
fn reserve<T>(count: usize) -> Result<Vec<T>, ConversionError> {
    let mut values = Vec::new();
    values
        .try_reserve_exact(count)
        .map_err(|_| ConversionError::Range)?;
    Ok(values)
}

/// Seed the Cauchy circle with a phase offset to break conjugate and
/// coordinate symmetries. Rounding the radius is harmless for an estimate.
fn circle(lead: &Decimal, rest: &[Decimal], cx: &mut Context) -> Result<Vec<Z>, ConversionError> {
    let mut radius = Decimal::ZERO;
    for coefficient in rest {
        let ratio = cx.div(coefficient, lead).abs();
        if !ratio.is_finite() || cx.status().intersects(Status::INSUFFICIENT_STORAGE) {
            return Err(ConversionError::Range);
        }
        if ratio > radius {
            radius = ratio;
        }
    }
    radius = cx.add(&radius, &Decimal::ONE);
    let pi = cx.pi();
    if !radius.is_finite()
        || !pi.is_finite()
        || cx.status().intersects(Status::INSUFFICIENT_STORAGE)
    {
        return Err(ConversionError::Range);
    }
    let count = rest.len();
    let denominator = Decimal::from(count.checked_mul(4).ok_or(ConversionError::Range)?);
    let mut points = reserve(count)?;
    for i in 0..count {
        let numerator = i
            .checked_mul(8)
            .and_then(|x| x.checked_add(1))
            .ok_or(ConversionError::Range)?;
        let angle = cx.mul_div(&pi, &Decimal::from(numerator), &denominator);
        let (s, c) = cx.sin_cos(&angle);
        let z = Z::new(cx.mul(&radius, &c), cx.mul(&radius, &s));
        if !z.re.is_finite()
            || !z.im.is_finite()
            || cx.status().intersects(Status::INSUFFICIENT_STORAGE)
        {
            return Err(ConversionError::Range);
        }
        points.push(z);
    }
    Ok(points)
}

/// Simultaneous Horner recurrence for P and, on demand, P′.
fn horner(
    lead: &Decimal,
    rest: &[Decimal],
    z: &Z,
    derivative: bool,
    cx: &mut Context,
) -> Result<(Z, Z), ConversionError> {
    let mut p = real(lead.clone());
    let mut d = real(Decimal::ZERO);
    for coefficient in rest {
        if derivative {
            d = d.mul_with(z, cx)?.add_with(&p, cx)?;
        }
        p = p
            .mul_with(z, cx)?
            .add_with(&real(coefficient.clone()), cx)?;
    }
    Ok((p, d))
}

/// Compute the denominator without first forming P/P′. A stationary
/// point alone need not prevent the Aberth correction.
fn denominator(
    method: Method,
    lead: &Decimal,
    points: &[Z],
    index: usize,
    p: &Z,
    d: &Z,
    cx: &mut Context,
) -> Result<Z, ConversionError> {
    let point = points.get(index).ok_or(ConversionError::Invalid)?;
    let mut product = real(lead.clone());
    let mut sum = real(Decimal::ZERO);
    for (j, other) in points.iter().enumerate() {
        if index == j {
            continue;
        }
        let diff = point.sub_with(other, cx)?;
        if zero(&diff) {
            return Ok(diff);
        }
        match method {
            Method::DurandKerner => product = product.mul_with(&diff, cx)?,
            Method::AberthEhrlich => {
                let reciprocal = real(Decimal::ONE).div_with(&diff, cx)?;
                sum = sum.add_with(&reciprocal, cx)?;
            }
        }
    }
    match method {
        Method::DurandKerner => Ok(product),
        Method::AberthEhrlich => d.sub_with(&p.mul_with(&sum, cx)?, cx),
    }
}

impl Polynomial<'_, Decimal> {
    /// Estimate all roots of a real polynomial.
    ///
    /// Ignore leading zeros. Supply one finite complex starting point
    /// per degree, or `None` for a rotated regular polygon of radius
    /// 1 + max |aᵢ / a₀| for nonleading coefficients aᵢ. Estimates keep
    /// seed order. Custom seeds can help when roots differ greatly in
    /// magnitude. Use `precision` significant digits, rounding ties to even.
    ///
    /// Stop when all computed residuals vanish or both components of every
    /// correction have magnitude at most `tolerance`. A zero tolerance
    /// disables the correction test. A collision, zero denominator, lack
    /// of progress or exhausted sweep budget returns the last complete
    /// estimates with the corresponding [`Stop`] reason. This is an
    /// approximation. Repeated or clustered roots can converge slowly
    /// and rounding can hide a residual even far from a root. Check
    /// residuals at higher precision or use [`Report::certify`].
    ///
    /// ```
    /// use numkit::{Decimal, Polynomial, complex_roots::{Method, Stop}};
    /// let coefficients = [Decimal::ONE, Decimal::ZERO, Decimal::ONE];
    /// let p = Polynomial::new(&coefficients);
    /// let report = p.complex_roots(Method::AberthEhrlich, 40, &Decimal::new(1, 30), 30, None)?;
    /// assert!(matches!(report.stop, Stop::Tolerance | Stop::Zero));
    /// assert_eq!(report.roots.len(), 2);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for the zero polynomial, a
    /// negative tolerance or mismatched seed count, [`ConversionError::NonFinite`]
    /// for nonfinite inputs and [`ConversionError::Range`] for precision outside
    /// `1..=Context::MAX_PRECISION`, arithmetic limits or storage limits.
    /// A nonzero constant returns an empty report with [`Stop::Zero`].
    pub fn complex_roots(
        &self,
        method: Method,
        precision: usize,
        tolerance: &Decimal,
        limit: u32,
        seeds: Option<&[Complex<Decimal>]>,
    ) -> Result<Report, ConversionError> {
        let coefficients = self.coefficients();
        if !tolerance.is_finite() || coefficients.iter().any(|x| !x.is_finite()) {
            return Err(ConversionError::NonFinite);
        }
        let degree = self.degree().ok_or(ConversionError::Invalid)?;
        if *tolerance < Decimal::ZERO || seeds.is_some_and(|s| s.len() != degree) {
            return Err(ConversionError::Invalid);
        }
        let mut cx = Context::new(precision).map_err(|_| ConversionError::Range)?;
        if !crate::coeff::fits(precision as u64) {
            return Err(ConversionError::Range);
        }
        let (head, rest) = coefficients.split_at(coefficients.len() - degree);
        let lead = head.last().ok_or(ConversionError::Invalid)?;
        let mut roots = if let Some(points) = seeds {
            if points
                .iter()
                .any(|z| !z.re.is_finite() || !z.im.is_finite())
            {
                return Err(ConversionError::NonFinite);
            }
            let mut copy = reserve(degree)?;
            copy.extend_from_slice(points);
            copy
        } else if degree == 0 {
            Vec::new()
        } else {
            circle(lead, rest, &mut cx)?
        };
        let mut residuals = reserve(degree)?;
        let mut slopes = reserve(degree)?;
        let mut next = reserve(degree)?;
        let mut sweeps = 0;
        let mut last_step = None;
        let stop = 'search: loop {
            residuals.clear();
            slopes.clear();
            for z in &roots {
                let (p, d) = horner(lead, rest, z, method == Method::AberthEhrlich, &mut cx)?;
                residuals.push(p);
                slopes.push(d);
            }
            if collision(&roots) {
                break Stop::Collision;
            }
            if residuals.iter().all(zero) {
                break Stop::Zero;
            }
            if !tolerance.is_zero() && last_step.as_ref().is_some_and(|step| step <= tolerance) {
                break Stop::Tolerance;
            }
            if sweeps == limit {
                break Stop::Limit;
            }
            next.clear();
            let mut largest = Decimal::ZERO;
            for (i, ((z, p), d)) in roots.iter().zip(&residuals).zip(&slopes).enumerate() {
                if zero(p) {
                    next.push(z.clone());
                    continue;
                }
                let divisor = denominator(method, lead, &roots, i, p, d, &mut cx)?;
                if zero(&divisor) {
                    break 'search Stop::Singular;
                }
                let step = p.div_with(&divisor, &mut cx)?;
                next.push(z.sub_with(&step, &mut cx)?);
                for component in [step.re.abs(), step.im.abs()] {
                    if component > largest {
                        largest = component;
                    }
                }
            }
            if collision(&next) {
                break Stop::Collision;
            }
            sweeps += 1;
            last_step = Some(largest);
            if next == roots {
                break Stop::Resolution;
            }
            core::mem::swap(&mut roots, &mut next);
        };
        Ok(Report {
            roots,
            residuals,
            sweeps,
            last_step,
            stop,
        })
    }
}

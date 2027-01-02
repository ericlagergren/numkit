//! Integer-order Bessel functions of the second kind on the positive real axis.

mod wave;

use super::{
    bessel::{GUARD, argument_ceiling, term_bound, wave_series},
    certified_log, constants,
};
use crate::{BigInt, Context, ConversionError, Decimal, Interval, Operand, Status};

/// Maximum absolute order evaluated by the recurrence.
const ORDER: u32 = 64;
/// Maximum requested significant digits.
const PRECISION: usize = 256;
/// Maximum working precision after second-kind cancellation retries.
const WORK: usize = 640;
/// Supported phase range for the large-argument J and Y kernels.
const WAVE_MAX_ADJUSTED: i64 = 1_572_864;
/// Y's absolute series grows on the exp(x) scale. K additionally
/// decays on the exp(-x) scale, so reserve twice as many digits.
const K_ARGUMENT: usize = WORK - PRECISION - GUARD;
/// Y can use two argument units per spare digit.
const Y_ARGUMENT: usize = 2 * K_ARGUMENT;
/// This bound also keeps 3(1+2(k+1)4001) below the tail factor.
const TERMS: u32 = term_bound(Y_ARGUMENT, WORK);
const _: () = assert!(3 * (1 + 2 * (TERMS + 1) * 4001) < 100_000_000);

/// Finite interval at the current working precision.
type Bounds = Interval<Decimal>;
/// An enclosed result or an arithmetic failure.
type Evaluation = Result<Bounds, ConversionError>;

/// Exact small integer.
fn point(n: u32) -> Evaluation {
    Bounds::singleton(Decimal::from(n))
}

/// Interpret integer endpoints in units of 10^(-w).
fn interval(lo: BigInt, hi: BigInt, w: usize) -> Evaluation {
    let endpoint = |n| {
        let mut y = Decimal::from(n);
        y.exp = -(w as i64);
        y
    };
    Bounds::new(endpoint(lo), endpoint(hi))
}

/// L = γ + ln(x/2), using the original input to enclose ln(x).
fn logarithm(x: &Decimal, w: usize) -> Evaluation {
    let gamma = constants::euler(w);
    let (lo, hi) = certified_log::bounds(x, w, false);
    let (a, b) = certified_log::bounds(&Decimal::from(2), w, false);
    interval(
        lo - b + BigInt::from(gamma.lo),
        hi - a + BigInt::from(gamma.hi),
        w,
    )
}

/// Enclose F = sum (±1)^k (L−H_k) (x/2)^(2k)/(k!)² and G = x F'(x).
/// Use the alternating sign for Y and the positive sign for K.
fn series(
    x: &Decimal,
    u: &Bounds,
    modified: bool,
    c: &mut Context,
) -> Result<(Bounds, Bounds), ConversionError> {
    let ratio = u.square_with(c)?.div_with(&point(4)?, c)?;
    let one = point(1)?;
    let mut magnitude = one.clone();
    let mut weight = logarithm(x, c.p + 8)?;
    let mut f = weight.clone();
    let mut g = one.clone();
    for k in 1..=TERMS {
        magnitude = magnitude.mul_with(&ratio, c)?.div_with(&point(k * k)?, c)?;
        let upper = magnitude.as_bounds().1;
        if *x <= Decimal::from(k + 1) && upper.adjusted() < -(c.p as i64 + 8) {
            // The magnitudes now decrease by at least a factor of four.
            // For |L−H_k| < 4000 and k ≤ TERMS, both omitted tails are
            // strictly smaller than 10^8 times this magnitude.
            let mut error = upper.clone();
            error.exp += 8;
            let tail = Bounds::new(-&error, error)?;
            return Ok((f.add_with(&tail, c)?, g.add_with(&tail, c)?));
        }
        weight = weight.sub_with(&one.div_with(&point(k)?, c)?, c)?;
        let signed = if !modified && k % 2 == 1 {
            magnitude.clone().try_neg()?
        } else {
            magnitude.clone()
        };
        let term = weight.mul_with(&signed, c)?;
        f = f.add_with(&term, c)?;
        // x d/dx brings down 2k and differentiates L once.
        let slope = term.mul_add_with(&point(2 * k)?, &signed, c)?;
        g = g.add_with(&slope, c)?;
    }
    Err(ConversionError::Range)
}

/// Y₀ = 2F/π, K₀ = −F. The negative derivative gives order one.
/// Propagate intervals through the full forward order recurrence.
fn evaluate(x: &Decimal, n: u32, modified: bool, p: usize) -> Evaluation {
    let c = &mut Context {
        p,
        ..Context::DEFAULT
    };
    let u = Bounds::singleton(x.clone())?.round_with(c)?;
    if modified && n != 0 && x.adjusted() < -(p as i64 + 4) {
        // K_n lies strictly below A = 2^(n−1) (n−1)! / x^n.
        // The integral representation gives (A−K_n)/A < x for n≥1.
        let mut leading = point(1)?.div_with(&u, c)?;
        for j in 1..n {
            leading = leading.mul_with(&point(2 * j)?, c)?.div_with(&u, c)?;
        }
        let lower = leading.mul_with(&point(1)?.sub_with(&u, c)?, c)?;
        return Ok(lower.hull(leading));
    }
    let (f, g) = series(x, &u, modified, c)?;
    let (previous, current) = if modified {
        (f.try_neg()?, g.div_with(&u, c)?)
    } else {
        let half = constants::circle(p + 8, 1, 2);
        let half = interval(BigInt::from(half.lo), BigInt::from(half.hi), p + 8)?;
        (
            f.div_with(&half, c)?,
            g.try_neg()?.div_with(&u, c)?.div_with(&half, c)?,
        )
    };
    recurrence(&u, n, modified, previous, current, c)
}

/// Propagate the enclosures of the first two orders through order n.
/// J and Y share the subtraction rule. K uses addition.
fn recurrence(
    u: &Bounds,
    n: u32,
    modified: bool,
    mut previous: Bounds,
    mut current: Bounds,
    c: &mut Context,
) -> Evaluation {
    if n == 0 {
        return Ok(previous);
    }
    for j in 1..n {
        let scaled = current.mul_with(&point(2 * j)?, c)?.div_with(u, c)?;
        let next = if modified {
            scaled.add_with(&previous, c)?
        } else {
            scaled.sub_with(&previous, c)?
        };
        previous = current;
        current = next;
    }
    Ok(current)
}

impl Context {
    /// Integer-order Bessel function of the second kind Yₙ(x), for x > 0.
    /// Y₋ₙ(x) = (−1)ⁿ Yₙ(x). Negative nonzero x signals invalid operation.
    /// At either zero, return the right-hand limit with
    /// [`Status::DIVISION_BY_ZERO`]. At positive infinity, return zero
    /// with the sign given by the order parity rule.
    ///
    /// For positive finite x the computation supports x ≥ 10⁻¹⁰⁰⁰ with
    /// adjusted exponent at most 1,572,864, |n| ≤ 64 and 1 to 256
    /// requested digits. Above 672 use a Hankel expansion. Exceeded limits and
    /// unresolved evaluations give NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut c = Context::new(10)?;
    /// assert_eq!(c.bessel_y(0, &Decimal::ONE).to_string(), "0.08825696422");
    /// assert_eq!(c.bessel_k(0, &Decimal::ONE).to_string(), "0.4210244382");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn bessel_y(&mut self, n: i32, x: &impl Operand) -> Decimal {
        self.second_kind(n, &x.as_decimal(), false)
    }

    /// Integer-order modified Bessel function of the second kind Kₙ(x).
    /// K₋ₙ(x) = Kₙ(x). Either zero gives +∞ with division by zero.
    /// Positive infinity gives +0. For finite positive x the upper
    /// argument limit is 336. Other limits match [`Self::bessel_y`].
    pub fn bessel_k(&mut self, n: i32, x: &impl Operand) -> Decimal {
        self.second_kind(n, &x.as_decimal(), true)
    }

    /// Apply order parity before checking both one-sided rounding limits.
    fn second_kind(&mut self, n: i32, x: &Decimal, modified: bool) -> Decimal {
        if let Some(nan) = self.nan(&[x]) {
            return nan;
        }
        let order = n.unsigned_abs();
        let reflect = !modified && n < 0 && order % 2 == 1;
        if x.is_zero() {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY.with_sign(!modified && !reflect);
        }
        if x.neg {
            return self.invalid();
        }
        if x.is_infinite() {
            return self.round(&Decimal::ZERO.with_sign(reflect));
        }
        if self.exact || self.p > PRECISION || order > ORDER || x.adjusted() < -1000 {
            return self.limit();
        }
        let limit = if modified { K_ARGUMENT } else { Y_ARGUMENT };
        let Some(size) = argument_ceiling(x, limit) else {
            if !modified {
                return self.large_bessel(x, order, true, reflect);
            }
            return self.limit();
        };
        let p = self.p + GUARD + if modified { size } else { size.div_ceil(2) };
        self.round_bessel(p, WORK, reflect, |p| evaluate(x, order, modified, p))
    }

    /// J or Y above its power series range. Resolve the original phase
    /// with the certified trigonometric kernels at each working precision.
    pub(super) fn large_bessel(
        &mut self,
        x: &Decimal,
        n: u32,
        second: bool,
        reflect: bool,
    ) -> Decimal {
        if x.adjusted() > WAVE_MAX_ADJUSTED {
            return self.limit();
        }
        let Some(p) = self.places(GUARD - 32) else {
            return self.limit();
        };
        let work = if second { WORK } else { Self::MAX_PRECISION };
        self.round_bessel(p, work, reflect, |p| {
            // The asymptotic series has an error floor for fixed x. Use
            // the convergent series once x is comparable to the precision.
            if !second && let Some(size) = argument_ceiling(x, 2 * p) {
                wave_series(x, n, size, p)
            } else {
                wave::evaluate(x, n, second, p)
            }
        })
    }

    /// Require both inward endpoint roundings to agree in value and
    /// flags, excluding an exact value anywhere in the open enclosure.
    fn round_bessel(
        &mut self,
        mut p: usize,
        work: usize,
        reflect: bool,
        evaluate: impl Fn(usize) -> Evaluation,
    ) -> Decimal {
        loop {
            let Ok(bounds) = evaluate(p) else {
                return self.limit();
            };
            if !bounds.contains_zero() {
                let (lo, hi) = bounds.into_bounds();
                let (lo, hi) = if reflect { (-hi, -lo) } else { (lo, hi) };
                let round = |v, upper| {
                    let mut scratch = *self;
                    scratch.clear_status();
                    let z = scratch.near(v, upper);
                    (z, scratch.status())
                };
                let (a, flags) = round(&lo, false);
                let (b, other) = round(&hi, true);
                if (a <= lo || a >= hi)
                    && a.total_cmp(&b).is_eq()
                    && flags == other
                    && flags.contains(Status::INEXACT)
                {
                    self.raise(flags);
                    return a;
                }
            }
            if p == work {
                return self.limit();
            }
            p = (2 * p).min(work);
            if !crate::coeff::fits(p as u64) {
                return self.limit();
            }
        }
    }
}

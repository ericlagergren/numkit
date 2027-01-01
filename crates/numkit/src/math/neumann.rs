//! Integer-order Bessel functions of the second kind on the positive real axis.

mod wave;

use super::{
    bessel::{GUARD, argument_ceiling, wave_series},
    certified_log, constants, finer, oscillatory,
};
use crate::{
    BigInt, Context, ConversionError, Decimal, Interval, Operand, Rounding, Status, coeff::fits,
};

/// Finite interval at the current working precision.
type Bounds = Interval<Decimal>;
/// An enclosed result or an arithmetic failure.
type Evaluation = Result<Bounds, ConversionError>;

/// Exact small integer.
fn point(n: impl Into<Decimal>) -> Evaluation {
    Bounds::singleton(n.into())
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

/// Restore a factored power of ten without rounding in the work context.
fn scaled(bounds: Bounds, exponent: i64) -> Evaluation {
    let (mut lo, mut hi) = bounds.into_bounds();
    lo.exp = lo.exp.checked_add(exponent).ok_or(ConversionError::Range)?;
    hi.exp = hi.exp.checked_add(exponent).ok_or(ConversionError::Range)?;
    Bounds::new(lo, hi)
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
    let mut k = 1u64;
    loop {
        let index = u128::from(k);
        magnitude = magnitude
            .mul_with(&ratio, c)?
            .div_with(&point(index * index)?, c)?;
        let upper = magnitude.as_bounds().1;
        if *x <= Decimal::from(index + 1) && upper.adjusted() < -(c.p as i64) {
            // For j >= 0, a_(k+j) <= a_k/4^j and |L-H_(k+j)| is
            // bounded by B(1+j), where B = |L-H_(k-1)| + 1.
            // Summing (1+j)^2/4^j gives 80/27 < 3.
            let mut up = c.with_rounding(Rounding::Ceiling);
            let (lo, hi) = weight.as_bounds();
            let absolute = if lo.total_cmp_abs(hi).is_gt() { lo } else { hi };
            let b = up.add(&absolute.abs(), &Decimal::ONE);
            let factor = up.fma(&Decimal::from(2 * index), &b, &Decimal::ONE);
            let error = up.mul(upper, &factor);
            let error = up.mul(&error, &Decimal::from(3));
            if error.adjusted() < -(c.p as i64) {
                let tail = Bounds::new(-&error, error)?;
                return Ok((f.add_with(&tail, c)?, g.add_with(&tail, c)?));
            }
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
        let slope = term.mul_add_with(&point(2 * index)?, &signed, c)?;
        g = g.add_with(&slope, c)?;
        k = k.checked_add(1).ok_or(ConversionError::Range)?;
    }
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
        let mantissa = Bounds::singleton(Context::mantissa(x))?.round_with(c)?;
        let mut leading = point(1)?.div_with(&mantissa, c)?;
        for j in 1..n {
            leading = leading
                .mul_with(&point(2 * j)?, c)?
                .div_with(&mantissa, c)?;
        }
        let lower = leading.mul_with(&point(1)?.sub_with(&u, c)?, c)?;
        let exponent = (-x.adjusted())
            .checked_mul(i64::from(n))
            .ok_or(ConversionError::Range)?;
        return scaled(lower.hull(leading), exponent);
    }
    let (f, g) = series(x, &u, modified, c)?;
    let (previous, current) = if modified {
        let previous = f.try_neg()?;
        if n == 0 {
            return Ok(previous);
        }
        (previous, g.div_with(&u, c)?)
    } else {
        let half = constants::circle(p + 8, 1, 2);
        let half = interval(BigInt::from(half.lo), BigInt::from(half.hi), p + 8)?;
        let previous = f.div_with(&half, c)?;
        if n == 0 {
            return Ok(previous);
        }
        let slope = g.try_neg()?.div_with(&half, c)?;
        if n == 1 && x.adjusted() < 0 {
            let mantissa = Bounds::singleton(Context::mantissa(x))?.round_with(c)?;
            return scaled(slope.div_with(&mantissa, c)?, -x.adjusted());
        }
        (previous, slope.div_with(&u, c)?)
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
    /// Use a logarithmic series or a Hankel expansion according to the
    /// requested precision and argument. Exhausted working storage gives
    /// NaN with [`Status::INSUFFICIENT_STORAGE`].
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
    /// Positive infinity gives +0. Use a logarithmic series or a
    /// real-axis Laplace expansion for finite positive x.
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
        let Some(p) = self.places(GUARD - 32) else {
            return self.limit();
        };
        if modified {
            // cosh(t) >= 1+t²/2 and cosh(nt) <= exp(nt) in the
            // K integral give K_n(x) < 3 exp(-7x/8) when x >= max(1,2n).
            let tiny_cutoff = 4 * (2i128 - i128::from(self.etiny())).max(1);
            if *x >= Decimal::from(tiny_cutoff.max(2 * i128::from(order))) {
                return self.extreme(false, false);
            }
        }
        // For n >= 1 and 0 < x < 0.01, K_n(x) > x^-n/2 and
        // Y_n(x) < -x^-n/4. See docs/math/bessel-second.md.
        if order != 0
            && x.adjusted() < -2
            && -i128::from(x.adjusted() + 1) * i128::from(order) > i128::from(self.emax) + 2
        {
            return self.extreme(!modified && !reflect, true);
        }
        self.round_bessel(p, reflect, |p| {
            let threshold = if modified { 16 * p } else { 2 * p };
            if let Some(size) = argument_ceiling(x, threshold) {
                let digits = if modified { size } else { size.div_ceil(2) };
                let work = p
                    .checked_add(digits)
                    .filter(|w| *w <= Self::MAX_PRECISION && fits(4 * *w as u64 + 64))
                    .ok_or(ConversionError::Range)?;
                evaluate(x, order, modified, work)
            } else if modified {
                wave::modified(x, order, p)
            } else {
                wave::evaluate(x, order, true, p)
            }
        })
    }

    /// J or Y above its power series range. Resolve the original phase
    /// with the certified trigonometric kernels at each working precision.
    pub(super) fn large_bessel(&mut self, x: &Decimal, n: u32, reflect: bool) -> Decimal {
        let Some(p) = self.places(GUARD - 32) else {
            return self.limit();
        };
        self.round_bessel(p, reflect, |p| {
            // The asymptotic series has an error floor for fixed x. Use
            // the convergent series once x is comparable to the precision.
            if let Some(size) = argument_ceiling(x, 2 * p) {
                wave_series(x, n, size, p)
            } else {
                wave::evaluate(x, n, false, p)
            }
        })
    }

    /// Require both inward endpoint roundings to agree in value and
    /// flags, excluding an exact value anywhere in the open enclosure.
    fn round_bessel(
        &mut self,
        mut p: usize,
        reflect: bool,
        evaluate: impl Fn(usize) -> Evaluation,
    ) -> Decimal {
        loop {
            let Ok(bounds) = evaluate(p) else {
                return self.limit();
            };
            let (lo, hi) = bounds.into_bounds();
            if let Some(y) = oscillatory::project(self, lo, hi, reflect) {
                return y;
            }
            let Some(next) = finer(p) else {
                return self.limit();
            };
            p = next;
        }
    }
}

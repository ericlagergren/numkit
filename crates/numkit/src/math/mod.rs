//! Context-controlled roots, norms and transcendental functions.
//!
//! A method accepts decimal operands and records conditions on the caller's
//! context. Some operations fix their own rounding rule. In particular, sqrt
//! uses nearest even and sqrt_round accepts a direction. Working precision
//! follows from the context and the operands, and grows until the result is
//! certain.

#[cfg(feature = "special")]
mod bessel;
#[cfg(feature = "special")]
mod beta;
#[cfg(feature = "special")]
mod elliptic;

use self::work::Work;
#[cfg(feature = "apb")]
pub(crate) use self::{gamma::factorial, work::pi_bounds};
use crate::{Context, Decimal, MAX_EXPONENT, Operand, Rounding, Small, Status, coeff::fits};

#[cfg(feature = "special")]
mod hankel;
#[cfg(feature = "special")]
mod hypergeometric;
mod roots;

#[cfg(feature = "special")]
mod cauchy;
mod certified_atan;
mod certified_exp;
#[cfg(feature = "special")]
pub(crate) mod clenshaw_curtis;
mod compound;
mod correction;
#[cfg(feature = "special")]
mod exp_integral;

mod constants;
#[cfg(feature = "apb")]
pub(crate) use constants::exp_sum;
#[cfg(feature = "special")]
mod distributions;
mod extended;
#[cfg(feature = "special")]
mod fresnel;
pub(crate) mod gamma;
mod gaussian;
#[cfg(feature = "special")]
mod jacobi;
#[cfg(feature = "special")]
mod lambert;
mod long;
#[cfg(feature = "special")]
mod polylog;

mod means;
#[cfg(feature = "special")]
mod neumann;
mod phase;
#[cfg(feature = "special")]
pub(crate) mod tanh_sinh;

#[cfg(feature = "special")]
mod legendre;
mod odd;
mod trig;
#[cfg(feature = "special")]
mod trig_integrals;
pub(crate) mod window;
mod work;
#[cfg(feature = "special")]
mod zeros;
#[cfg(feature = "special")]
mod zeta;
pub(crate) use trig::Reduced;

// The Hurwitz series uses interval arithmetic throughout.
#[cfg(feature = "special")]
mod hurwitz;

// Logarithms use rigorous integer intervals independently of Work.
mod certified_log;
#[cfg(feature = "apb")]
pub(crate) use certified_log::common_power;

// Entire real solutions of the Airy equation.
#[cfg(feature = "special")]
mod airy;

/// R_mode(−y) = −R_reflected(mode)(y). The two directed tie rules
/// also depend on the sign, including when the result is a signed zero.
#[cfg(feature = "special")]
const fn reflected(mode: Rounding) -> Rounding {
    match mode {
        Rounding::Ceiling => Rounding::Floor,
        Rounding::Floor => Rounding::Ceiling,
        Rounding::HalfCeiling => Rounding::HalfFloor,
        Rounding::HalfFloor => Rounding::HalfCeiling,
        other => other,
    }
}

impl Context {
    /// Computes the square root, rounded to nearest with ties
    /// to even, independently of [`Context::rounding`].
    ///
    /// The preferred exponent is half the operand exponent,
    /// rounded down. A negative nonzero operand signals
    /// [`Status::INVALID_OPERATION`]. Signed zero keeps its sign.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    ///
    /// let mut ctx = Context::new(3)?.with_rounding(Rounding::Ceiling);
    /// assert_eq!(ctx.sqrt(&Decimal::from(2)), Decimal::new(141, 2));
    /// assert_eq!(ctx.sqrt(&Decimal::new(400, 2)).to_string(), "2.0");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn sqrt(&mut self, x: &impl Operand) -> Decimal {
        self.sqrt_with(&x.as_decimal(), Rounding::HalfEven)
    }

    /// Round the integer-root approximation in the requested direction.
    fn sqrt_with(&mut self, x: &Decimal, rounding: Rounding) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_zero() {
            return self.finish(Decimal::raw(x.neg, Small(0), x.exp.div_euclid(2)), false);
        }
        if x.neg {
            return self.invalid();
        }
        if x.is_infinite() {
            return x.clone();
        }
        if let Some(z) = self.root_limbs(x, rounding) {
            return z;
        }
        // Make the exponent even. Euclidean division is
        // important for negative odd exponents. For example,
        // sqrt(9 × 10^-3) = sqrt(90) × 10^-2.
        let mut m = x.coeff.scale(x.exp.rem_euclid(2) as usize);
        let mut e = x.exp.div_euclid(2);
        // A root boundary with p+1 digits has a square of at most 2p+2.
        // Digits below that only show that the root is inexact.
        let mut tail = false;
        if !self.exact
            && let Some((head, cut, lost)) = m.leading(2 * self.p + 6, 2)
        {
            (m, tail) = (head, lost);
            e += (cut / 2) as i64;
        }
        let initial = m.digits().div_ceil(2);
        let shift = if self.exact {
            0
        } else {
            (self.p + 1).saturating_sub(initial)
        };
        // Avoid padding a small perfect square to the requested precision.
        if !tail && shift >= initial && e >= self.etiny() {
            let (root, square) = m.sqrt();
            if square && e + initial as i64 - 1 <= self.emax {
                return self.finish(Decimal::raw(false, root, e), false);
            }
        }
        if !fits(2 * shift as u64) {
            return self.limit();
        }
        m = m.scale(shift * 2);
        let (mut root, square) = m.sqrt();
        // The integer root supplies one guard digit. If its
        // square differs from m, the discarded tail is nonzero
        // and a guard digit of 5 cannot be an exact midpoint.
        let sticky = tail || !square;
        if self.exact && sticky {
            return self.invalid();
        }
        e -= shift as i64;
        if !sticky {
            e += root.strip(shift) as i64;
        }
        let mode = self.rounding;
        self.rounding = rounding;
        let old = self.flags;
        let z = self.finish(Decimal::raw(false, root, e), sticky);
        if !sticky && !z.is_nan() && z.coeff.square() == m {
            self.flags = (self.flags & !Status::ROUNDED) | old;
        }
        self.rounding = mode;
        z
    }
}

#[cfg(feature = "special")]
mod dirichlet;
#[cfg(feature = "special")]
mod incomplete_gamma;
#[cfg(feature = "real")]
pub(crate) use incomplete_gamma::integer as integer_gamma;
#[cfg(feature = "special")]
mod probability;
#[cfg(feature = "special")]
mod weierstrass;

/// Double the working places after an undecided attempt. None means that
/// the allocator refuses the space or that no context has so many digits.
pub(crate) fn finer(places: usize) -> Option<usize> {
    let next = places.checked_mul(2)?;
    (next <= Context::MAX_PRECISION && fits(next as u64)).then_some(next)
}

impl Context {
    /// Whether a refinement can start. An exact context has no room for an
    /// inexact result, and the allocator can refuse p digits.
    fn refinable(&self) -> bool {
        !self.exact && fits(self.p as u64)
    }

    /// Places of a first evaluation. The extra places compensate for
    /// cancellation and argument reduction. The other 32 are guard digits.
    fn places(&self, extra: usize) -> Option<usize> {
        let places = self.p.checked_add(extra)?.checked_add(32)?;
        let valid = !self.exact && places <= Self::MAX_PRECISION && fits(places as u64);
        valid.then_some(places)
    }

    /// The significand of |x| in [1, 10), without its power of ten.
    #[cfg(feature = "special")]
    fn mantissa(x: &Decimal) -> Decimal {
        Decimal::raw(false, x.coeff.clone(), 1 - x.precision() as i64)
    }

    /// Round an inexact approximation, restoring the caller's rounding mode.
    fn approximate(&mut self, x: Decimal, nearest: bool) -> Decimal {
        let old = self.rounding;
        if nearest {
            self.rounding = Rounding::HalfEven;
        }
        self.flags |= Status::INEXACT | Status::ROUNDED;
        if !x.is_zero() && x.adjusted() < self.emin {
            self.flags |= Status::UNDERFLOW;
        }
        let z = self.finish(x, false);
        self.rounding = old;
        z
    }

    /// Produce an out-of-range result without expanding a huge power of ten.
    fn extreme(&mut self, neg: bool, large: bool) -> Decimal {
        if large {
            self.overflow(neg)
        } else {
            self.finish(Decimal::raw(neg, Small(1), self.etiny() - 2), false)
        }
    }

    /// Natural exponential rounded to nearest with ties to even.
    ///
    /// See [`Self::exp_certified`] to use the context's rounding mode.
    pub fn exp(&mut self, x: &impl Operand) -> Decimal {
        self.exponential(&x.as_decimal())
    }

    /// Handle exact and out-of-range cases before constructing the workspace.
    fn exponential(&mut self, x: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_infinite() {
            return if x.neg {
                Decimal::ZERO
            } else {
                Decimal::INFINITY
            };
        }
        if x.is_zero() {
            return Decimal::ONE;
        }
        if x.adjusted() > 18 {
            let r = self.rounding;
            self.rounding = Rounding::HalfEven;
            let z = self.extreme(false, !x.neg);
            self.rounding = r;
            return z;
        }
        if *x == Decimal::ONE {
            let mut dest = self.with_rounding(Rounding::HalfEven);
            let z = dest.constant(constants::natural_base);
            self.flags = dest.flags;
            return z;
        }
        if let Some(z) = self.exp_near_one(x) {
            return z;
        }
        let mut dest = self.with_rounding(Rounding::HalfEven);
        let value = dest.exp_certified(x);
        self.flags = dest.flags;
        value
    }

    /// Near a midpoint, x²/2 can decide the result even when it falls
    /// beyond the last workspace place. Bound exp(x)-1 at the scale of x
    /// before adding one, so that the quadratic term survives.
    fn exp_near_one(&mut self, x: &Decimal) -> Option<Decimal> {
        let adj = x.adjusted();
        // Restrict this path to corrections smaller than a unit at
        // precision p. Further below the midpoint, x itself is negligible.
        let p = self.p as i64;
        if adj < -p - 1 || adj > -2 || 2 * (adj + 1) > -p {
            return None;
        }
        let places = self.places(0)?;
        // For |x| < 0.1 the Taylor remainder after x²/2 is less
        // than |x|³. Thus x + x² (1/2 ± 10^(adj+1)) brackets exp(x)-1.
        // Round the factors outward at short precision. Only the sum
        // with x needs the full precision, especially just below a tie.
        let end = |mode| {
            let mut short = Self::DEFAULT.with_rounding(mode);
            let m = short.round(&x.abs());
            let square = short.mul(&m, &m);
            let radius = Decimal::raw(mode == Rounding::Floor, Small(1), adj + 1);
            let factor = short.add(&Decimal::new(5, 1), &radius);
            let mut work = Self { p: places, ..short };
            let delta = work.fma(&square, &factor, x);
            let mut dest = self.with_rounding(Rounding::HalfEven);
            dest.clear_status();
            let z = dest.add(&Decimal::ONE, &delta);
            (z, dest.status())
        };
        let (lo, flags) = end(Rounding::Floor);
        let (hi, other) = end(Rounding::Ceiling);
        if flags != other || !flags.contains(Status::INEXACT) || !lo.total_cmp(&hi).is_eq() {
            return None;
        }
        self.raise(flags);
        Some(lo)
    }

    /// Euler's number.
    pub fn e(&mut self) -> Decimal {
        self.exp(&Decimal::ONE)
    }

    /// Returns the natural logarithm, rounded to nearest with
    /// ties to even.
    ///
    /// Both signs of zero yield negative infinity. A negative
    /// nonzero operand signals [`Status::INVALID_OPERATION`].
    /// The result for one is exactly zero.
    pub fn ln(&mut self, x: &impl Operand) -> Decimal {
        self.logarithm(&x.as_decimal(), false)
    }

    /// Logarithm to base ten, exact for powers of ten when representable.
    pub fn log10(&mut self, x: &impl Operand) -> Decimal {
        self.logarithm(&x.as_decimal(), true)
    }

    /// Handle logarithm domains and exact powers before series evaluation.
    fn logarithm(&mut self, x: &Decimal, base10: bool) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_zero() {
            return -Decimal::INFINITY;
        }
        if x.neg {
            return self.invalid();
        }
        if x.is_infinite() {
            return Decimal::INFINITY;
        }
        if *x == Decimal::ONE {
            return Decimal::ZERO;
        }
        if base10 && x.is_power_of_ten() {
            // Unlike other exact operations, ignore the context rounding
            // when the integer needs more digits than the precision.
            let mut c = self.with_rounding(Rounding::HalfEven);
            let z = c.round(&Decimal::from(x.adjusted()));
            self.flags = c.flags;
            return z;
        }

        let mut dest = self.with_rounding(Rounding::HalfEven);
        let value = if base10 {
            dest.log10_certified(x)
        } else {
            dest.ln_certified(x)
        };
        self.flags = dest.flags;
        value
    }

    /// Raises `x` to the power `y`.
    ///
    /// Integer powers use exact products while the intermediate
    /// size is practical. A power of one half uses the square-root
    /// kernel with the context rounding mode. Other powers use directed
    /// logarithm and exponential bounds until rounding is determined.
    ///
    /// Zero to the power zero and a negative finite nonzero base
    /// with a fractional exponent signal [`Status::INVALID_OPERATION`].
    pub fn pow(&mut self, x: &impl Operand, y: &impl Operand) -> Decimal {
        self.power(&x.as_decimal(), &y.as_decimal())
    }

    /// Separate integer powers and square roots from logarithmic evaluation.
    fn power(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[x, y]) {
            return n;
        }
        if y.is_zero() {
            return if x.is_zero() {
                self.invalid()
            } else {
                Decimal::ONE
            };
        }
        let integral = y.is_integer();
        if x.neg && !x.is_zero() && !integral {
            return self.invalid();
        }
        let neg = x.neg && integral && y.is_odd();
        if x.is_zero() || x.is_infinite() {
            return if x.is_zero() == y.neg {
                Decimal::INFINITY
            } else {
                Decimal::ZERO
            }
            .with_sign(neg);
        }
        if y.is_infinite() {
            let order = x.cmp_mag(&Decimal::ONE);
            if !order.is_eq() {
                return if order.is_gt() ^ y.neg {
                    Decimal::INFINITY
                } else {
                    Decimal::ZERO
                };
            }
        }
        if integral {
            if let Ok(n) = i64::try_from(y) {
                if n == 1 {
                    return self.round(x);
                }
                if n == -1 {
                    return self.div(&Decimal::ONE, x);
                }

                // Multiply directly when the exact power is comparable to
                // the requested precision, or short in any case. Avoid huge
                // products for a short result of an enormous exponent.
                let digits = (4 * self.p).max(50_000);
                // Bound one-digit bases in blocks. Every such base to
                // the 38th power fits u128. If b^38 < 10^d, then b^n
                // has at most that many digits when n*d <= 38*digits.
                let factors = if let Small(b @ 2..=9) = x.coeff {
                    let d = b.pow(38).ilog10() + 1;
                    (digits as u64 * 38) / u64::from(d)
                } else {
                    (digits / x.precision()) as u64
                };
                let count = n.unsigned_abs();
                if !self.exact
                    && count <= factors
                    && fits(count.saturating_mul(x.precision() as u64))
                {
                    let exponent = (i128::from(x.exp) * i128::from(count))
                        .clamp(-2 * i128::from(MAX_EXPONENT), 2 * i128::from(MAX_EXPONENT))
                        as i64;
                    let v = Decimal::raw(neg, x.coeff.pow(count as usize), exponent);
                    return if n < 0 {
                        self.div(&Decimal::ONE, &v)
                    } else {
                        self.finish(v, false)
                    };
                }
            }
            // Large powers of ten, trailing zeros and exact contexts.
            if let Some(z) = self.integer_power(x, y, neg) {
                return z;
            }
        }
        if self.exact {
            return self.invalid();
        }
        let mag = x.abs();
        if mag == Decimal::ONE {
            return self.approximate(
                Decimal::raw(false, Small(1).scale(self.p - 1), 1 - self.p as i64),
                false,
            );
        }
        if *y == Decimal::new(5, 1) {
            let mut c = *self;
            c.flags = Status::EMPTY;
            // Padding to the full power precision already places the result
            // below Etop. Do not signal a clamp on the intermediate root.
            c.clamp = false;
            let mut z = c.sqrt_with(x, self.rounding);
            if z.is_finite() && !z.is_zero() {
                let room = usize::try_from(z.exp - self.etiny()).unwrap_or(usize::MAX);
                let add = (self.p - z.precision()).min(room);
                z.coeff = z.coeff.scale(add);
                z.exp -= add as i64;
            }
            self.flags |= c.flags | Status::INEXACT | Status::ROUNDED;
            if c.flags.contains(Status::SUBNORMAL) {
                self.flags |= Status::UNDERFLOW;
            }
            return z;
        }
        self.pow_certified(x, y)
    }
}

impl Context {
    /// Euclidean norm, rounded once in the direction of
    /// [`Context::rounding`]. Unlike [`Context::sqrt`], it has no fixed
    /// rounding in the General Decimal Arithmetic specification.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    ///
    /// let one = Decimal::ONE;
    /// let mut ctx = Context::new(3)?.with_rounding(Rounding::Ceiling);
    /// assert_eq!(ctx.hypot(&one, &one), Decimal::new(142, 2));
    /// assert_eq!(ctx.sqrt(&Decimal::from(2)), Decimal::new(141, 2));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn hypot(&mut self, x: &impl Operand, y: &impl Operand) -> Decimal {
        self.norm(&x.as_decimal(), &y.as_decimal())
    }

    /// Bound the norm using only the leading digits of the magnitudes.
    #[expect(
        clippy::indexing_slicing,
        reason = "the scale added to either coefficient is at most p + guard - 1, at most 36"
    )]
    fn prefix_norm(&mut self, a: &Decimal, b: &Decimal) -> Option<Decimal> {
        use crate::{bounded::compact::POW10, limbs};

        if self.exact {
            return None;
        }
        let (guard, half) = match self.p {
            1..=16 | 35 => (2, 50),
            // The two-limb root needs a nonzero high half of the square.
            17 => (4, 5000),
            18..=34 => (3, 500),
            _ => return None,
        };
        let exp = a.adjusted() - self.p as i64 + 1 - guard;
        let prefix = |x: &Decimal| -> Option<(u128, bool)> {
            if x.exp >= exp {
                let Small(c) = x.coeff else { return None };
                Some((c * POW10[(x.exp - exp) as usize], false))
            } else if x.adjusted() < exp {
                Some((0, true))
            } else {
                let (v, lost) = x.coeff.binary_prefix::<2>(exp - x.exp);
                Some((limbs::pair(v?), lost))
            }
        };
        let (x, tx) = prefix(a)?;
        let (y, ty) = prefix(b)?;
        // Each prefix fits 18 digits for the one-limb root and 37 for
        // the two-limb root. Their norm leaves at least three spare bits.
        let (q, r) = if self.p <= 16 {
            let m = x * x + y * y;
            let ([q], [r]) = limbs::decimal_root(([m as u64], [(m >> 64) as u64]));
            (u128::from(q), u128::from(r))
        } else {
            let square = |v| {
                let v = limbs::unpair::<2>(v);
                limbs::mul(v, v)
            };
            let (lo, hi, _) = limbs::accumulate(square(x), square(y), false);
            let (q, r) = limbs::decimal_root((lo, hi));
            (limbs::pair(q), limbs::pair(r))
        };

        if tx || ty {
            // Truncating the nonnegative coordinates reduces the norm by
            // strictly less than sqrt(2) grid units, so q < norm < q + 3.
            // The endpoints must enclose no rounding boundary in between.
            if q % half > half - 3 {
                return None;
            }
        } else if r == 0 {
            // An exact norm preserves the finer input exponent. Leave a
            // preferred exponent below the working grid to the exact sum.
            let ideal = a.exp.min(b.exp);
            if ideal < exp {
                return None;
            }
            let (z, zeros) = limbs::strip_by_inverse(limbs::unpair::<2>(q), ideal - exp);
            return Some(self.finish(
                Decimal::raw(false, Small(limbs::pair(z)), exp + zeros),
                false,
            ));
        }
        // The irrational root of exact prefixes is in (q, q + 1).
        // Both open intervals certify the same cell as q plus a sticky
        // tail. Powers of ten and every coarser half-ulp, including at
        // Etiny, fall on cell boundaries, so this preserves tininess too.
        Some(self.finish(Decimal::raw(false, Small(q), exp), true))
    }

    /// Align exact squares or bound the contribution of a distant operand.
    fn norm(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        if x.is_signaling() || y.is_signaling() {
            return self.nan(&[x, y]).unwrap_or(Decimal::NAN);
        }
        if x.is_infinite() || y.is_infinite() {
            return Decimal::INFINITY;
        }
        if let Some(n) = self.nan(&[x, y]) {
            return n;
        }
        let (a, b) = if x.cmp_mag(y).is_lt() { (y, x) } else { (x, y) };
        if b.is_zero() {
            return self.round(&a.abs());
        }
        let (ae, be) = (2 * a.exp, 2 * b.exp);
        let e = ae.min(be);
        // Both the alignment and the magnitude must be out of reach. b may
        // be comparable to a while carrying many more fractional digits.
        let unit = a
            .exp
            .min(a.adjusted().saturating_sub_unsigned(self.p as u64))
            - 4;
        if !self.exact
            && ae - e > 2 * (a.precision() + self.p) as i64
            && 2 * (b.adjusted() + 1) - a.adjusted() <= unit
        {
            return self.add(&a.abs(), &Decimal::raw(false, Small(1), unit));
        }
        if let Some(result) = self.prefix_norm(a, b) {
            return result;
        }
        if self.exact && !fits(ae.abs_diff(be)) {
            return self.limit();
        }
        let m = a
            .coeff
            .square()
            .scale((ae - e) as usize)
            .add(&b.coeff.square().scale((be - e) as usize));
        self.sqrt_with(&Decimal::raw(false, m, e), self.rounding)
    }
}

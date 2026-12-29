//! Context-controlled roots, norms and transcendental functions.
//!
//! A method accepts decimal operands and records conditions on the caller's
//! context. Some operations fix their own rounding rule. In particular, sqrt
//! uses nearest even and sqrt_round accepts a direction. Working precision
//! follows from the context and the operands, and grows until the result is
//! certain.

mod bessel;
mod beta;
mod bounded;
mod elliptic;

pub(crate) use self::{
    bounded::MATH_PLACES,
    gamma::factorial,
    work::{Work, pi_bounds},
};
use crate::{
    BigUint, Coeff, Context, Decimal, MAX_EXPONENT, Operand, Rounding, Small, Status,
    coeff::fits,
    elementary::approx::{Arg, Exp, Log, Op, Rounded, angle},
};

mod hankel;
mod hypergeometric;
mod roots;

mod cauchy;
mod certified_atan;
mod certified_exp;
pub(crate) mod clenshaw_curtis;
mod compound;
mod correction;
mod exp_integral;

mod constants;
mod distributions;
mod extended;
mod fresnel;
pub(crate) mod gamma;
mod gaussian;
mod jacobi;
mod lambert;
mod long;
mod polylog;

mod means;
mod neumann;
mod phase;
pub(crate) mod tanh_sinh;

mod legendre;
mod trig;
mod trig_integrals;
pub(crate) mod window;
mod work;
mod zeros;
mod zeta;
pub(crate) use trig::Reduced;

// The Hurwitz series uses interval arithmetic throughout.
mod hurwitz;

// Opt-in logarithms use rigorous integer intervals independently of Work.
mod certified_log;

// Entire real solutions of the Airy equation.
mod airy;

/// R_mode(−y) = −R_reflected(mode)(y). The two directed tie rules
/// also depend on the sign, including when the result is a signed zero.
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

mod dirichlet;
mod incomplete_gamma;
pub(crate) use incomplete_gamma::integer as integer_gamma;
mod weierstrass;

/// Double the working places after an undecided attempt. None means that
/// the allocator refuses the space or that no context has so many digits.
fn finer(places: usize) -> Option<usize> {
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

    /// Evaluate with a word kernel for up to 70 digits. None means that the
    /// operands, the range or the rounding need the general path. `nearest`
    /// selects ties to even instead of the context rounding.
    fn quick(&mut self, op: Option<Op>, nearest: bool) -> Option<Decimal> {
        if self.exact {
            return None;
        }
        let mode = if nearest {
            Rounding::HalfEven
        } else {
            self.rounding
        };
        let op = op?;
        let z = self.accept(match self.p {
            ..=16 => op.eval::<2>()?.round(self.p, mode)?,
            17..=34 => op.eval::<3>()?.round(self.p, mode)?,
            35..=70 => op.eval::<5>()?.round(self.p, mode)?,
            _ => return None,
        })?;
        self.flags |= Status::INEXACT | Status::ROUNDED;
        Some(z)
    }

    /// Like [`Self::quick`] for the sine and cosine after one reduction.
    fn quick_pair(&mut self, x: Arg) -> Option<(Decimal, Decimal)> {
        let (sin, cos) = match self.p {
            ..=16 => angle::<2>(x, self.p, self.rounding)?,
            17..=34 => angle::<3>(x, self.p, self.rounding)?,
            35..=70 => angle::<5>(x, self.p, self.rounding)?,
            _ => return None,
        };
        let pair = (self.accept(sin)?, self.accept(cos)?);
        self.flags |= Status::INEXACT | Status::ROUNDED;
        Some(pair)
    }

    /// Accept an inexact result of a word kernel inside the normal range.
    fn accept(&self, (neg, c, exp): Rounded) -> Option<Decimal> {
        // Tininess is decided before rounding, and a value below the least
        // normal number can round up to it.
        let adjusted = exp + self.p as i64 - 1;
        if adjusted <= self.emin || adjusted > self.emax || exp > self.etop() {
            return None;
        }
        let [a, b, x, y] = c;
        let coeff = if x | y == 0 {
            Small(u128::from(b) << 64 | u128::from(a))
        } else {
            let mut n = BigUint::from(u128::from(y) << 64 | u128::from(x));
            n <<= 128;
            Coeff::from(n + (u128::from(b) << 64 | u128::from(a)))
        };
        Some(Decimal::raw(neg, coeff, exp))
    }

    /// Digits lost when a function vanishes at one. The first nonlinear
    /// term is another factor of the difference below the leading one.
    /// Never request more than the full input precision.
    fn near_one(x: &Decimal) -> usize {
        if !(-1..=0).contains(&x.adjusted()) {
            return 0;
        }
        let mut exact = Self::UNLIMITED;
        let gap = exact.sub(&x.abs(), &Decimal::ONE);
        if !gap.is_finite() || gap.is_zero() {
            return x.precision();
        }
        let lost = usize::try_from(-gap.adjusted()).unwrap_or(0);
        (2 * lost).min(x.precision())
    }

    /// Whether the guard digits decide the rounding of an approximation.
    ///
    /// Working errors stay far below 10^12 units of the last place, times
    /// 10^lost where a quotient or a product amplifies them. Digits within
    /// that distance of a representable value or a midpoint leave the
    /// direction open. A result rounded to nearest depends only on its
    /// distance from a midpoint.
    fn resolved(&self, v: &Decimal, lost: usize, nearest: bool) -> bool {
        let digits = v.precision() as i64;
        let cut = (digits - self.p as i64).max(self.etiny() - v.exp);
        let guard = lost as i64 + 14;
        if !v.is_finite() || digits < guard || cut < guard {
            return false;
        }
        if cut > digits {
            // The value lies between zero and half of the least subnormal.
            return true;
        }
        let r = v.coeff.low(cut as usize);
        let error = Small(1).scale(lost + 12);
        let half = Small(5).scale(cut as usize - 1);
        let gap = if r < half { half.sub(&r) } else { r.sub(&half) };
        gap > error && (nearest || (r > error && Small(1).scale(cut as usize).sub(&r) > error))
    }

    /// Evaluate with `extra` places and double them until the rounding is
    /// certain. The evaluation returns an approximation and the digits that
    /// it may lose, as in [`Self::resolved`].
    ///
    /// Callers handle representable results first, and midpoints too if
    /// they are possible. The distance from every other result to the
    /// nearest boundary is positive, so the refinement ends.
    fn refined(
        &mut self,
        extra: usize,
        nearest: bool,
        f: impl Fn(&Work) -> (Decimal, usize),
    ) -> Decimal {
        let Some(mut places) = self.places(extra) else {
            return self.limit();
        };
        loop {
            let (v, lost) = f(&Work::new(places));
            if self.resolved(&v, lost, nearest) {
                return self.approximate(v, nearest);
            }
            let Some(next) = finer(places) else {
                return self.limit();
            };
            places = next;
        }
    }

    /// The significand of |x| in [1, 10), without its power of ten.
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

    /// Natural exponential using guarded half-even arithmetic.
    ///
    /// The general path refines using a guard-digit estimate. For a directed
    /// enclosure check, use [`Self::exp_certified`] with the desired rounding mode.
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
        if let Some(z) = self.quick(Arg::new(x).map(|x| Op::Exp(Exp::Natural, x)), true) {
            return z;
        }
        if let Some(z) = self.exp_near_one(x) {
            return z;
        }
        self.refined(0, true, |w| (w.exp(&w.fixed(x)), 0))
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

        let op = if base10 { Log::Decimal } else { Log::Natural };
        if let Some(z) = self.quick(Arg::new(x).map(|x| Op::Log(op, x)), true) {
            return z;
        }

        if let Some(z) = self.long_logarithm(x, base10) {
            return z;
        }

        // Extra places retain cancellation in ln(1 + epsilon).
        self.refined(Self::near_one(x), true, |w| {
            let mut v = w.ln(x);
            if base10 {
                v = w.div(&v, &w.ln10());
            }
            (w.decimal(&v), 0)
        })
    }

    /// Raises `x` to the power `y`.
    ///
    /// Integer powers use exact products while the intermediate
    /// size is practical. A power of one half uses the square-root
    /// kernel with the context rounding mode. Other powers may
    /// require the logarithm and exponential approximations.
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
        let args = Arg::new(&mag).zip(Arg::new(y));
        if let Some(z) = self.quick(args.map(|(x, y)| Op::Pow(neg, x, y)), false) {
            return z;
        }
        if !integral && let Some(z) = self.fractional_power(&mag, y) {
            return z;
        }
        let extra = if (-1..=0).contains(&x.adjusted()) {
            x.precision()
        } else {
            0
        };
        if y.adjusted() > extra as i64 + 20 {
            return self.extreme(neg, (mag > Decimal::ONE) ^ y.neg);
        }
        if let Some(z) = self.long_power(&mag, y, neg) {
            return z;
        }
        // The exponent multiplies the absolute error of the logarithm.
        let order = usize::try_from(y.adjusted()).unwrap_or(0);
        // Never truncate the required guard: rounding the base to one
        // before multiplying its logarithm can erase the entire exponent.
        let extra = Self::near_one(&mag).saturating_add(order);
        let Some(mut places) = self.places(extra) else {
            return self.limit();
        };
        loop {
            let w = Work::new(places);
            let t = w.mul(&w.ln(&mag), &w.fixed(y));
            if w.below(&t, self.p + 4) {
                // The deviation from one is below every retained digit. Its
                // direction still distinguishes predecessor, one and successor.
                let inward = (mag < Decimal::ONE) ^ y.neg;
                let delta = Decimal::raw(neg ^ inward, Small(1), -(self.p as i64) - 3);
                return self.add(&Decimal::ONE.with_sign(neg), &delta);
            }
            let z = w.exp(&t);
            if self.resolved(&z, order + 1, false) {
                return self.approximate(z.with_sign(neg), false);
            }
            let Some(next) = finer(places) else {
                return self.limit();
            };
            places = next;
        }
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
        let aa = Decimal::raw(false, a.coeff.square(), 2 * a.exp);
        let bb = Decimal::raw(false, b.coeff.square(), 2 * b.exp);
        let e = aa.exp.min(bb.exp);
        // Both the alignment and the magnitude must be out of reach. b may
        // be comparable to a while carrying many more fractional digits.
        let unit = a
            .exp
            .min(a.adjusted().saturating_sub_unsigned(self.p as u64))
            - 4;
        if !self.exact
            && aa.exp - e > 2 * (a.precision() + self.p) as i64
            && 2 * (b.adjusted() + 1) - a.adjusted() <= unit
        {
            return self.add(&a.abs(), &Decimal::raw(false, Small(1), unit));
        }
        if self.exact && !fits(aa.exp.abs_diff(bb.exp)) {
            return self.limit();
        }
        let m = aa
            .coeff
            .scale((aa.exp - e) as usize)
            .add(&bb.coeff.scale((bb.exp - e) as usize));
        self.sqrt_with(&Decimal::raw(false, m, e), self.rounding)
    }
}

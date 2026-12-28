//! Basic arithmetic, quantization and adjacent representable values.

pub(crate) mod assign;
#[cfg_attr(has_allocator_api, clippy::msrv = "1.100.0")]
mod destination;
mod product_division;

use alloc::vec::Vec;
use core::cmp::Ordering;

use crate::{
    Context, Decimal, DecimalOperand, ExactDivisionError, Rounding, Small, Status,
    coeff::Coeff::Large,
};

/// Exponent gap below which aligning a dividend always beats reducing the
/// power of ten.
const RESIDUE: i64 = 512;

impl Decimal {
    /// Returns the exact finite quotient within the limits of [`Context::UNLIMITED`].
    ///
    /// The preferred exponent is the difference of the operand exponents.
    /// At the lower exponent bound, trailing zeros may be removed to
    /// represent the same value exactly.
    /// An exact zero keeps the quotient sign and may have its exponent clamped.
    /// Use [`Context::div`] when a rounded result is acceptable.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs first, then zero divisors (including 0/0).
    /// A repeating expansion and exhaustion of the precision or exponent
    /// range have distinct errors. No rounding fallback is performed.
    ///
    /// ```
    /// use numkit::{Decimal, ExactDivisionError};
    /// let one = Decimal::from(1);
    /// assert_eq!(one.checked_div_exact(&Decimal::from(8))?, Decimal::new(125, 3));
    /// assert_eq!(one.checked_div_exact(&Decimal::from(3)), Err(ExactDivisionError::NonTerminating));
    /// # Ok::<(), ExactDivisionError>(())
    /// ```
    pub fn checked_div_exact(&self, rhs: &Self) -> Result<Self, ExactDivisionError> {
        if !self.is_finite() || !rhs.is_finite() {
            return Err(ExactDivisionError::NonFinite);
        }
        if rhs.is_zero() {
            return Err(ExactDivisionError::DivisionByZero);
        }
        let mut ctx = Context::UNLIMITED;
        let (mut q, sticky) = ctx.finite_div(self, rhs)?;
        // A preferred exponent below Etiny can still represent an exact
        // result. Remove only the zeros needed to reach the lower bound.
        if q.exp < ctx.etiny() && !q.is_zero() {
            let cut =
                usize::try_from(ctx.etiny() - q.exp).map_err(|_| ExactDivisionError::Limit)?;
            if cut >= q.precision() || q.coeff.strip(cut) != cut {
                return Err(ExactDivisionError::Limit);
            }
            q.exp = ctx.etiny();
        }
        let q = ctx.finish(q, sticky);
        // Only a precision or exponent limit can turn a successfully
        // constructed exact coefficient into a nonfinite result in finish.
        if q.is_finite() {
            Ok(q)
        } else {
            Err(ExactDivisionError::Limit)
        }
    }
}

impl Context {
    /// Apply context precision and exponent limits to `x`. An input of
    /// negative zero becomes positive zero except under [`Rounding::Floor`].
    /// Use [`Self::round`] to retain the sign of zero.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    ///
    /// let mut ctx = Context::DEFAULT;
    /// let x = -Decimal::ZERO;
    /// assert!(ctx.round(&x).is_sign_negative());
    /// assert!(!ctx.plus(&x).is_sign_negative());
    /// ```
    pub fn plus(&mut self, x: &Decimal) -> Decimal {
        let mut z = self.round(x);
        if x.is_zero() && self.rounding != Rounding::Floor {
            z.neg = false;
        }
        z
    }

    /// Negate `x` before applying context rounding. This matters when
    /// rounding toward one end of the number line. A NaN keeps its sign.
    ///
    /// ```
    /// use numkit::{Context, Rounding, dec};
    ///
    /// let mut ctx = Context::new(2)?.with_rounding(Rounding::Floor);
    /// let x = dec!(1.23);
    /// assert_eq!(ctx.minus(&x), dec!(-1.3));
    /// assert_eq!(-ctx.plus(&x), dec!(-1.2));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn minus(&mut self, x: &Decimal) -> Decimal {
        if x.is_nan() {
            return self.round(x);
        }
        let mut z = self.finish(-x, false);
        if x.is_zero() && self.rounding != Rounding::Floor {
            z.neg = false;
        }
        z
    }

    /// Take the magnitude before rounding to the context precision.
    /// Use [`Decimal::abs`] for a copy without rounding.
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::new(2)?;
    /// let x = dec!(-1.26);
    /// assert_eq!(ctx.abs(&x), dec!(1.3));
    /// assert_eq!(x.abs(), dec!(1.26));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn abs(&mut self, x: &Decimal) -> Decimal {
        if x.is_nan() {
            self.round(x)
        } else {
            self.finish(x.abs(), false)
        }
    }

    /// Adds `x` and `y`, rounding once to the context precision.
    ///
    /// The preferred exponent is the smaller operand exponent.
    /// Exact cancellation gives positive zero, except when rounding
    /// toward negative infinity.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    ///
    /// let mut ctx = Context::DEFAULT;
    /// let x: Decimal = "1.20".parse()?;
    /// let y: Decimal = "0.3".parse()?;
    /// assert_eq!(ctx.add(&x, &y).to_string(), "1.50");
    /// assert_eq!(ctx.add(&x, &-&x).to_string(), "0.00");
    /// # Ok::<(), numkit::ParseError>(())
    /// ```
    pub fn add(&mut self, x: &impl DecimalOperand, y: &impl DecimalOperand) -> Decimal {
        #[cfg(has_allocator_api)]
        if let Some(allocator) = x.decimal_allocator().or_else(|| y.decimal_allocator()) {
            let mut out = Decimal::zero_in(allocator);
            self.add_into(&mut out, x, y);
            return out.clone_in(crate::allocator::Global);
        }
        self.sum(&x.as_decimal(), &y.as_decimal(), false)
    }

    /// Subtract `y` from `x` and round the difference once. Close operands
    /// can cancel, so digits beyond the context precision in either input
    /// can still determine the result.
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::new(3)?;
    /// assert_eq!(ctx.sub(&dec!(100.01), &dec!(100.00)), dec!(0.01));
    /// assert!(ctx.status().is_empty());
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn sub(&mut self, x: &impl DecimalOperand, y: &impl DecimalOperand) -> Decimal {
        #[cfg(has_allocator_api)]
        if let Some(allocator) = x.decimal_allocator().or_else(|| y.decimal_allocator()) {
            let mut out = Decimal::zero_in(allocator);
            self.sub_into(&mut out, x, y);
            return out.clone_in(crate::allocator::Global);
        }
        self.sum(&x.as_decimal(), &y.as_decimal(), true)
    }

    /// When the higher-exponent operand fills the precision, align the
    /// other operand to its right instead of expanding and then cutting
    /// the entire sum. Cancellation may make the discarded digits significant
    /// again, so commit no flags until the result width is known.
    fn sum_at_precision(
        &mut self,
        a: &Decimal,
        b: &Decimal,
        neg: bool,
        sub: bool,
        out: &mut Vec<u64>,
    ) -> Option<Decimal> {
        // A gap of one decimal word or less leaves the entire fractional
        // part in a u64. Reserve one extra exponent for a possible carry.
        let places = usize::try_from(a.exp - b.exp).ok()?;
        let divisor = *crate::limbs::TEN.get(places)?;
        if self.exact || a.is_zero() || a.exp < self.etiny() || a.exp + self.p as i64 > self.emax {
            return None;
        }
        let width = a.precision();
        if width != self.p || b.precision() > self.p {
            // Alignment can spill an inline operand into a third decimal
            // word even when the rounded result fits inline.
            if let Small(n) = a.coeff
                && (39..=57).contains(&(width + places))
            {
                let (q, reversed, drop, sticky) =
                    b.coeff.aligned_sum(n, places, sub, self.p, out)?;
                let z = Decimal::raw(neg ^ reversed, q, b.exp + drop as i64);
                return Some(self.finish_into(z, sticky));
            }
            return None;
        }
        // With p digits in a and at most p in b, a.exp > b.exp
        // guarantees that the sign of a survives subtraction.
        let (mut q, r) = a.coeff.shifted_sum(&b.coeff, places, sub, out)?;
        let digits = q.digits();
        if digits < self.p || q == Small(0) {
            if let Large(words) = q {
                *out = words;
            }
            return None;
        }
        if digits > self.p {
            // The extra leading digit leaves an explicit guard digit.
            return Some(self.finish_into(Decimal::raw(neg, q, a.exp), r != 0));
        }
        self.flags |= Status::ROUNDED;
        if r != 0 {
            self.flags |= Status::INEXACT;
            let half = r.cmp(&(divisor / 2));
            if self.rounding.increment(neg, q.last(), half) {
                q.increment();
                if q.digits() > self.p {
                    return Some(self.finish_into(Decimal::raw(neg, q, a.exp), false));
                }
            }
        }
        Some(Decimal::raw(neg, q, a.exp))
    }

    /// Combine signs before alignment so subtraction never negates a NaN.
    fn sum(&mut self, x: &Decimal, y: &Decimal, subtract: bool) -> Decimal {
        let ys = y.neg ^ subtract;
        if !x.is_finite() || !y.is_finite() {
            if let Some(n) = self.nan(&[x, y]) {
                return n;
            }
            if x.is_infinite() && y.is_infinite() && x.neg != ys {
                return self.invalid();
            }
            return Decimal::INFINITY.with_sign(if x.is_infinite() { x.neg } else { ys });
        }

        if x.exp != y.exp {
            let (a, b, neg) = if x.exp > y.exp {
                (x, y, x.neg)
            } else {
                (y, x, ys)
            };
            if let Some(z) = self.sum_at_precision(a, b, neg, x.neg != ys, &mut Vec::new()) {
                return z;
            }
        }

        let long = matches!((&x.coeff, &y.coeff), (Large(_), _) | (_, Large(_)));
        if long && let Some(z) = self.sum_limbs(x, y, ys) {
            return z;
        }

        // Equal scales need neither alignment nor an adjusted exponent.
        if x.exp == y.exp {
            let (negative, coeff) = if x.neg == ys {
                (x.neg, x.coeff.add(&y.coeff))
            } else {
                match x.coeff.cmp(&y.coeff) {
                    Ordering::Less => (ys, y.coeff.sub(&x.coeff)),
                    Ordering::Equal => (self.rounding == Rounding::Floor, Small(0)),
                    Ordering::Greater => (x.neg, x.coeff.sub(&y.coeff)),
                }
            };
            return self.finish(Decimal::raw(negative, coeff, x.exp), false);
        }
        // Keep a as the larger magnitude. On subtraction the
        // sign of a survives unless the operands cancel.
        let (a, b, sign) = if x.cmp_mag(y) == Ordering::Less {
            (y, x, ys)
        } else {
            (x, y, x.neg)
        };
        let opposite = x.neg != ys;
        let mut e = a.exp.min(b.exp);
        if a.is_zero() {
            return self.finish(
                Decimal::raw(
                    if opposite {
                        self.rounding == Rounding::Floor
                    } else {
                        sign
                    },
                    Small(0),
                    e,
                ),
                false,
            );
        }

        // Align in limbs when an inline coefficient would overflow.
        if !long
            && a.adjusted() - e >= 37
            && let Some(z) = self.sum_limbs(x, y, ys)
        {
            return z;
        }

        // Beyond the last significant digit plus two guard positions the
        // smaller operand only contributes its sign and whether it is zero.
        let guard = a.exp.min(a.adjusted() - self.p as i64 - 1) - 1;
        let right = if b.exp < guard && (b.is_zero() || b.adjusted() < guard) {
            if self.exact {
                return self.limit();
            }
            e = guard;
            Small(u128::from(!b.is_zero()))
        } else {
            b.coeff.scale((b.exp - e) as usize)
        };
        let left = a.coeff.scale((a.exp - e) as usize);
        let coeff = if opposite {
            left.sub(&right)
        } else {
            left.add(&right)
        };
        let neg = if opposite && coeff == Small(0) {
            self.rounding == Rounding::Floor
        } else {
            sign
        };
        self.finish(Decimal::raw(neg, coeff, e), false)
    }

    /// Whether the exact product of two coefficients fits u128. Limbs only
    /// pay off beyond that.
    #[inline]
    const fn inline_product(x: &Decimal, y: &Decimal) -> bool {
        matches!((&x.coeff, &y.coeff), (Small(a), Small(b)) if a.checked_mul(*b).is_some())
    }

    /// Compute the exact intermediate shared by multiplication and FMA.
    pub(crate) fn product(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        let neg = x.neg ^ y.neg;
        if x.is_infinite() || y.is_infinite() {
            if x.is_zero() || y.is_zero() {
                return self.invalid();
            }
            return Decimal::INFINITY.with_sign(neg);
        }
        Decimal::raw(neg, x.coeff.mul(&y.coeff), x.exp + y.exp)
    }

    /// Multiply `x` and `y`, then round the product to the context precision.
    /// The preferred exponent is the sum of the operand exponents. Use
    /// [`Self::fma`] to add a third value before rounding.
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::new(4)?;
    /// assert_eq!(ctx.mul(&dec!(1.20), &dec!(2.0)).to_string(), "2.400");
    /// assert_eq!(ctx.mul(&dec!(1.234), &dec!(2.5)), dec!(3.085));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn mul(&mut self, x: &impl DecimalOperand, y: &impl DecimalOperand) -> Decimal {
        #[cfg(has_allocator_api)]
        if let Some(allocator) = x.decimal_allocator().or_else(|| y.decimal_allocator()) {
            let mut out = Decimal::zero_in(allocator);
            self.mul_into(&mut out, x, y);
            return out.clone_in(crate::allocator::Global);
        }
        self.multiply(&x.as_decimal(), &y.as_decimal())
    }

    /// Round the exact product once, after handling NaN propagation.
    fn multiply(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[x, y]) {
            return n;
        }
        if !Self::inline_product(x, y)
            && x.is_finite()
            && y.is_finite()
            && let Some(z) = self.product_limbs(x, y)
        {
            return z;
        }
        let p = self.product(x, y);
        self.finish(p, false)
    }

    /// Computes `x × y + z` with a single rounding.
    ///
    /// The exact product can exceed the precision or exponent limits
    /// while the sum still fits. An invalid product, such as infinity
    /// times zero, raises [`Status::INVALID_OPERATION`] before addition.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    ///
    /// let mut ctx = Context::new(3)?;
    /// let (x, y, z) = (Decimal::from(999), Decimal::from(2), Decimal::from(-1997));
    /// assert_eq!(ctx.fma(&x, &y, &z), Decimal::ONE);
    ///
    /// let rounded = ctx.mul(&x, &y);
    /// assert_eq!(ctx.add(&rounded, &z), Decimal::from(3));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn fma(
        &mut self,
        x: &impl DecimalOperand,
        y: &impl DecimalOperand,
        z: &impl DecimalOperand,
    ) -> Decimal {
        #[cfg(has_allocator_api)]
        if let Some(allocator) = x
            .decimal_allocator()
            .or_else(|| y.decimal_allocator())
            .or_else(|| z.decimal_allocator())
        {
            let mut out = Decimal::zero_in(allocator);
            self.fma_into(&mut out, x, y, z);
            return out.clone_in(crate::allocator::Global);
        }
        self.fused(&x.as_decimal(), &y.as_decimal(), &z.as_decimal())
    }

    /// Compute the dot product `a × b + c × d`, rounding only the sum.
    /// Both products keep their low digits even if they exceed the
    /// context precision.
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::new(2)?;
    /// let x = dec!(1.5);
    /// assert_eq!(ctx.mul_add_mul(&x, &x, &x, &x), dec!(4.5));
    /// let rounded = ctx.mul(&x, &x);
    /// assert_eq!(ctx.add(&rounded, &rounded), dec!(4.4));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn mul_add_mul(
        &mut self,
        a: &impl DecimalOperand,
        b: &impl DecimalOperand,
        c: &impl DecimalOperand,
        d: &impl DecimalOperand,
    ) -> Decimal {
        self.products(
            &a.as_decimal(),
            &b.as_decimal(),
            &c.as_decimal(),
            &d.as_decimal(),
            false,
        )
    }

    /// Compute `a × b - c × d`, rounding only the difference. This can
    /// preserve the sign of a determinant when rounding each product
    /// separately would make the two products equal.
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::new(3)?;
    /// let (a, b, c) = (dec!(101), dec!(99), dec!(100));
    /// assert_eq!(ctx.mul(&a, &b), ctx.mul(&c, &c));
    /// assert_eq!(ctx.mul_sub_mul(&a, &b, &c, &c), dec!(-1));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn mul_sub_mul(
        &mut self,
        a: &impl DecimalOperand,
        b: &impl DecimalOperand,
        c: &impl DecimalOperand,
        d: &impl DecimalOperand,
    ) -> Decimal {
        self.products(
            &a.as_decimal(),
            &b.as_decimal(),
            &c.as_decimal(),
            &d.as_decimal(),
            true,
        )
    }

    /// An invalid product takes precedence over NaNs in the other pair.
    fn products(
        &mut self,
        a: &Decimal,
        b: &Decimal,
        c: &Decimal,
        d: &Decimal,
        sub: bool,
    ) -> Decimal {
        if [(a, b), (c, d)]
            .iter()
            .any(|(x, y)| (x.is_infinite() && y.is_zero()) || (x.is_zero() && y.is_infinite()))
        {
            return self.invalid();
        }
        if let Some(n) = self.nan(&[a, b, c, d]) {
            return n;
        }
        if !(Self::inline_product(a, b) && Self::inline_product(c, d))
            && [a, b, c, d].iter().all(|x| x.is_finite())
            && let Some(z) = self.products_limbs([a, b, c, d], sub)
        {
            return z;
        }
        let x = self.product(a, b);
        let y = self.product(c, d);
        self.sum(&x, &y, sub)
    }

    /// Give invalid products priority over a NaN addend.
    fn fused(&mut self, x: &Decimal, y: &Decimal, z: &Decimal) -> Decimal {
        if (x.is_infinite() && y.is_zero()) || (x.is_zero() && y.is_infinite()) {
            return self.invalid();
        }
        if let Some(n) = self.nan(&[x, y, z]) {
            return n;
        }
        if !Self::inline_product(x, y)
            && [x, y, z].iter().all(|v| v.is_finite())
            && let Some(sum) = self.fused_limbs(x, y, z)
        {
            return sum;
        }
        let p = self.product(x, y);
        self.add(&p, z)
    }

    /// Divides `x` by `y`, rounding once even for a subnormal result.
    ///
    /// An exact quotient retains trailing zeros up to the preferred
    /// exponent `x.exponent() - y.exponent()`. In [`Self::UNLIMITED`],
    /// a nonterminating quotient raises [`Status::INVALID_OPERATION`].
    ///
    /// A nonzero finite dividend divided by zero returns a signed
    /// infinity and raises [`Status::DIVISION_BY_ZERO`]. Zero divided
    /// by zero returns a quiet NaN and signals division undefined.
    ///
    /// ```
    /// use numkit::{Context, Status, dec};
    ///
    /// let mut ctx = Context::new(4)?;
    /// assert_eq!(ctx.div(&dec!(1.00), &dec!(2)).to_string(), "0.50");
    /// assert!(ctx.status().is_empty());
    /// assert_eq!(ctx.div(&dec!(1), &dec!(6)), dec!(0.1667));
    /// assert!(ctx.status().contains(Status::INEXACT | Status::ROUNDED));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn div(&mut self, x: &impl DecimalOperand, y: &impl DecimalOperand) -> Decimal {
        #[cfg(has_allocator_api)]
        if let Some(allocator) = x.decimal_allocator().or_else(|| y.decimal_allocator()) {
            let mut out = Decimal::zero_in(allocator);
            self.div_into(&mut out, x, y);
            return out.clone_in(crate::allocator::Global);
        }
        self.divide(&x.as_decimal(), &y.as_decimal())
    }

    /// Select the exact or guarded quotient path after operand conversion.
    fn divide(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[x, y]) {
            return n;
        }
        let neg = x.neg ^ y.neg;
        if x.is_infinite() && y.is_infinite() {
            return self.invalid();
        }
        if x.is_infinite() {
            return Decimal::INFINITY.with_sign(neg);
        }
        if y.is_infinite() {
            self.flags |= Status::CLAMPED;
            return Decimal::raw(neg, Small(0), self.etiny());
        }
        if y.is_zero() {
            if x.is_zero() {
                self.flags |= Status::DIVISION_UNDEFINED;
                return self.invalid();
            }
            self.flags |= Status::DIVISION_BY_ZERO;
            return Decimal::INFINITY.with_sign(neg);
        }
        if let Some(q) = Self::simple_quotient(x, y) {
            return self.finish(q, false);
        }
        if !self.few_blocks(x, y)
            && let Some(q) = self.quotient_limbs(x, y)
        {
            return q;
        }
        match self.scaled_quotient(x, y) {
            Ok((q, sticky)) => self.finish(q, sticky),
            Err(ExactDivisionError::Limit) => self.limit(),
            Err(_) => self.invalid(),
        }
    }

    /// Whether generating a quotient in u128 blocks beats long division. A
    /// divisor below 2^96 leaves room for ten digits per block.
    #[inline]
    fn few_blocks(&self, x: &Decimal, y: &Decimal) -> bool {
        self.p <= 36 && matches!((&x.coeff, &y.coeff), (Small(_), Small(d)) if d >> 96 == 0)
    }

    /// Exact quotient of finite numbers that needs no scaled dividend.
    #[inline]
    fn simple_quotient(x: &Decimal, y: &Decimal) -> Option<Decimal> {
        let neg = x.neg ^ y.neg;
        let exp = x.exp - y.exp;
        if x.is_zero() {
            return Some(Decimal::raw(neg, Small(0), exp));
        }
        let Small(d) = y.coeff else { return None };
        if d == 1 {
            return Some(Decimal::raw(neg, x.coeff.clone(), exp));
        }
        let (q, places) = x.coeff.terminating(d)?;
        Some(Decimal::raw(neg, q, exp - i64::from(places)))
    }

    /// Return the unrounded finite quotient and sticky bit. Preserve the reason
    /// exact coefficient construction failed until the caller can choose
    /// between a typed error and a context condition.
    fn finite_div(&self, x: &Decimal, y: &Decimal) -> Result<(Decimal, bool), ExactDivisionError> {
        match Self::simple_quotient(x, y) {
            Some(q) => Ok((q, false)),
            None => self.scaled_quotient(x, y),
        }
    }

    /// The remaining quotients of nonzero numbers.
    fn scaled_quotient(
        &self,
        x: &Decimal,
        y: &Decimal,
    ) -> Result<(Decimal, bool), ExactDivisionError> {
        let neg = x.neg ^ y.neg;
        let exp = x.exp - y.exp;
        // Keep a guard digit. A successful bound also proves the sticky
        // bit, so it is safe to bypass the exact-quotient probe.
        let shift = self.p as i64 + 1 + y.precision() as i64 - x.precision() as i64;
        if !self.exact
            && let Some(q) = x.coeff.inexact_prefix(&y.coeff, shift, self.p + 2)
        {
            return Ok((Decimal::raw(neg, q, exp - shift), true));
        }
        if matches!(y.coeff, Large(_)) && self.p >= 128 && x.coeff >= y.coeff {
            // Probe for an exact quotient before scaling.
            let (q, r) = x.coeff.div_rem(&y.coeff);
            if r == Small(0) {
                return Ok((Decimal::raw(neg, q, exp), false));
            }
        }
        if self.exact {
            let (a, k) = x.coeff.exact_ratio(&y.coeff)?;
            return Ok((Decimal::raw(neg, a, exp - k as i64), false));
        }

        // Exact division may shed only zeros introduced by scaling.
        let (mut q, r) = if shift >= 0 {
            x.coeff.scaled_div(&y.coeff, shift as usize)
        } else {
            x.coeff.div_rem(&y.coeff.scale((-shift) as usize))
        };
        let mut e = exp - shift;
        if r == Small(0) && shift > 0 {
            e += q.strip(shift as usize) as i64;
        }
        Ok((Decimal::raw(neg, q, e), r != Small(0)))
    }

    /// Divide `x` by `y` and discard the fractional part toward zero,
    /// regardless of the rounding mode. A finite quotient has exponent
    /// zero. If its digits exceed the context precision, the result is
    /// NaN and [`Status::DIVISION_IMPOSSIBLE`] is raised.
    ///
    /// ```
    /// use numkit::{Context, Rounding, Status, dec};
    ///
    /// let mut ctx = Context::new(2)?.with_rounding(Rounding::Floor);
    /// assert_eq!(ctx.div_int(&dec!(-7), &dec!(2)), dec!(-3));
    /// assert!(ctx.div_int(&dec!(100), &dec!(1)).is_nan());
    /// assert!(ctx.status().contains(Status::DIVISION_IMPOSSIBLE));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn div_int(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        self.quot_rem(x, y, false, true).0
    }

    /// Return the remainder `x - q × y` with `q` truncated toward zero.
    /// A nonzero remainder has the sign of `x`. The integer quotient
    /// must fit the context precision even though it is discarded.
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::DEFAULT;
    /// assert_eq!(ctx.rem(&dec!(-7), &dec!(4)), dec!(-3));
    /// assert_eq!(ctx.rem_near(&dec!(-7), &dec!(4)), dec!(1));
    /// ```
    pub fn rem(&mut self, x: &impl DecimalOperand, y: &impl DecimalOperand) -> Decimal {
        #[cfg(has_allocator_api)]
        if let Some(allocator) = x.decimal_allocator().or_else(|| y.decimal_allocator()) {
            let mut out = Decimal::zero_in(allocator);
            self.rem_into(&mut out, x, y);
            return out.clone_in(crate::allocator::Global);
        }
        self.remainder(&x.as_decimal(), &y.as_decimal(), false)
    }

    /// Return `x - q × y` using the nearest integer quotient, breaking
    /// ties toward even regardless of the context's rounding mode.
    /// Unlike [`Self::rem`], the result can have the opposite sign to `x`.
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::DEFAULT;
    /// // Both quotients round to 2.
    /// assert_eq!(ctx.rem_near(&dec!(3), &dec!(2)), dec!(-1));
    /// assert_eq!(ctx.rem_near(&dec!(5), &dec!(2)), dec!(1));
    /// ```
    pub fn rem_near(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        self.remainder(x, y, true)
    }

    /// Discard a quotient known to fit without ever constructing it.
    fn remainder(&mut self, x: &Decimal, y: &Decimal, near: bool) -> Decimal {
        // The quotient has at most two digits more than this difference,
        // even after rounding up.
        if x.exp.saturating_sub(y.exp) >= RESIDUE
            && x.is_finite()
            && y.is_finite()
            && x.adjusted() - y.adjusted() + 2 <= self.p as i64
            && let Some(x) = x.residue(y)
        {
            return self.quot_rem(&x, y, near, false).1;
        }
        self.quot_rem(x, y, near, false).1
    }

    /// Compute [`Self::div_int`] and [`Self::rem`] together, returning
    /// `(quotient, remainder)`. The status includes conditions from both
    /// results. A nonzero finite dividend and a zero divisor produce a
    /// signed infinity for the quotient and a NaN for the remainder.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status, dec};
    ///
    /// let mut ctx = Context::DEFAULT;
    /// let (q, r) = ctx.div_rem(&dec!(-7.50), &dec!(2));
    /// assert_eq!((q, r), (dec!(-3), dec!(-1.50)));
    /// let (q, r) = ctx.div_rem(&Decimal::ONE, &Decimal::ZERO);
    /// assert!(q.is_infinite() && r.is_nan());
    /// assert!(ctx.status().contains(Status::DIVISION_BY_ZERO | Status::INVALID_OPERATION));
    /// ```
    pub fn div_rem(&mut self, x: &Decimal, y: &Decimal) -> (Decimal, Decimal) {
        // Report the union of the quotient and remainder conditions.
        if x.is_finite() && !x.is_zero() && y.is_zero() {
            self.raise(Status::DIVISION_BY_ZERO);
        }
        self.quot_rem(x, y, false, false)
    }

    /// Compute the integer quotient and optionally its signed remainder.
    pub(crate) fn quot_rem(
        &mut self,
        x: &Decimal,
        y: &Decimal,
        near: bool,
        only_q: bool,
    ) -> (Decimal, Decimal) {
        let both = |v: Decimal| (v.clone(), v);
        if let Some(n) = self.nan(&[x, y]) {
            return both(n);
        }
        let neg = x.neg ^ y.neg;
        if x.is_infinite() && y.is_infinite() {
            return both(self.invalid());
        }
        if x.is_zero() && y.is_zero() {
            self.flags |= Status::DIVISION_UNDEFINED;
            return both(self.invalid());
        }
        if x.is_infinite() || y.is_zero() {
            if only_q && y.is_zero() && x.is_finite() {
                self.flags |= Status::DIVISION_BY_ZERO;
            }
            return (
                Decimal::INFINITY.with_sign(neg),
                if only_q {
                    Decimal::ZERO
                } else {
                    self.invalid()
                },
            );
        }
        if y.is_infinite() {
            return (
                Decimal::ZERO.with_sign(neg),
                if only_q { Decimal::ZERO } else { self.round(x) },
            );
        }
        let delta = x.adjusted() - y.adjusted();
        if !x.is_zero() && delta > self.p as i64 {
            self.flags |= Status::DIVISION_IMPOSSIBLE;
            return both(self.invalid());
        }
        let e = x.exp.min(y.exp);
        if x.is_zero() || delta < -1 || (!near && delta < 0) {
            let r = if only_q {
                Decimal::ZERO
            } else if x.is_zero() {
                self.finish(Decimal::raw(x.neg, Small(0), e), false)
            } else {
                self.add(x, &Decimal::raw(x.neg, Small(0), e))
            };
            return (Decimal::ZERO.with_sign(neg), r);
        }
        if only_q
            && !near
            && let Some(q) = x
                .coeff
                .inexact_prefix(&y.coeff, x.exp - y.exp, delta as usize + 1)
        {
            if q.digits() > self.p {
                self.flags |= Status::DIVISION_IMPOSSIBLE;
                return both(self.invalid());
            }
            return (Decimal::raw(neg, q, 0), Decimal::ZERO);
        }
        // Only the operand with the larger exponent needs alignment.
        let scaled;
        let (a, b) = match x.exp.cmp(&y.exp) {
            Ordering::Equal => (&x.coeff, &y.coeff),
            Ordering::Less => {
                scaled = y.coeff.scale((y.exp - e) as usize);
                (&x.coeff, &scaled)
            }
            Ordering::Greater => {
                scaled = x.coeff.scale((x.exp - e) as usize);
                (&scaled, &y.coeff)
            }
        };
        let (mut q, mut r) = a.div_rem(b);
        let mut sign = x.neg;
        // Comparing r with b - r avoids doubling r. On a tie
        // choose the even quotient. Taking the next quotient
        // reverses the sign of the nonzero remainder.
        if near {
            let complement = b.sub(&r);
            let c = r.cmp(&complement);
            if c.is_gt() || (c.is_eq() && q.odd()) {
                q = q.add(&Small(1));
                r = complement;
                sign = !sign;
            }
        }
        if q.digits() > self.p {
            self.flags |= Status::DIVISION_IMPOSSIBLE;
            return both(self.invalid());
        }
        (
            Decimal::raw(neg, q, 0),
            if only_q {
                Decimal::ZERO
            } else {
                self.finish(Decimal::raw(sign, r, e), false)
            },
        )
    }

    /// Round to a multiple of a finite positive step, preferring its
    /// exponent. Half-even and zero-five-up use the integer step count.
    /// The sign of `x` is retained even for a zero result.
    ///
    /// Changing the value raises [`Status::ROUNDED`] and [`Status::INEXACT`].
    /// Discarding only zeros raises [`Status::ROUNDED`]. An infinite input,
    /// invalid step or multiple that cannot be stored exactly returns a quiet
    /// NaN with [`Status::INVALID_OPERATION`]. NaNs propagate as usual.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut ctx = Context::DEFAULT;
    /// let step = Decimal::new(5, 2);
    /// assert_eq!(ctx.round_to_increment(&Decimal::new(1025, 3), &step).to_string(), "1.00");
    /// assert_eq!(ctx.round_to_increment(&Decimal::new(1075, 3), &step).to_string(), "1.10");
    /// ```
    pub fn round_to_increment(&mut self, x: &Decimal, step: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[x, step]) {
            return n;
        }
        if !x.is_finite() || !step.is_finite() || step.neg || step.is_zero() {
            return self.invalid();
        }
        if x.is_zero() {
            return self.finish(Decimal::raw(x.neg, Small(0), step.exp), false);
        }

        let delta = x.adjusted() - step.adjusted();
        let gap = x.exp - step.exp;
        let (mut z, changed) = if delta > self.p.max(x.precision()) as i64 {
            // At this distance even the nearest distinct p-digit result
            // differs by more than one step, including at powers of ten.
            // Test divisibility modulo twice the step in logarithmic work.
            let r = x.coeff.shifted_residue(&step.coeff, gap as u64);
            if r != Small(0) && r != step.coeff {
                return self.invalid();
            }
            let pad = self.p.saturating_sub(x.precision()) as i64;
            let pad = pad.min((x.exp - self.etiny()).max(0));
            (
                Decimal::raw(x.neg, x.coeff.scale(pad as usize), x.exp - pad),
                false,
            )
        } else if delta < -1 {
            // Magnitude below half a step, with a truncated count of zero.
            let m = if self.rounding.increment(x.neg, 0, Ordering::Less) {
                step.coeff.clone()
            } else {
                Small(0)
            };
            (Decimal::raw(x.neg, m, step.exp), true)
        } else {
            // Alignment now grows only with input or destination precision.
            let (count, changed) = self.round_ratio(&x.coeff, &step.coeff, gap, x.neg);
            (
                Decimal::raw(x.neg, count.mul(&step.coeff), step.exp),
                changed,
            )
        };

        // Remove only redundant zeros. Never let finish choose another
        // multiple, even at the subnormal or overflow boundaries.
        if !z.is_zero() {
            let cut = (z.precision() as i64 - self.p as i64)
                .max(self.etiny() - z.exp)
                .max(0);
            if z.adjusted() > self.emax
                || cut >= z.precision() as i64
                || z.coeff.strip(cut as usize) != cut as usize
            {
                return self.invalid();
            }
            z.exp += cut;
        }
        if changed {
            self.raise(Status::ROUNDED | Status::INEXACT);
        } else if z.exp > x.exp.min(step.exp) {
            self.raise(Status::ROUNDED);
        }
        self.finish(z, false)
    }

    /// Rounds `x` to the requested number of fractional places.
    ///
    /// Negative scales round to tens, hundreds, and so on. If the
    /// requested exponent or the rounded coefficient cannot fit,
    /// the result is NaN and [`Status::INVALID_OPERATION`] is raised.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    ///
    /// let mut ctx = Context::DEFAULT.with_rounding(Rounding::HalfEven);
    /// let x = Decimal::new(1245, 3);
    /// assert_eq!(ctx.quantize(&x, 2).to_string(), "1.24");
    /// assert_eq!(ctx.quantize(&Decimal::from(125), -1), Decimal::from(120));
    /// ```
    pub fn quantize(&mut self, x: &Decimal, scale: i64) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        let Some(e) = scale.checked_neg() else {
            return self.invalid();
        };
        if !x.is_finite() || e < self.etiny() || e > self.emax {
            return self.invalid();
        }
        if x.is_zero() {
            return self.finish(Decimal::raw(x.neg, Small(0), e), false);
        }
        if x.adjusted() - e >= self.p as i64 {
            return self.invalid();
        }
        let (mut q, inexact, half) = if x.exp >= e {
            (x.coeff.scale((x.exp - e) as usize), false, Ordering::Less)
        } else {
            x.coeff.discard(e - x.exp, false)
        };
        if inexact && self.rounding.increment(x.neg, q.last(), half) {
            q = q.add(&Small(1));
        }
        let z = Decimal::raw(x.neg, q, e);
        if z.precision() > self.p || z.adjusted() > self.emax {
            return self.invalid();
        }
        if e > x.exp {
            self.flags |= Status::ROUNDED;
        }
        if inexact {
            self.flags |= Status::INEXACT;
        }
        self.finish(z, false)
    }

    /// Round `x` to the exponent stored in `y`. Only the scale of a
    /// finite `y` matters. To supply a number of places directly, use
    /// [`Self::quantize`].
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::DEFAULT;
    /// let price = dec!(4.567);
    /// assert_eq!(ctx.quantize_like(&price, &dec!(0.01)), dec!(4.57));
    /// assert_eq!(ctx.quantize_like(&price, &dec!(3.00)), dec!(4.57));
    /// ```
    pub fn quantize_like(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[x, y]) {
            return n;
        }
        if y.is_infinite() {
            if x.is_infinite() {
                return x.clone();
            }
            return self.invalid();
        }
        self.quantize(x, y.scale())
    }

    /// Round to a whole number using the context's rounding mode,
    /// independently of its precision and exponent limits. For nonzero
    /// inputs, discarding fractional places raises [`Status::ROUNDED`].
    /// A change in value also raises [`Status::INEXACT`].
    ///
    /// ```
    /// use numkit::{Context, Status, dec};
    ///
    /// let mut ctx = Context::new(2)?;
    /// assert_eq!(ctx.round_to_int(&dec!(123.5)), dec!(124));
    /// assert_eq!(ctx.status(), Status::ROUNDED | Status::INEXACT);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn round_to_int(&mut self, x: &Decimal) -> Decimal {
        self.integral(x, self.rounding, true)
    }

    /// Round to a whole number as in [`Self::round_to_int`], leaving
    /// the inexact and rounded flags unchanged.
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::DEFAULT;
    /// assert_eq!(ctx.integral_value(&dec!(2.5)), dec!(2));
    /// assert!(ctx.status().is_empty());
    /// ```
    pub fn integral_value(&mut self, x: &Decimal) -> Decimal {
        self.integral(x, self.rounding, false)
    }

    /// Return the greatest integer less than or equal to `x`.
    /// This rounds toward negative infinity regardless of the context
    /// rounding mode, without raising inexact or rounded.
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::DEFAULT;
    /// assert_eq!(ctx.floor(&dec!(-1.2)), dec!(-2));
    /// assert_eq!(ctx.floor(&dec!(1.2)), dec!(1));
    /// ```
    pub fn floor(&mut self, x: &Decimal) -> Decimal {
        self.integral(x, Rounding::Floor, false)
    }

    /// Return the least integer greater than or equal to `x`.
    /// This rounds toward positive infinity regardless of the context
    /// rounding mode, without raising inexact or rounded.
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::DEFAULT;
    /// assert_eq!(ctx.ceil(&dec!(-1.2)), dec!(-1));
    /// assert_eq!(ctx.ceil(&dec!(1.2)), dec!(2));
    /// ```
    pub fn ceil(&mut self, x: &Decimal) -> Decimal {
        self.integral(x, Rounding::Ceiling, false)
    }

    /// Round to exponent zero and optionally report discarded digits.
    fn integral(&mut self, x: &Decimal, r: Rounding, signal: bool) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.exp >= 0 {
            return x.clone();
        }
        let (mut q, lost, half) = x.coeff.discard(-x.exp, false);
        if lost && r.increment(x.neg, q.last(), half) {
            q = q.add(&Small(1));
        }
        if signal && !x.is_zero() {
            self.flags |= Status::ROUNDED;
            if lost {
                self.flags |= Status::INEXACT;
            }
        }
        Decimal::raw(x.neg, q, 0)
    }

    /// Round `x`, then remove trailing coefficient zeros as far as the
    /// exponent limit allows. Zero gets exponent zero. Use [`Decimal::trim`]
    /// to remove fractional zeros without rounding.
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::new(3)?;
    /// let x = dec!(1199.00);
    /// assert_eq!(ctx.reduce(&x).to_string(), "1.2E+3");
    /// assert_eq!(x.trim().to_string(), "1199");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn reduce(&mut self, x: &Decimal) -> Decimal {
        let mut z = self.round(x);
        if z.is_zero() {
            z.exp = 0;
        } else if z.is_finite() {
            // An exponent gap can exceed usize on 32-bit targets.
            let limit = usize::try_from(self.etop() - z.exp).unwrap_or(usize::MAX);
            z.exp += z.coeff.strip(limit) as i64;
        }
        z
    }

    /// Find the smallest representable number strictly greater than
    /// a finite `x`. The step depends on the precision and magnitude.
    /// Positive infinity stays positive infinity.
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::new(3)?;
    /// assert_eq!(ctx.next_plus(&dec!(1)), dec!(1.01));
    /// assert_eq!(ctx.next_plus(&dec!(1.001)), dec!(1.01));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn next_plus(&mut self, x: &Decimal) -> Decimal {
        self.next(x, false)
    }

    /// Find the largest representable number strictly less than a
    /// finite `x`. At a power of ten the steps on either side can
    /// differ. Negative infinity stays negative infinity.
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::new(3)?;
    /// assert_eq!(ctx.next_minus(&dec!(1)), dec!(0.999));
    /// assert_eq!(ctx.next_plus(&dec!(1)), dec!(1.01));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn next_minus(&mut self, x: &Decimal) -> Decimal {
        self.next(x, true)
    }

    /// Step in the direction selected by the sign of a tiny perturbation.
    fn next(&mut self, x: &Decimal, neg: bool) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_infinite() {
            return if x.neg == neg {
                x.clone()
            } else {
                self.max_finite(x.neg)
            };
        }
        let mut c = self.with_rounding(if neg {
            Rounding::Floor
        } else {
            Rounding::Ceiling
        });
        let z = c.round(x);
        if z != *x {
            return z;
        }
        let step = Decimal::raw(neg, Small(1), self.etiny() - 1);
        c.add(&z, &step)
    }

    /// Step from `x` to its neighbor in the direction of `y`. Equal
    /// values return `x` with the sign of `y`. A step to infinity or
    /// into the subnormal range also records the corresponding flags.
    ///
    /// ```
    /// use numkit::{Context, Decimal, dec};
    ///
    /// let mut ctx = Context::new(3)?;
    /// assert_eq!(ctx.next_toward(&dec!(1), &dec!(0)), dec!(0.999));
    /// assert!(ctx.next_toward(&Decimal::ZERO, &-Decimal::ZERO).is_sign_negative());
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn next_toward(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[x, y]) {
            return n;
        }
        if x == y {
            return x.copy_sign(y);
        }
        let z = self.next(x, x > y);
        if z.is_infinite() {
            self.flags |= Status::OVERFLOW | Status::INEXACT | Status::ROUNDED;
        } else if z.is_zero() || z.adjusted() < self.emin {
            self.flags |= Status::UNDERFLOW | Status::SUBNORMAL | Status::INEXACT | Status::ROUNDED;
            if z.is_zero() {
                self.flags |= Status::CLAMPED;
            }
        }
        z
    }
}

impl Decimal {
    /// Replace a dividend of much larger scale by its residue modulo twice
    /// the divisor. This keeps the remainder and the parity of the quotient.
    /// Return `None` where aligning the operands directly is cheaper.
    pub(crate) fn residue(&self, b: &Self) -> Option<Self> {
        let shift = self.exp.saturating_sub(b.exp);
        // Each squaring reduces a product of two residues by long division.
        if shift < RESIDUE || self.is_zero() || b.is_zero() || shift / 64 < b.precision() as i64 + 8
        {
            return None;
        }
        let m = self.coeff.shifted_residue(&b.coeff, shift.unsigned_abs());
        Some(Self::raw(self.neg, m, b.exp))
    }

    /// Remove trailing fractional zeros without rounding. For a positive
    /// exponent, remove all trailing coefficient zeros. Either sign of
    /// zero retains its sign and gets exponent zero. See [`Context::reduce`]
    /// to round first and strip zeros from the integer part as well.
    ///
    /// ```
    /// use numkit::dec;
    ///
    /// assert_eq!(dec!(1200.00).trim().to_string(), "1200");
    /// assert_eq!(dec!(1.2300).trim().to_string(), "1.23");
    /// ```
    pub fn trim(&self) -> Decimal {
        let mut z = self.clone();
        if z.is_zero() {
            z.exp = 0;
        } else if z.is_finite() {
            let limit = if z.exp > 0 {
                z.precision()
            } else {
                usize::try_from(-z.exp).unwrap_or(usize::MAX)
            };
            z.exp += z.coeff.strip(limit) as i64;
        }
        z
    }
}

impl Context {
    /// Round `x` to the power of ten specified by the integer value of
    /// `y`. For finite inputs this is [`Self::quantize`] with scale `-y`.
    /// A fractional exponent returns NaN and raises [`Status::INVALID_OPERATION`].
    /// See [`Self::quantize_like`] to use the exponent stored in `y` instead.
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::DEFAULT;
    /// let x = dec!(123.456);
    /// assert_eq!(ctx.rescale(&x, &dec!(-2)), dec!(123.46));
    /// assert_eq!(ctx.rescale(&x, &dec!(2)), dec!(100));
    /// ```
    pub fn rescale(&mut self, x: &Decimal, y: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[x, y]) {
            return n;
        }
        if x.is_infinite() && y.is_infinite() {
            return x.clone();
        }
        match i64::try_from(y).ok().and_then(i64::checked_neg) {
            Some(scale) => self.quantize(x, scale),
            None => self.invalid(),
        }
    }
}

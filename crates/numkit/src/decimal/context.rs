//! Precision, exponent bounds, exceptional values and final rounding.

use core::{cmp::Ordering, fmt};

use crate::{
    Decimal, Kind, MAX_EXPONENT, Small, Status, coeff::fits, literal::parse::EXPONENT_LIMIT,
    midpoint::Rounding,
};

/// A precision or exponent bound is out of range.
#[derive(Copy, Clone, Debug, Eq, PartialEq)]
pub struct InvalidContext;

impl fmt::Display for InvalidContext {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("invalid arithmetic context")
    }
}

impl core::error::Error for InvalidContext {}

/// Precision, exponent limits, rounding mode and sticky conditions.
///
/// Use [`Self::eval`] or [`Self::eval_with`] for scoped expressions,
/// or [`Self::checked`] for a block with an automatic trap check.
///
/// Arithmetic accumulates conditions in [`Self::status`]. A trap
/// selects which of these conditions [`Self::check`] reports. It
/// does not cause an immediate panic. Copying a context also
/// copies its current conditions.
///
/// # Examples
///
/// ```
/// use numkit::{Context, Decimal, Status};
///
/// let mut ctx = Context::new(4)?;
/// ctx.traps = Status::INEXACT;
/// let x = ctx.div(&Decimal::ONE, &Decimal::from(3));
///
/// assert_eq!(x.to_string(), "0.3333");
/// assert_eq!(ctx.check(), Err(Status::INEXACT));
/// assert_eq!(ctx.clear_status(), Status::ROUNDED | Status::INEXACT);
/// assert_eq!(ctx.check(), Ok(()));
/// # Ok::<(), numkit::InvalidContext>(())
/// ```
#[derive(Copy, Clone, Debug)]
pub struct Context {
    /// Maximum number of significant digits in a rounded result.
    pub(crate) p: usize,
    /// Minimum adjusted exponent of a normal result.
    pub(crate) emin: i64,
    /// Maximum adjusted exponent of a finite result.
    pub(crate) emax: i64,
    /// Enforce the interchange bound on the stored exponent.
    pub(crate) clamp: bool,
    /// Reject rounding in basic arithmetic.
    pub(crate) exact: bool,
    /// Direction used for rounding.
    pub rounding: Rounding,
    /// Conditions reported by [`check`](Self::check).
    pub traps: Status,
    /// Accumulated conditions, independent of the trap mask.
    pub(crate) flags: Status,
}

impl Default for Context {
    fn default() -> Self {
        Self::DEFAULT
    }
}

impl Context {
    /// Half-even rounding to 16 significant digits, wide exponent limits and no traps.
    pub const DEFAULT: Self = Self {
        p: 16,
        emin: -MAX_EXPONENT,
        emax: MAX_EXPONENT,
        clamp: false,
        exact: false,
        rounding: Rounding::HalfEven,
        traps: Status::EMPTY,
        flags: Status::EMPTY,
    };

    /// The basic default context of the General Decimal Arithmetic
    /// specification. It keeps nine digits, rounds ties away from zero and
    /// traps every condition except [`Status::INEXACT`], [`Status::ROUNDED`],
    /// [`Status::SUBNORMAL`] and [`Status::LOST_DIGITS`].
    ///
    /// The extended default contexts have no traps. For decimal64, use
    /// `Context::DECIMAL64.with_traps(Status::EMPTY)`.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status};
    ///
    /// let mut ctx = Context::BASIC;
    /// let one = Decimal::ONE;
    /// let third = ctx.eval(|d| d(&one) / 3)?;
    /// assert_eq!(third.to_string(), "0.333333333");
    /// assert_eq!(ctx.eval(|d| d(&one) / 0), Err(Status::DIVISION_BY_ZERO));
    /// # Ok::<(), Status>(())
    /// ```
    pub const BASIC: Self = Self {
        p: 9,
        rounding: Rounding::HalfUp,
        traps: Status(
            Status::ALL.0
                & !(Status::ROUNDED.0
                    | Status::INEXACT.0
                    | Status::SUBNORMAL.0
                    | Status::LOST_DIGITS.0),
        ),
        ..Self::DEFAULT
    };

    /// decimal32 arithmetic, including exponent clamping.
    pub const DECIMAL32: Self = Self::ieee(7, 96);

    /// decimal64 arithmetic, including exponent clamping.
    pub const DECIMAL64: Self = Self::ieee(16, 384);

    /// decimal96 arithmetic, including exponent clamping.
    pub const DECIMAL96: Self = Self::ieee(25, 1536);

    /// decimal128 arithmetic, including exponent clamping.
    pub const DECIMAL128: Self = Self::ieee(34, 6144);
    /// Decimal256 arithmetic with exponent clamping.
    pub const DECIMAL256: Self = Self::ieee(70, 1_572_864);

    /// Exact basic arithmetic. Nonterminating quotients are invalid.
    ///
    /// Only memory limits the size of a result. Adding short operands with
    /// very different exponents writes out every digit between them. If the
    /// allocator refuses that much space, signal
    /// [`Status::INSUFFICIENT_STORAGE`]. The precision is
    /// [`Self::MAX_PRECISION`], which is also the width of logical operations.
    pub const UNLIMITED: Self = Self {
        p: Self::MAX_PRECISION,
        exact: true,
        ..Self::DEFAULT
    };

    /// Largest supported precision. Leave room for signed exponent
    /// arithmetic, guard digits, scaled radicands and bit offsets.
    pub const MAX_PRECISION: usize = if usize::BITS <= 32 {
        usize::MAX / 16
    } else {
        (i64::MAX / 128) as usize
    };

    /// Construct a clamped IEEE format with the corresponding normal exponent
    /// range.
    const fn ieee(p: usize, emax: i64) -> Self {
        Self {
            p,
            emax,
            emin: 1 - emax,
            clamp: true,
            traps: Status(
                Status::ALL.0 & !(Status::ROUNDED.0 | Status::INEXACT.0 | Status::SUBNORMAL.0),
            ),
            ..Self::DEFAULT
        }
    }

    /// Create a context with `precision` significant digits, nearest-even
    /// rounding, no traps and an empty status. Precision counts digits on
    /// both sides of the decimal point. Use [`Self::quantize`] to specify
    /// a number of fractional places.
    ///
    /// Only use trusted precision values. A context is cheap to construct, but
    /// operations such as division can allocate space for all requested digits.
    /// The default exponent bounds are ±[`MAX_EXPONENT`]. Set narrower bounds
    /// with [`Self::with_exponents`]. Mathematical functions compute as many
    /// working digits as the precision requires, however long that takes.
    ///
    /// # Errors
    ///
    /// Returns [`InvalidContext`] if `precision` is zero or exceeds
    /// [`Self::MAX_PRECISION`].
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::new(3)?;
    /// assert_eq!(ctx.parse("12.345"), dec!(12.3));
    /// assert_eq!(ctx.parse("0.012345"), dec!(0.0123));
    /// assert!(Context::new(0).is_err());
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub const fn new(precision: usize) -> Result<Self, InvalidContext> {
        if precision == 0 || precision > Self::MAX_PRECISION {
            return Err(InvalidContext);
        }
        Ok(Self {
            p: precision,
            ..Self::DEFAULT
        })
    }

    /// Set the minimum and maximum adjusted exponents of a normal
    /// result. These bounds apply to the leading digit. A subnormal
    /// result may extend down to [`Self::etiny`] with fewer digits.
    ///
    /// # Errors
    ///
    /// Returns [`InvalidContext`] unless `min <= 0 <= max` and both
    /// magnitudes are at most [`MAX_EXPONENT`].
    ///
    /// ```
    /// use numkit::{Context, Status, dec};
    ///
    /// let mut ctx = Context::new(3)?.with_exponents(-2, 2)?;
    /// assert_eq!(ctx.etiny(), -4);
    /// assert!(ctx.is_normal(&dec!(0.01)));
    /// assert!(ctx.is_subnormal(&dec!(0.001)));
    /// assert!(ctx.parse("1000").is_infinite());
    /// assert!(ctx.status().contains(Status::OVERFLOW));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub const fn with_exponents(mut self, min: i64, max: i64) -> Result<Self, InvalidContext> {
        if min < -MAX_EXPONENT || min > 0 || max < 0 || max > MAX_EXPONENT {
            return Err(InvalidContext);
        }
        self.emin = min;
        self.emax = max;
        Ok(self)
    }

    /// Choose the rounding mode for operations that use the context
    /// direction. The precision, trap mask and accumulated flags stay
    /// the same.
    ///
    /// ```
    /// use numkit::{Context, Rounding, dec};
    ///
    /// let mut nearest = Context::new(2)?;
    /// let mut up = nearest.with_rounding(Rounding::Ceiling);
    /// assert_eq!(nearest.parse("1.21"), dec!(1.2));
    /// assert_eq!(up.parse("1.21"), dec!(1.3));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub const fn with_rounding(mut self, r: Rounding) -> Self {
        self.rounding = r;
        self
    }

    /// When enabled, limit the stored exponent to `Emax - precision + 1`.
    /// If the leading digit is in range, appending coefficient zeros
    /// can enforce this limit without changing the value.
    ///
    /// ```
    /// use numkit::{Context, Status};
    ///
    /// let mut ctx = Context::new(3)?.with_exponents(-9, 9)?.with_clamp(true);
    /// let x = ctx.parse("1E+9");
    /// assert_eq!(x.to_string(), "1.00E+9");
    /// assert_eq!(ctx.status(), Status::CLAMPED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub const fn with_clamp(mut self, clamp: bool) -> Self {
        self.clamp = clamp;
        self
    }

    /// Return the maximum number of significant digits in a rounded
    /// result. Exact results may have fewer digits.
    ///
    /// ```
    /// use numkit::Context;
    ///
    /// let mut ctx = Context::new(6)?;
    /// assert_eq!(ctx.precision(), 6);
    /// assert_eq!(ctx.parse("1.20").precision(), 3);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub const fn precision(&self) -> usize {
        self.p
    }

    /// Return the adjusted exponent limits `(Emin, Emax)` for normal
    /// results. [`Self::etiny`] gives the lower limit for subnormals.
    ///
    /// ```
    /// use numkit::Context;
    ///
    /// let ctx = Context::DECIMAL64;
    /// assert_eq!(ctx.exponents(), (-383, 384));
    /// assert_eq!(ctx.etiny(), -398);
    /// ```
    pub const fn exponents(&self) -> (i64, i64) {
        (self.emin, self.emax)
    }

    /// Return the lowest stored exponent, `Emin - precision + 1`.
    /// One unit at this exponent is the smallest positive value
    /// representable in the context.
    ///
    /// ```
    /// use numkit::{Context, Decimal, dec};
    ///
    /// let mut ctx = Context::new(3)?.with_exponents(-2, 2)?;
    /// assert_eq!(ctx.etiny(), -4);
    /// assert_eq!(ctx.next_plus(&Decimal::ZERO), dec!(0.0001));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub const fn etiny(&self) -> i64 {
        self.emin - self.p as i64 + 1
    }

    /// Whether basic arithmetic rejects rounding instead of rounding inexact results.
    pub const fn is_exact(&self) -> bool {
        self.exact
    }

    /// The adjusted exponent limit of a wide workspace.
    pub(crate) const WIDE_EXPONENT: i64 = 2 * MAX_EXPONENT;

    /// Create an unclamped workspace with doubled exponent limits (`±2 * MAX_EXPONENT`)
    /// for intermediate directed bounds whose products or reciprocals exceed [`MAX_EXPONENT`].
    ///
    /// # Errors
    ///
    /// Returns [`InvalidContext`] if `precision` is zero or exceeds [`Self::MAX_PRECISION`].
    pub const fn wide_workspace(
        precision: usize,
        rounding: Rounding,
    ) -> Result<Self, InvalidContext> {
        if precision == 0 || precision > Self::MAX_PRECISION {
            return Err(InvalidContext);
        }
        Ok(Self {
            p: precision,
            emin: -Self::WIDE_EXPONENT,
            emax: Self::WIDE_EXPONENT,
            rounding,
            ..Self::DEFAULT
        })
    }

    /// Highest stored exponent permitted by the current clamp setting.
    pub(crate) const fn etop(&self) -> i64 {
        if self.clamp {
            self.emax - self.p as i64 + 1
        } else {
            self.emax
        }
    }

    /// Merge conditions from another calculation into the accumulated
    /// status. Raising a trapped condition makes [`Self::check`] report
    /// it until the flag is cleared or the trap is disabled.
    ///
    /// ```
    /// use numkit::{Context, Status};
    ///
    /// let mut ctx = Context::DEFAULT.with_traps(Status::INEXACT);
    /// ctx.raise(Status::ROUNDED);
    /// ctx.raise(Status::INEXACT);
    /// assert_eq!(ctx.check(), Err(Status::INEXACT));
    /// assert_eq!(ctx.status(), Status::ROUNDED | Status::INEXACT);
    /// ```
    pub const fn raise(&mut self, status: Status) {
        self.flags.0 |= status.0;
    }

    /// Read all conditions raised since the last reset, including those
    /// outside the trap mask. Successful operations leave earlier flags
    /// set. Use [`Self::clear_status`] to start a fresh calculation.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status};
    ///
    /// let mut ctx = Context::DEFAULT;
    /// ctx.div(&Decimal::ONE, &Decimal::ZERO);
    /// ctx.add(&Decimal::ONE, &Decimal::ONE);
    /// assert_eq!(ctx.status(), Status::DIVISION_BY_ZERO);
    /// ```
    pub const fn status(&self) -> Status {
        self.flags
    }

    /// Return the accumulated conditions and reset them to
    /// [`Status::EMPTY`]. The rounding mode and trap mask are preserved.
    ///
    /// ```
    /// use numkit::{Context, Status};
    ///
    /// let mut ctx = Context::DEFAULT.with_traps(Status::INEXACT);
    /// ctx.raise(Status::INEXACT);
    /// assert_eq!(ctx.clear_status(), Status::INEXACT);
    /// assert!(ctx.status().is_empty());
    /// assert_eq!(ctx.traps, Status::INEXACT);
    /// ```
    pub const fn clear_status(&mut self) -> Status {
        core::mem::replace(&mut self.flags, Status::EMPTY)
    }

    /// Report trapped conditions without clearing them. This examines
    /// the entire accumulated status. Use [`Self::checked`] to test
    /// only the flags raised by a particular block.
    ///
    /// # Errors
    ///
    /// Returns the intersection of accumulated conditions and enabled traps
    /// when nonempty.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status};
    ///
    /// let mut ctx = Context::DEFAULT.with_traps(Status::DIVISION_BY_ZERO);
    /// ctx.div(&Decimal::ONE, &Decimal::ZERO);
    /// assert_eq!(ctx.check(), Err(Status::DIVISION_BY_ZERO));
    /// assert_eq!(ctx.checked(|c| c.plus(&Decimal::ONE)), Ok(Decimal::ONE));
    /// assert_eq!(ctx.check(), Err(Status::DIVISION_BY_ZERO));
    /// ```
    pub const fn check(&self) -> Result<(), Status> {
        self.flags.check_traps(self.traps)
    }

    /// Test whether a finite nonzero operand's leading digit is at
    /// or above the minimum normal exponent. This does not round
    /// the operand or check the upper exponent bound.
    ///
    /// ```
    /// use numkit::{Context, Decimal, dec};
    ///
    /// let ctx = Context::new(3)?.with_exponents(-2, 2)?;
    /// assert!(ctx.is_normal(&dec!(-0.01)));
    /// assert!(!ctx.is_normal(&Decimal::ZERO));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub const fn is_normal(&self, x: &Decimal) -> bool {
        x.is_finite() && !x.is_zero() && x.adjusted() >= self.emin
    }

    /// Test whether a finite nonzero operand's leading digit lies below
    /// the minimum normal exponent. This classification uses the input
    /// as supplied, even if rounding would turn it into zero.
    ///
    /// ```
    /// use numkit::{Context, dec};
    ///
    /// let mut ctx = Context::new(3)?.with_exponents(-2, 2)?;
    /// let x = dec!(0.00001);
    /// assert!(ctx.is_subnormal(&x));
    /// assert!(ctx.round(&x).is_zero());
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub const fn is_subnormal(&self, x: &Decimal) -> bool {
        x.is_finite() && !x.is_zero() && x.adjusted() < self.emin
    }

    /// The radix of the arithmetic. This is `10`, or `1E+1` when the
    /// precision is a single digit.
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    ///
    /// let ten = Context::new(1)?.radix();
    /// assert_eq!(ten, Decimal::from(10));
    /// assert_eq!(ten.precision(), 1);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub const fn radix(&self) -> Decimal {
        if self.p == 1 {
            Decimal::raw(false, Small(1), 1)
        } else {
            Decimal::raw(false, Small(10), 0)
        }
    }

    /// Return the General Decimal Arithmetic class of `x` without
    /// rounding. The result distinguishes signed zeros, quiet and
    /// signaling NaNs, and normal and subnormal magnitudes.
    ///
    /// ```
    /// use numkit::{Context, Decimal, dec};
    ///
    /// let ctx = Context::new(3)?.with_exponents(-2, 2)?;
    /// assert_eq!(ctx.class(&-Decimal::ZERO), "-Zero");
    /// assert_eq!(ctx.class(&dec!(0.001)), "+Subnormal");
    /// assert_eq!(ctx.class(&Decimal::SNAN), "sNaN");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub const fn class(&self, x: &Decimal) -> &'static str {
        match (x.kind, x.neg) {
            (Kind::Quiet, _) => "NaN",
            (Kind::Signaling, _) => "sNaN",
            (Kind::Infinite, true) => "-Infinity",
            (Kind::Infinite, false) => "+Infinity",
            (_, s) if x.is_zero() => {
                if s {
                    "-Zero"
                } else {
                    "+Zero"
                }
            }
            (_, s) if x.adjusted() < self.emin => {
                if s {
                    "-Subnormal"
                } else {
                    "+Subnormal"
                }
            }
            (_, true) => "-Normal",
            _ => "+Normal",
        }
    }

    /// Borrow an operand from an optional input. A present value is
    /// returned unchanged, including a NaN. A missing value raises
    /// [`Status::INVALID_OPERATION`].
    ///
    /// # Errors
    ///
    /// A missing operand signals invalid operation and returns a quiet NaN in
    /// `Err`.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Status};
    ///
    /// let mut ctx = Context::DEFAULT;
    /// let x = Decimal::ONE;
    /// assert_eq!(ctx.require_operand(Some(&x)), Ok(&x));
    /// assert!(ctx.require_operand(None).is_err_and(|v| v.is_nan()));
    /// assert_eq!(ctx.status(), Status::INVALID_OPERATION);
    /// ```
    pub const fn require_operand<'a>(
        &mut self,
        operand: Option<&'a Decimal>,
    ) -> Result<&'a Decimal, Decimal> {
        match operand {
            Some(x) => Ok(x),
            None => Err(self.invalid()),
        }
    }

    /// Signal an invalid operation and return a quiet NaN.
    pub const fn signal_invalid(&mut self) -> Decimal {
        self.invalid()
    }

    /// Report a result that needs too much storage or precision and return a quiet NaN.
    pub const fn signal_insufficient_storage(&mut self) -> Decimal {
        self.limit()
    }

    /// Signal overflow and select infinity or the largest finite magnitude according to the rounding mode.
    pub fn signal_overflow(&mut self, negative: bool) -> Decimal {
        self.overflow(negative)
    }

    /// Produce a nonzero magnitude strictly below the smallest subnormal and round it in this context.
    pub fn signal_underflow(&mut self, negative: bool) -> Decimal {
        self.finish(Decimal::raw(negative, Small(1), self.etiny() - 2), false)
    }

    /// Propagate the first signaling NaN among `args`, falling back to the first quiet NaN.
    #[inline]
    pub fn propagate_nan(&mut self, args: &[&Decimal]) -> Option<Decimal> {
        self.nan(args)
    }

    /// Round a finite value constructed from a sign, coefficient, exponent, and sticky tail bit.
    /// Any `i64` exponent is accepted. A sticky tail is less than one unit of
    /// the coefficient, which must include at least one explicit guard digit.
    pub fn finish_coefficient(
        &mut self,
        negative: bool,
        coefficient: crate::DecimalUint,
        exponent: i64,
        sticky: bool,
    ) -> Decimal {
        let coeff = coefficient.into_coeff_global();
        // As with a parsed exponent, first bound the input well outside
        // every context so exponent arithmetic has room for rounding.
        let exponent = exponent.clamp(-EXPONENT_LIMIT, EXPONENT_LIMIT);
        self.finish(Decimal::raw(negative, coeff, exponent), sticky)
    }

    /// Signal an invalid operation and return a quiet NaN.
    pub(crate) const fn invalid(&mut self) -> Decimal {
        self.raise(Status::INVALID_OPERATION);
        Decimal::NAN
    }

    /// Report a result that needs too much storage or precision.
    pub(crate) const fn limit(&mut self) -> Decimal {
        self.raise(Status::INSUFFICIENT_STORAGE);
        Decimal::NAN
    }

    /// Propagate the first signaling NaN, falling back to the first quiet
    /// NaN.
    #[inline]
    pub(crate) fn nan(&mut self, args: &[&Decimal]) -> Option<Decimal> {
        if args.iter().all(|x| x.is_finite()) {
            return None;
        }
        self.diagnostic(args)
    }

    /// Operands that are not all finite, which can still be infinities.
    #[cold]
    #[inline(never)]
    fn diagnostic(&mut self, args: &[&Decimal]) -> Option<Decimal> {
        // Signaling NaNs take priority over quiet NaNs. Within
        // each class propagate the leftmost diagnostic.
        let x = args
            .iter()
            .find(|x| x.is_signaling())
            .or_else(|| args.iter().find(|x| x.is_nan()))?;
        if x.is_signaling() {
            self.raise(Status::INVALID_OPERATION);
        }
        let mut y = (*x).clone();
        y.kind = Kind::Quiet;
        let max = self.p - usize::from(self.clamp);
        if y.precision() > max {
            y.coeff = y.coeff.low(max);
        }
        Some(y)
    }

    /// Largest finite magnitude with the requested sign.
    pub(crate) fn max_finite(&mut self, neg: bool) -> Decimal {
        if !fits(self.p as u64) {
            return self.limit();
        }
        Decimal::raw(
            neg,
            crate::Coeff::nines(
                self.p,
                #[cfg(has_allocator_api)]
                &crate::allocator::Global,
            ),
            self.emax - self.p as i64 + 1,
        )
    }

    /// Raise overflow conditions and choose the result class.
    fn overflow_is_infinite(&mut self, neg: bool) -> bool {
        self.flags |= Status::OVERFLOW | Status::INEXACT | Status::ROUNDED;
        self.rounding.increment(neg, 9, Ordering::Greater)
    }

    /// Signal overflow and select infinity or the largest finite magnitude.
    pub(crate) fn overflow(&mut self, neg: bool) -> Decimal {
        if self.overflow_is_infinite(neg) {
            Decimal::INFINITY.with_sign(neg)
        } else {
            self.max_finite(neg)
        }
    }

    /// Round `x` once to the precision and exponent range of this context.
    /// Discarding only trailing zeros raises [`Status::ROUNDED`] without
    /// [`Status::INEXACT`]. The sign of zero is preserved.
    ///
    /// ```
    /// use numkit::{Context, Status, dec};
    ///
    /// let mut ctx = Context::new(3)?;
    /// assert_eq!(ctx.round(&dec!(1.230)).to_string(), "1.23");
    /// assert_eq!(ctx.clear_status(), Status::ROUNDED);
    /// assert_eq!(ctx.round(&dec!(1.235)), dec!(1.24));
    /// assert!(ctx.status().contains(Status::INEXACT));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn round<#[cfg(has_allocator_api)] A: crate::DecimalAllocator>(
        &mut self,
        x: &allocated!(A, Decimal),
    ) -> Decimal {
        self.rounded(x)
    }

    /// A sticky remainder is strictly less than one unit of the input coefficient.
    /// Callers supply at least one explicit guard digit when sticky is set.
    pub(crate) fn finish(&mut self, mut x: Decimal, sticky: bool) -> Decimal {
        if !x.is_finite() {
            return self.nan(&[&x]).unwrap_or(x);
        }
        self.finish_finite(&mut x, sticky);
        x.compact()
    }

    /// Replace a result in its own allocator when it cannot be represented.
    fn storage_failure<#[cfg(has_allocator_api)] A: crate::allocator::Allocator + Clone>(
        &mut self,
        x: &mut allocated!(A, Decimal),
    ) {
        self.raise(Status::INSUFFICIENT_STORAGE);
        x.kind = Kind::Quiet;
        x.neg = false;
        x.exp = 0;
        x.coeff = Small(0);
    }

    /// Round an owned finite coefficient without changing allocators. The
    /// same guard digit, exponent bounds and status rules apply to all outputs.
    pub(crate) fn finish_finite<
        #[cfg(has_allocator_api)] A: crate::allocator::Allocator + Clone,
    >(
        &mut self,
        x: &mut allocated!(A, Decimal),
        sticky: bool,
    ) {
        debug_assert!(x.is_finite());
        if x.is_zero() && !sticky {
            let e = x.exp.clamp(self.etiny(), self.etop());
            if e != x.exp {
                self.flags |= Status::CLAMPED;
                x.exp = e;
            }
            return;
        }

        // Stored decimal limbs make the exact digit count constant time.
        let digits = x.precision() as i64;
        let mut adjusted = x.exp + digits - 1;
        // Detect tininess before rounding. A subnormal can
        // round up to the smallest normal number.
        let tiny = adjusted < self.emin;
        if tiny {
            self.flags |= Status::SUBNORMAL;
        }
        // Both precision and Etiny can force digits out.
        // Taking the larger cut avoids rounding twice when
        // the first cut would have produced an exact tie.
        let precision_cut = if self.exact {
            0
        } else {
            digits - self.p as i64
        };
        let cut = precision_cut.max(self.etiny() - x.exp).max(0);
        if cut > 0 || sticky {
            if self.exact {
                self.storage_failure(x);
                return;
            }
            self.flags |= Status::ROUNDED;
            let coeff = core::mem::replace(&mut x.coeff, Small(0));
            let (mut q, inexact, half) = coeff.discard_owned(cut, sticky, digits);
            if inexact {
                self.flags |= Status::INEXACT;
                if tiny {
                    self.flags |= Status::UNDERFLOW;
                }
                if self.rounding.increment(x.neg, q.last(), half) {
                    q.increment_in(
                        #[cfg(has_allocator_api)]
                        &x.alloc,
                    );
                }
            }
            x.exp += cut;
            let kept = q.digits();
            adjusted = x.exp + kept as i64 - 1;
            // Rounding 99...9 up produces a power of ten.
            // Moving its last zero into the exponent is exact.
            if kept > self.p {
                q = q.discard_owned(1, false, kept as i64).0;
                x.exp += 1;
            }
            x.coeff = q;
            if x.is_zero() {
                self.flags |= Status::CLAMPED;
                x.exp = x.exp.min(self.etop());
                return;
            }
        }
        if adjusted > self.emax {
            if self.overflow_is_infinite(x.neg) {
                x.kind = Kind::Infinite;
                x.exp = 0;
                x.coeff = Small(0);
            } else if !fits(self.p as u64) {
                self.storage_failure(x);
            } else {
                x.coeff = crate::Coeff::nines(
                    self.p,
                    #[cfg(has_allocator_api)]
                    &x.alloc,
                );
                x.exp = self.emax - self.p as i64 + 1;
            }
            return;
        }
        if x.exp > self.etop() {
            let pad = (x.exp - self.etop()) as u64;
            if !fits(x.precision() as u64 + pad) {
                self.storage_failure(x);
                return;
            }
            let q = core::mem::replace(&mut x.coeff, Small(0));
            x.coeff = q.scale_owned(
                pad as usize,
                #[cfg(has_allocator_api)]
                &x.alloc,
            );
            x.exp = self.etop();
            self.flags |= Status::CLAMPED;
        }
    }

    /// Parses a literal and rounds it in this context.
    ///
    /// An invalid literal returns a quiet NaN and raises
    /// [`Status::CONVERSION_SYNTAX`] with [`Status::INVALID_OPERATION`].
    /// An exponent of any length is valid and can overflow or underflow.
    /// Use `s.parse::<Decimal>()` to parse exactly and handle a syntax
    /// error or an unsupported exponent as a `Result`.
    ///
    /// ```
    /// use numkit::{Context, Status, dec};
    ///
    /// let mut ctx = Context::new(3)?;
    /// assert_eq!(ctx.parse("12.35"), dec!(12.4));
    /// assert!(ctx.clear_status().contains(Status::INEXACT));
    /// assert!(ctx.parse("12 cents").is_nan());
    /// assert!(ctx.status().contains(Status::CONVERSION_SYNTAX));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn parse(&mut self, s: &str) -> Decimal {
        match Decimal::scan(s) {
            Ok(x) if x.is_nan() => {
                if x.coeff != Small(0) && x.precision() > self.p - usize::from(self.clamp) {
                    self.flags |= Status::CONVERSION_SYNTAX;
                    self.invalid()
                } else {
                    x
                }
            }
            Ok(x) => self.finish(x, false),
            Err(_) => {
                self.flags |= Status::CONVERSION_SYNTAX;
                self.invalid()
            }
        }
    }
}

impl Decimal {
    /// Returning operations can shed excess capacity after a large cut.
    pub(super) fn compact(mut self) -> Self {
        if let crate::Coeff::Large(w) = &mut self.coeff
            && w.capacity() / 4 > w.len()
        {
            w.shrink_to_fit();
        }
        self
    }
}

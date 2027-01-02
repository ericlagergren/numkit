//! Finite inclusive bounds with outward rounding.
//!
//! Independent inputs allow each endpoint combination. Reusing a variable
//! can introduce impossible combinations, so square has a dedicated path
//! for intervals crossing zero. The endpoint and rounding-target traits
//! separate directed arithmetic from the stronger monotonicity requirement
//! for a unique rounded destination.

use core::fmt;

use crate::{
    Arithmetic, Bid32, ConversionError, Convert, DecimalExpRound, DecimalInterchange, Mean,
    Operand, Rounding,
    Rounding::{Ceiling, Floor},
    Status,
    operators::{accumulate, check, negate, operators},
};
#[cfg(feature = "apd")]
use crate::{Classify, Context, Decimal, FloatContext};

/// A pair of ordered, finite endpoints. Both endpoints are included.
///
/// Use [`Interval::enclose`] when converting a value that might require
/// rounding. A singleton represents the supplied decimal exactly.
///
/// ```
/// use numkit::{Fixed64, Interval};
/// type Cents = Fixed64<2>;
/// let dollar = Interval::singleton(Cents::from_raw(100))?;
/// let three = Interval::singleton(Cents::from_raw(300))?;
/// let share = dollar.try_div(three)?;
/// assert_eq!(share.bounds(), (Cents::from_raw(33), Cents::from_raw(34)));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
#[must_use]
pub struct Interval<T> {
    /// Least element.
    lo: T,
    /// Greatest element.
    hi: T,
}

// Enclose every result, rounding outward. Overflow and a divisor enclosure
// that contains zero panic.
operators! {
    [T: IntervalEndpoint] Interval<T>, [];
    + |a, b| check(a.try_add(*b));
    - |a, b| check(a.try_sub(*b));
    * |a, b| check(a.try_mul(*b));
    / |a, b| check(a.try_div(*b));
}
negate!([T: IntervalEndpoint] Interval<T>, []; |a| check(a.try_neg()));
accumulate!([T: IntervalEndpoint] Interval<T>, []; check(Self::singleton(T::ORIGIN)), check(Self::enclose(&Bid32::ONE)));

// Sums and products are exact. Quotients use the default precision.
#[cfg(feature = "apd")]
operators! {
    [] Interval<Decimal>, [];
    + |a, b| check(a.add_with(b, &mut { Context::UNLIMITED }));
    - |a, b| check(a.sub_with(b, &mut { Context::UNLIMITED }));
    * |a, b| check(a.mul_with(b, &mut { Context::UNLIMITED }));
    / |a, b| check(a.div_with(b, &mut { Context::DEFAULT }));
}
#[cfg(feature = "apd")]
negate!([] Interval<Decimal>, []; |a| check(a.clone().try_neg()));
#[cfg(feature = "apd")]
accumulate!([] Interval<Decimal>, []; check(Self::singleton(Decimal::ZERO)), check(Self::singleton(Decimal::ONE)));

/// Types with directed arithmetic suitable for interval endpoints.
/// Implemented by the fixed-width numeric types, including runtime scales.
pub trait IntervalEndpoint: Arithmetic + Convert + Copy + sealed::Directed {}
impl<T: Arithmetic + Convert + Copy + sealed::Directed> IntervalEndpoint for T {}

/// A destination with monotone numerical rounding for [`Interval::try_round_to`].
///
/// Sealed to the IEEE decimal words, compile-time `Fixed*` types and
/// [`crate::Numeric`]. Runtime-scale types can be inputs, but the scale
/// selected when a coefficient overflows can change the rounding grid.
pub trait IntervalTarget: IntervalEndpoint + sealed::Round {}
impl<T: IntervalEndpoint + sealed::Round> IntervalTarget for T {}

/// Decimal places for a positive point within half the first rounding gap.
#[cfg(any(feature = "apb", feature = "real"))]
pub(crate) const fn rounding_proxy_scale<D: IntervalTarget>() -> i64 {
    // One fractional place also suffices when the quantum is an integer.
    let scale = 1 - D::MIN_QUANTUM_EXPONENT;
    if scale < 1 { 1 } else { scale }
}

#[cfg(feature = "apd")]
mod atan;
mod cancel;
mod functions;
mod overlap;
pub(crate) use functions::reciprocal;
pub use overlap::Overlap;
mod powers;
#[cfg(feature = "apd")]
mod queries;
mod relations;
#[cfg(feature = "apd")]
mod roots;
mod text;
mod trig;

/// Keep all outward rounding in the existing decimal kernels.
mod sealed {
    use crate::{
        Compact64, ConversionError, Convert, DecimalFixed, DecimalInterchange, DotNetDecimal,
        Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, Operand, Rounding, Scaled96,
        Scaled128, Scaled256,
    };

    /// Reject overflow even if the requested mode saturates to a finite word.
    pub trait Round: Convert {
        /// Exponent of the gap between zero and the least positive value.
        const MIN_QUANTUM_EXPONENT: i64;

        /// Round an endpoint onto the destination grid.
        fn round_bound(x: &impl Operand, mode: Rounding) -> Result<Self, ConversionError> {
            Self::try_from_rounded(x, mode)
        }
    }
    impl<T: DecimalInterchange> Round for T {
        const MIN_QUANTUM_EXPONENT: i64 = T::EMIN - T::DIGITS as i64 + 1;

        fn round_bound(x: &impl Operand, mode: Rounding) -> Result<Self, ConversionError> {
            super::finite(Self::try_from_with_status(x, mode)?)
        }
    }
    impl<const S: i16> Round for Fixed32<S> {
        const MIN_QUANTUM_EXPONENT: i64 = -(S as i64);
    }
    impl<const S: i16> Round for Fixed64<S> {
        const MIN_QUANTUM_EXPONENT: i64 = -(S as i64);
    }
    impl<const S: i16> Round for Fixed96<S> {
        const MIN_QUANTUM_EXPONENT: i64 = -(S as i64);
    }
    impl<const S: i16> Round for Fixed128<S> {
        const MIN_QUANTUM_EXPONENT: i64 = -(S as i64);
    }
    impl<const S: i16> Round for Fixed256<S> {
        const MIN_QUANTUM_EXPONENT: i64 = -(S as i64);
    }
    impl<const P: i16, const S: i16> Round for Numeric<P, S>
    where
        (): crate::NumericPrecision<P>,
    {
        const MIN_QUANTUM_EXPONENT: i64 = -(S as i64);
    }

    /// Endpoints are finite and all operations are fallible.
    pub trait Directed: Sized {
        /// An exactly representable zero.
        const ORIGIN: Self;
        /// Directed addition or subtraction.
        fn sum_bound(self, b: Self, sub: bool, r: Rounding) -> Result<Self, ConversionError>;
        /// Multiply, optionally fusing an addend.
        fn product_bound(
            self,
            b: Self,
            c: Option<Self>,
            r: Rounding,
        ) -> Result<Self, ConversionError>;
        /// Divide by a nonzero endpoint.
        fn quotient_bound(self, b: Self, r: Rounding) -> Result<Self, ConversionError>;
        /// Square root of a nonnegative endpoint.
        fn root_bound(self, r: Rounding) -> Result<Self, ConversionError>;
        /// Real cube root of an endpoint with either sign.
        fn cube_root_bound(self, r: Rounding) -> Result<Self, ConversionError>;
        /// Round a finite decimal literal once.
        fn literal_bound(s: &str, r: Rounding) -> Result<Self, ConversionError>;
    }
    impl<T: DecimalInterchange> Directed for T {
        const ORIGIN: Self = T::ZERO;
        fn sum_bound(self, b: Self, sub: bool, r: Rounding) -> Result<Self, ConversionError> {
            super::finite(if sub {
                self.sub_round(b, r)
            } else {
                self.add_round(b, r)
            })
        }
        fn product_bound(
            self,
            b: Self,
            c: Option<Self>,
            r: Rounding,
        ) -> Result<Self, ConversionError> {
            super::finite(match c {
                Some(c) => self.mul_add_round(b, c, r),
                None => self.mul_round(b, r),
            })
        }
        fn quotient_bound(self, b: Self, r: Rounding) -> Result<Self, ConversionError> {
            super::finite(self.div_round(b, r))
        }
        fn root_bound(self, r: Rounding) -> Result<Self, ConversionError> {
            super::finite(self.sqrt_round(r))
        }
        fn cube_root_bound(self, r: Rounding) -> Result<Self, ConversionError> {
            super::finite(self.cube_root(r))
        }
        fn literal_bound(s: &str, r: Rounding) -> Result<Self, ConversionError> {
            super::finite(Self::parse_round(s, r).map_err(|_| ConversionError::Invalid)?)
        }
    }

    /// Runtime scales may discard digits even in addition. Align first,
    /// then choose the destination scale using the requested direction.
    macro_rules! fixed {
        (@term $x:ident, compact) => { $x.fields().wide() };
        (@term $x:ident, wide) => { $x.fields() };
        ($t:ident $(<$($s:ident),+>)? $(where $prec:ident)?, $width:ident) => {
            impl$(<$(const $s: i16),+>)? Directed for $t$(<$($s),+>)? $(where (): crate::NumericPrecision<$prec>)? {
                const ORIGIN: Self = Self::ZERO;

                fn sum_bound(self, b: Self, sub: bool, r: Rounding) -> Result<Self, ConversionError> {
                    let mut y = fixed!(@term b, $width);
                    y.neg ^= sub;
                    let value = fixed!(@term self, $width).sum(y, r == Rounding::Floor);
                    Self::fit(value, Some(r))
                }

                fn product_bound(
                    self,
                    b: Self,
                    c: Option<Self>,
                    r: Rounding,
                ) -> Result<Self, ConversionError> {
                    match c {
                        Some(c) => self.try_mul_add_round(&b, &c, r),
                        None => self.try_mul_round(&b, r),
                    }
                }

                fn quotient_bound(self, b: Self, r: Rounding) -> Result<Self, ConversionError> {
                    self.try_div_round(&b, r)
                }

                fn root_bound(self, r: Rounding) -> Result<Self, ConversionError> {
                    self.try_sqrt_round(r)
                }

                fn cube_root_bound(self, r: Rounding) -> Result<Self, ConversionError> {
                    self.try_cbrt_round(r)
                }

                fn literal_bound(s: &str, r: Rounding) -> Result<Self, ConversionError> {
                    Self::parse_round(s, r)
                }
            }
        };
    }
    fixed!(Fixed32<S>, compact);
    fixed!(Fixed64<S>, compact);
    fixed!(Fixed96<S>, compact);
    fixed!(Fixed128<S>, compact);
    fixed!(Fixed256<S>, wide);
    fixed!(Numeric<P,S> where P, wide);
    fixed!(Compact64, compact);
    fixed!(DotNetDecimal, compact);
    fixed!(Scaled96, compact);
    fixed!(Scaled128, compact);
    fixed!(Scaled256, wide);
}

/// Preserve directed underflow. A saturated endpoint on overflow or
/// an undecided elementary result cannot certify a finite interval.
pub(crate) fn finite<T: DecimalInterchange>((x, f): (T, Status)) -> Result<T, ConversionError> {
    if f.contains(Status::OVERFLOW) || f.contains(Status::INSUFFICIENT_STORAGE) {
        return Err(ConversionError::Range);
    }
    if !x.is_finite() {
        return Err(ConversionError::NonFinite);
    }
    Ok(x)
}

#[cfg(feature = "apd")]
mod hyperbolic;
mod inverse;
mod logarithm;

/// Opposite zeros compare equal numerically, but a rounding decision
/// needs both signs. Keep the first quantum on all other ties.
pub(crate) fn min<T: Arithmetic>(a: T, b: T) -> T {
    if b < a || (a.is_zero() && b.is_zero() && !a.is_sign_negative() && b.is_sign_negative()) {
        b
    } else {
        a
    }
}

/// Prefer positive zero for the upper bound when both signs occur.
pub(crate) fn max<T: Arithmetic>(a: T, b: T) -> T {
    if b > a || (a.is_zero() && b.is_zero() && a.is_sign_negative() && !b.is_sign_negative()) {
        b
    } else {
        a
    }
}

impl<T: Arithmetic + Convert> Interval<T> {
    /// Construct a closed interval, retaining the supplied endpoint quanta.
    ///
    /// # Errors
    ///
    /// Rejects unordered bounds, NaNs and infinities.
    pub fn new(lower: T, upper: T) -> Result<Self, ConversionError> {
        if !lower.is_finite() || !upper.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        if lower > upper {
            return Err(ConversionError::Invalid);
        }
        Ok(Self {
            lo: lower,
            hi: upper,
        })
    }

    /// A point interval.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite values.
    pub fn singleton(x: T) -> Result<Self, ConversionError> {
        Self::new(x.clone(), x)
    }

    /// Convert an operand with downward and upward rounding.
    ///
    /// # Errors
    ///
    /// Both endpoints must fit and be finite.
    pub fn enclose(x: &impl Operand) -> Result<Self, ConversionError> {
        Self::new(
            T::try_from_rounded(x, Floor)?,
            T::try_from_rounded(x, Ceiling)?,
        )
    }

    /// Borrow both endpoints in increasing order.
    pub const fn as_bounds(&self) -> (&T, &T) {
        (&self.lo, &self.hi)
    }

    /// Take ownership of both endpoints without cloning.
    pub fn into_bounds(self) -> (T, T) {
        (self.lo, self.hi)
    }

    /// Whether both endpoints have the same numeric value.
    pub fn is_singleton(&self) -> bool {
        self.lo == self.hi
    }

    /// Return a common rounded value, or `None` if more precision is needed.
    ///
    /// Between consecutive destination numbers the nearest modes switch
    /// once at the midpoint, including their tie rules. The four directed
    /// modes and [`Rounding::ZeroFiveUp`] each choose one neighbor throughout
    /// the open gap. All ten modes preserve exact values, so rounding is
    /// monotone and agreement at the closed endpoints suffices.
    ///
    /// Opposite zero signs in the destination count as disagreement. Equal
    /// values can have different quanta. The lower endpoint supplies the
    /// result's quantum. This check does not determine the status flags
    /// or exactness of a value inside the interval.
    ///
    /// # Errors
    ///
    /// Rejects overflow of either endpoint, including IEEE saturation.
    ///
    /// ```
    /// use numkit::{Fixed64, Interval, Rounding};
    /// type Mills = Fixed64<3>;
    /// type Cents = Fixed64<2>;
    /// let x = Interval::new(Mills::from_raw(333), Mills::from_raw(334))?;
    /// assert_eq!(x.try_round_to::<Cents>(Rounding::HalfEven)?, Some(Cents::from_raw(33)));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn try_round_to<D: IntervalTarget>(
        self,
        mode: Rounding,
    ) -> Result<Option<D>, ConversionError> {
        let lo = D::round_bound(&self.lo, mode)?;
        let hi = D::round_bound(&self.hi, mode)?;
        Ok((lo == hi && lo.is_sign_negative() == hi.is_sign_negative()).then_some(lo))
    }

    /// Check whether all values round to the same finite value in the
    /// endpoints' own radix. Both endpoints must agree on the sign of zero.
    /// The target's status is unchanged.
    ///
    /// # Errors
    ///
    /// Rejects overflow, including saturation, or exhausted context limits.
    #[cfg(feature = "apd")]
    pub fn try_round_in<C: FloatContext<Value = T>>(
        &self,
        cx: &C,
    ) -> Result<Option<T>, ConversionError> {
        let mut work = *cx;
        let lo = directed(&mut work, cx.rounding(), |c| c.round(&self.lo))?;
        let hi = directed(&mut work, cx.rounding(), |c| c.round(&self.hi))?;
        Ok((lo == hi && lo.is_sign_negative() == hi.is_sign_negative()).then_some(lo))
    }

    /// Check whether every value rounds to one finite decimal in `cx`.
    ///
    /// As with [`Self::try_round_to`], the endpoints must agree in value and
    /// sign, including the sign of zero. The lower endpoint supplies the
    /// exponent. Returns `Ok(None)` when the interval needs refinement.
    /// Endpoint flags stay local because they cannot establish the flags
    /// of an unknown value inside the interval.
    ///
    /// # Errors
    ///
    /// Rejects overflow, including saturation, or exhausted context limits.
    ///
    /// ```
    /// # #[cfg(feature = "apr")] {
    /// use numkit::{Context, Decimal, Interval, Rational};
    /// let mut work = Context::new(5)?;
    /// let x = Interval::from_rational(&Rational::new(1, 3)?, &mut work)?;
    /// let target = Context::new(2)?;
    /// assert_eq!(x.try_round_with(&target)?, Some(Decimal::new(33, 2)));
    /// # }
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    #[cfg(feature = "apd")]
    pub fn try_round_with(&self, cx: &Context) -> Result<Option<Decimal>, ConversionError> {
        let mut work = *cx;
        let lo = directed(&mut work, cx.rounding, |c| c.round(&self.lo.as_decimal()))?;
        let hi = directed(&mut work, cx.rounding, |c| c.round(&self.hi.as_decimal()))?;
        Ok((lo == hi && lo.is_sign_negative() == hi.is_sign_negative()).then_some(lo))
    }

    /// Membership includes both boundaries.
    pub fn contains(&self, x: T) -> bool {
        self.lo <= x && x <= self.hi
    }

    /// Both signs of zero count as zero.
    pub fn contains_zero(&self) -> bool {
        self.lo.is_zero()
            || self.hi.is_zero()
            || (self.lo.is_sign_negative() && !self.hi.is_sign_negative())
    }

    /// Whether the entire other interval is contained.
    pub fn encloses(&self, b: Self) -> bool {
        self.lo <= b.lo && b.hi <= self.hi
    }

    /// Smallest closed interval containing both inputs.
    pub fn hull(self, b: Self) -> Self {
        Self {
            lo: min(self.lo, b.lo),
            hi: max(self.hi, b.hi),
        }
    }

    /// Common values, or `None` for disjoint inputs.
    pub fn intersection(self, b: Self) -> Option<Self> {
        let lo = max(self.lo, b.lo);
        let hi = min(self.hi, b.hi);
        (lo <= hi).then_some(Self { lo, hi })
    }

    /// Reflect about zero.
    ///
    /// # Errors
    ///
    /// Rejects an unrepresentable negation.
    pub fn try_neg(self) -> Result<Self, ConversionError> {
        Self::new(self.hi.try_neg()?, self.lo.try_neg()?)
    }

    /// Take extrema across a rectangle. Products, fused products with
    /// fixed addend and quotients away from zero are monotone in each
    /// variable separately when the other variable is held fixed.
    fn corners(
        &self,
        b: &Self,
        mut op: impl FnMut(&T, &T, Rounding) -> Result<T, ConversionError>,
    ) -> Result<Self, ConversionError> {
        let mut lo = op(&self.lo, &b.lo, Floor)?;
        let mut hi = op(&self.lo, &b.lo, Ceiling)?;
        // A point repeats both corners on its opposite edge. Distinct
        // quanta and signed zeros can affect results and rounding flags.
        let is_point = |x: &Self| {
            // DotNetDecimal's Classify comparison equates same-scale zeros.
            x.lo.total_cmp(&x.hi).is_eq() && x.lo.is_sign_negative() == x.hi.is_sign_negative()
        };
        let a_point = is_point(self);
        let b_point = is_point(b);
        if a_point || b_point {
            if a_point != b_point {
                lo = min(lo, op(&self.hi, &b.hi, Floor)?);
                hi = max(hi, op(&self.hi, &b.hi, Ceiling)?);
            }
            return Self::new(lo, hi);
        }
        for (x, y) in [(&self.lo, &b.hi), (&self.hi, &b.lo), (&self.hi, &b.hi)] {
            lo = min(lo, op(x, y, Floor)?);
            hi = max(hi, op(x, y, Ceiling)?);
        }
        Self::new(lo, hi)
    }
}

impl<T: IntervalEndpoint> Interval<T> {
    /// Return both endpoints in increasing order.
    pub const fn bounds(self) -> (T, T) {
        (self.lo, self.hi)
    }

    /// Lower endpoint.
    pub const fn lower(self) -> T {
        self.lo
    }

    /// Upper endpoint.
    pub const fn upper(self) -> T {
        self.hi
    }

    /// Largest absolute value in the interval.
    ///
    /// # Errors
    ///
    /// Rejects an unrepresentable largest magnitude.
    pub fn try_magnitude(self) -> Result<T, ConversionError> {
        match (self.lo.try_abs(), self.hi.try_abs()) {
            (Ok(a), Ok(b)) => Ok(max(a, b)),
            // A minimum coefficient at a finer scale can have the smaller
            // magnitude. Compare without negating it and keep only the
            // result for the farther endpoint.
            (_, b) if self.lo.total_cmp_abs(&self.hi).is_lt() => b,
            (a, _) => a,
        }
    }

    /// Smallest absolute value in the interval.
    ///
    /// # Errors
    ///
    /// Rejects an unrepresentable smallest magnitude.
    pub fn try_mignitude(self) -> Result<T, ConversionError> {
        if self.contains_zero() {
            Ok(T::ORIGIN)
        } else if self.hi < T::ORIGIN {
            self.hi.try_abs()
        } else {
            Ok(self.lo)
        }
    }

    /// Upper bound on the distance between the endpoints.
    ///
    /// # Errors
    ///
    /// The width can exceed the finite range even when both endpoints fit.
    pub fn try_width(self) -> Result<T, ConversionError> {
        self.hi.sum_bound(self.lo, true, Ceiling)
    }

    /// Range of the absolute value.
    ///
    /// # Errors
    ///
    /// Rejects an unrepresentable magnitude.
    pub fn try_abs(self) -> Result<Self, ConversionError> {
        if self.contains_zero() {
            return Self::new(T::ORIGIN, self.try_magnitude()?);
        }
        let (a, b) = (self.lo.try_abs()?, self.hi.try_abs()?);
        Self::new(min(a, b), max(a, b))
    }

    /// Enclose the sum.
    ///
    /// # Errors
    ///
    /// Both outward bounds must fit.
    pub fn try_add(self, b: Self) -> Result<Self, ConversionError> {
        Self::new(
            self.lo.sum_bound(b.lo, false, Floor)?,
            self.hi.sum_bound(b.hi, false, Ceiling)?,
        )
    }

    /// Enclose the difference, reversing the subtrahend bounds.
    ///
    /// # Errors
    ///
    /// Both outward bounds must fit.
    pub fn try_sub(self, b: Self) -> Result<Self, ConversionError> {
        Self::new(
            self.lo.sum_bound(b.hi, true, Floor)?,
            self.hi.sum_bound(b.lo, true, Ceiling)?,
        )
    }

    /// Enclose products of two independent values.
    ///
    /// # Errors
    ///
    /// Both outward bounds must fit.
    pub fn try_mul(self, b: Self) -> Result<Self, ConversionError> {
        self.corners(&b, |x, y, r| x.product_bound(*y, None, r))
    }

    /// Enclose `self * b + c` without rounding the intermediate product.
    ///
    /// # Errors
    ///
    /// Both final bounds must fit.
    pub fn try_mul_add(self, b: Self, c: Self) -> Result<Self, ConversionError> {
        self.corners(&b, |x, y, r| {
            x.product_bound(*y, Some(if r == Floor { c.lo } else { c.hi }), r)
        })
    }

    /// Enclose the quotient over a strictly positive or negative divisor.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] if the divisor contains
    /// zero, including at a boundary. Both outward bounds must fit.
    pub fn try_div(self, b: Self) -> Result<Self, ConversionError> {
        if b.contains_zero() {
            return Err(ConversionError::DivisionByZero);
        }
        self.corners(&b, |x, y, r| x.quotient_bound(*y, r))
    }

    /// Enclose the square of one variable, respecting its dependence on itself.
    ///
    /// # Errors
    ///
    /// Both outward bounds must fit.
    pub fn try_square(self) -> Result<Self, ConversionError> {
        let (a, b) = if self.lo.total_cmp_abs(&self.hi).is_gt() {
            (self.hi, self.lo)
        } else {
            (self.lo, self.hi)
        };
        Self::new(
            if self.contains_zero() {
                T::ORIGIN
            } else {
                a.product_bound(a, None, Floor)?
            },
            b.product_bound(b, None, Ceiling)?,
        )
    }

    /// Enclose square roots of all values.
    ///
    /// # Errors
    ///
    /// Rejects any negative part of the domain or an unrepresentable bound.
    pub fn try_sqrt(self) -> Result<Self, ConversionError> {
        if self.lo < T::ORIGIN {
            return Err(ConversionError::Invalid);
        }
        Self::new(self.lo.root_bound(Floor)?, self.hi.root_bound(Ceiling)?)
    }
}

impl<T: IntervalEndpoint + Mean> Interval<T> {
    /// Arithmetic midpoint with a single round to nearest, ties to even.
    ///
    /// The mean kernel accumulates the endpoints exactly before dividing
    /// by two. Neither their sum nor their difference has to fit in `T`.
    /// The result can equal an endpoint, even for a nonsingleton interval.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the rounded mean cannot be
    /// represented inside the interval.
    pub fn try_midpoint(self) -> Result<T, ConversionError> {
        let mid = T::try_mean(&[self.lo, self.hi])?;
        if !self.contains(mid) {
            return Err(ConversionError::Range);
        }
        Ok(mid)
    }

    /// Outward radius around the [rounded midpoint](Self::try_midpoint).
    ///
    /// Rounds each distance toward positive infinity and takes the larger
    /// one. This covers the error in rounding the midpoint itself.
    ///
    /// # Errors
    ///
    /// Rejects an unrepresentable midpoint or distance. For example, the
    /// full range of a signed fixed-point coefficient needs a radius one
    /// unit larger than its greatest positive value.
    pub fn try_radius(self) -> Result<T, ConversionError> {
        if self.is_singleton() {
            return Ok(T::ORIGIN);
        }
        let mid = self.try_midpoint()?;
        Ok(max(
            mid.sum_bound(self.lo, true, Ceiling)?,
            self.hi.sum_bound(mid, true, Ceiling)?,
        ))
    }

    /// Split into two strictly smaller closed intervals sharing the midpoint.
    ///
    /// Returns `Ok(None)` when the rounded midpoint is an endpoint. This
    /// includes all singletons and pairs of adjacent representable values.
    ///
    /// # Errors
    ///
    /// Propagates errors from [`Self::try_midpoint`].
    ///
    /// ```
    /// use numkit::{Fixed64, Interval};
    /// type Cents = Fixed64<2>;
    /// let x = Interval::new(Cents::ZERO, Cents::from_raw(3))?;
    /// assert_eq!(x.try_midpoint()?.raw(), 2);
    /// assert_eq!(x.try_radius()?.raw(), 2);
    /// let (a, b) = x.try_bisect()?.unwrap();
    /// assert_eq!(a.hull(b), x);
    /// assert!(b.try_bisect()?.is_none());
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    pub fn try_bisect(self) -> Result<Option<(Self, Self)>, ConversionError> {
        let mid = self.try_midpoint()?;
        if self.lo < mid && mid < self.hi {
            Ok(Some((
                Self {
                    lo: self.lo,
                    hi: mid,
                },
                Self {
                    lo: mid,
                    hi: self.hi,
                },
            )))
        } else {
            Ok(None)
        }
    }
}

impl<T: IntervalEndpoint + DecimalExpRound> Interval<T> {
    /// Enclose the natural exponential using directed endpoint evaluations.
    ///
    /// # Errors
    ///
    /// Rejects overflow and undecidable rounding.
    pub fn try_exp(self) -> Result<Self, ConversionError> {
        Self::new(
            finite(self.lo.exp_round(Floor))?,
            finite(self.hi.exp_round(Ceiling))?,
        )
    }

    /// Enclose the natural logarithm on a strictly positive interval.
    ///
    /// # Errors
    ///
    /// Rejects nonpositive inputs and undecidable rounding.
    pub fn try_ln(self) -> Result<Self, ConversionError> {
        if self.lo <= T::ZERO {
            return Err(ConversionError::Invalid);
        }
        Self::new(
            finite(self.lo.ln_round(Floor))?,
            finite(self.hi.ln_round(Ceiling))?,
        )
    }
}
impl<T: fmt::Display> fmt::Display for Interval<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "[{}, {}]", self.lo, self.hi)
    }
}

/// Evaluate one endpoint with fresh flags. Merge into the caller, but never
/// mistake an earlier overflow for a failure of this operation.
#[cfg(feature = "apd")]
pub(crate) fn directed<C: FloatContext>(
    cx: &mut C,
    rounding: Rounding,
    op: impl FnOnce(&mut C) -> C::Value,
) -> Result<C::Value, ConversionError> {
    let mut work = cx.with_rounding(rounding);
    work.clear_status();
    let x = op(&mut work);
    let flags = work.status();
    cx.raise(flags);
    if flags.intersects(Status::OVERFLOW | Status::INSUFFICIENT_STORAGE) {
        return Err(ConversionError::Range);
    }
    if !x.is_finite() {
        return Err(ConversionError::Invalid);
    }
    Ok(x)
}

/// Arbitrary-precision operations round each endpoint outward at the
/// supplied precision and exponent limits. They accumulate conditions in
/// the caller's context without changing its rounding mode or traps.
/// An exact context rejects nonterminating quotients and irrational roots.
///
/// ```
/// use numkit::{Context, Decimal, Interval};
/// let mut cx = Context::new(5)?;
/// let two = Interval::singleton(Decimal::from(2))?;
/// let root = two.sqrt_with(&mut cx)?;
/// assert_eq!(root.to_string(), "[1.4142, 1.4143]");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[cfg(feature = "apd")]
impl<T: Arithmetic + Convert> Interval<T> {
    /// Enclose a rational with one division per endpoint.
    ///
    /// # Errors
    ///
    /// Both bounds must fit the context.
    #[cfg(feature = "apr")]
    pub fn from_rational(
        x: &crate::Rational,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        Self::new(
            directed(cx, Floor, |c| c.rational(x))?,
            directed(cx, Ceiling, |c| c.rational(x))?,
        )
    }

    /// Round both endpoints outward.
    ///
    /// # Errors
    ///
    /// Both bounds must fit the context.
    pub fn round_with(
        &self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        Self::new(
            directed(cx, Floor, |c| c.round(&self.lo))?,
            directed(cx, Ceiling, |c| c.round(&self.hi))?,
        )
    }

    /// Upper bound on the distance between the endpoints.
    ///
    /// # Errors
    ///
    /// The width must fit the context.
    pub fn width_with(&self, cx: &mut impl FloatContext<Value = T>) -> Result<T, ConversionError> {
        directed(cx, Ceiling, |c| c.sub(&self.hi, &self.lo))
    }

    /// Enclose the sum.
    ///
    /// # Errors
    ///
    /// Both bounds must fit the context.
    pub fn add_with(
        &self,
        b: &Self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        Self::new(
            directed(cx, Floor, |c| c.add(&self.lo, &b.lo))?,
            directed(cx, Ceiling, |c| c.add(&self.hi, &b.hi))?,
        )
    }

    /// Enclose the difference.
    ///
    /// # Errors
    ///
    /// Both bounds must fit the context.
    pub fn sub_with(
        &self,
        b: &Self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        Self::new(
            directed(cx, Floor, |c| c.sub(&self.lo, &b.hi))?,
            directed(cx, Ceiling, |c| c.sub(&self.hi, &b.lo))?,
        )
    }

    /// Enclose products of two independent values.
    ///
    /// # Errors
    ///
    /// Both bounds must fit the context.
    pub fn mul_with(
        &self,
        b: &Self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        self.corners(b, |x, y, r| directed(cx, r, |c| c.mul(x, y)))
    }

    /// Enclose `self * b + addend` with one rounding at each corner.
    ///
    /// # Errors
    ///
    /// Both final bounds must fit the context.
    pub fn mul_add_with(
        &self,
        b: &Self,
        addend: &Self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        self.corners(b, |x, y, r| {
            let z = if r == Floor { &addend.lo } else { &addend.hi };
            directed(cx, r, |c| c.fma(x, y, z))
        })
    }

    /// Enclose quotients over a strictly positive or negative divisor.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::DivisionByZero`] if the divisor contains
    /// zero. Both bounds must fit the context.
    pub fn div_with(
        &self,
        b: &Self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        if b.contains_zero() {
            return Err(ConversionError::DivisionByZero);
        }
        self.corners(b, |x, y, r| directed(cx, r, |c| c.div(x, y)))
    }

    /// Enclose squares of a single variable.
    ///
    /// # Errors
    ///
    /// Both bounds must fit the context.
    pub fn square_with<C: FloatContext<Value = T>>(
        &self,
        cx: &mut C,
    ) -> Result<Self, ConversionError> {
        let (a, b) = if self.lo.total_cmp_abs(&self.hi).is_gt() {
            (&self.hi, &self.lo)
        } else {
            (&self.lo, &self.hi)
        };
        Self::new(
            if self.contains_zero() {
                directed(cx, Floor, |c| c.round(&C::ZERO))?
            } else {
                directed(cx, Floor, |c| c.mul(a, a))?
            },
            directed(cx, Ceiling, |c| c.mul(b, b))?,
        )
    }

    /// Enclose square roots, overriding the ordinary nearest-even rule.
    ///
    /// # Errors
    ///
    /// Rejects any negative part of the domain or unrepresentable bounds.
    pub fn sqrt_with(
        &self,
        cx: &mut impl FloatContext<Value = T>,
    ) -> Result<Self, ConversionError> {
        if self.lo.is_sign_negative() && !self.lo.is_zero() {
            return Err(ConversionError::Invalid);
        }
        Self::new(
            directed(cx, Floor, |c| c.sqrt_round(&self.lo, Floor))?,
            directed(cx, Ceiling, |c| c.sqrt_round(&self.hi, Ceiling))?,
        )
    }
}

#[cfg(feature = "apd")]
impl Interval<Decimal> {
    /// The closed probability domain.
    #[cfg(feature = "special")]
    pub(crate) const UNIT: Self = Self {
        lo: Decimal::ZERO,
        hi: Decimal::ONE,
    };

    /// An exact constant given by a decimal coefficient and scale.
    pub(crate) const fn decimal_point(value: i128, scale: i32) -> Self {
        Self {
            lo: Decimal::new(value, scale),
            hi: Decimal::new(value, scale),
        }
    }

    /// Lift a decimal whose finiteness has already been established.
    pub(crate) fn finite_point(x: Decimal) -> Self {
        debug_assert!(x.is_finite());
        Self {
            lo: x.clone(),
            hi: x,
        }
    }

    /// Decimal endpoints support exact negation without a range limit.
    pub(crate) fn reflected(self) -> Self {
        Self {
            lo: -self.hi,
            hi: -self.lo,
        }
    }

    /// Enclose the natural logarithm on a strictly positive interval.
    /// Round the logarithms of the lower and upper endpoints outward
    /// with [`Context::ln_certified`].
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for a nonpositive lower
    /// endpoint and [`ConversionError::Range`] on overflow or if either
    /// endpoint cannot be certified within the working precision limit.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Interval};
    /// let mut cx = Context::new(5)?;
    /// let input = Interval::new(Decimal::ONE, Decimal::from(2))?;
    /// assert_eq!(input.ln_with(&mut cx)?.to_string(), "[0, 0.69315]");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn ln_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        if self.lo <= Decimal::ZERO {
            return Err(ConversionError::Invalid);
        }
        Self::new(
            directed(cx, Floor, |c| c.ln_certified(&self.lo))?,
            directed(cx, Ceiling, |c| c.ln_certified(&self.hi))?,
        )
    }

    /// Enclose the natural exponential. Since it is increasing, round
    /// the exponential of the lower endpoint down and the upper one up
    /// using [`Context::exp_certified`].
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] on overflow or if either
    /// endpoint cannot be certified within the working precision limit.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Interval};
    /// let mut cx = Context::new(5)?;
    /// let unit = Interval::new(Decimal::ZERO, Decimal::ONE)?;
    /// assert_eq!(unit.exp_with(&mut cx)?.to_string(), "[1, 2.7183]");
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    pub fn exp_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::new(
            directed(cx, Floor, |c| c.exp_certified(&self.lo))?,
            directed(cx, Ceiling, |c| c.exp_certified(&self.hi))?,
        )
    }

    /// Enclose two raised to each value. Small integer powers round
    /// once from an exact decimal coefficient. Other inputs use directed
    /// logarithms and exponentials and can give a wider enclosure.
    ///
    /// ```
    /// use numkit::{Context, Decimal, Interval};
    /// let x = Interval::new(Decimal::from(-3), Decimal::new(5, 1))?;
    /// let y = x.exp2_with(&mut Context::new(4)?)?;
    /// assert_eq!(y.into_bounds(), (Decimal::new(125, 3), Decimal::new(1415, 3)));
    /// # Ok::<(), Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects overflow and results that exceed memory. An exact context
    /// accepts only integer exponents.
    pub fn exp2_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::new(
            directed(cx, Floor, |c| c.exp2_bound(&self.lo))?,
            directed(cx, Ceiling, |c| c.exp2_bound(&self.hi))?,
        )
    }

    /// Enclose ten raised to each value. Integer exponents use a decimal
    /// shift. For fractional inputs outward estimates of x·ln(10) followed
    /// by [`Context::exp_certified`] can widen the enclosure.
    ///
    /// # Errors
    ///
    /// Rejects finite overflow and results that exceed memory. An exact
    /// context accepts only integer exponents.
    pub fn exp10_with(&self, cx: &mut Context) -> Result<Self, ConversionError> {
        Self::new(
            directed(cx, Floor, |c| c.exp10_bound(&self.lo))?,
            directed(cx, Ceiling, |c| c.exp10_bound(&self.hi))?,
        )
    }
}

#[cfg(test)]
mod tests {
    use crate::{Bid32, Interval, Rounding};

    #[test]
    fn corner_evaluation_counts() {
        let point = Interval::singleton(Bid32::ONE).unwrap();
        let range = Interval::new(Bid32::ZERO, Bid32::ONE).unwrap();
        let quanta = Interval::new(Bid32::ONE, Bid32::parse_exact("1.0").unwrap()).unwrap();
        let zeros = Interval::new(-Bid32::ZERO, Bid32::ZERO).unwrap();
        for (a, b, per_direction) in [
            (point, point, 1),
            (point, range, 2),
            (range, point, 2),
            (range, range, 4),
            (quanta, range, 4),
            (range, zeros, 4),
        ] {
            let mut calls = [0; 2];
            let _ = a
                .corners(&b, |x, _, rounding| {
                    if rounding == Rounding::Ceiling {
                        calls[1] += 1;
                    } else {
                        calls[0] += 1;
                    }
                    Ok(*x)
                })
                .unwrap();
            assert_eq!(calls, [per_direction; 2], "{a} and {b}");
        }
    }
}

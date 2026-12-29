//! Endpoint operations specific to adaptive real evaluation.

use core::ops::Neg;

use crate::{
    BigUint, Context, ConversionError, Decimal, FloatContext, Math, binary,
    real::{Bounds, RealError},
};

/// Endpoint operations that differ between the two radices.
mod sealed {
    use super::{Bounds, RealError};
    use crate::{
        Ball, BigUint, Complex, Context, ConversionError, Decimal, DecimalSum, FloatContext,
        Rounding, binary,
        real::{Limits, Unary, adaptive::Meter},
    };

    /// A certified decimal function on an interval.
    type DecimalKernel = fn(&Bounds, &mut Context) -> Result<Bounds, ConversionError>;

    /// Keep the endpoint types to decimal and binary.
    pub trait Sealed<C: FloatContext<Value = Self>>: Sized {
        /// Highest supported pass precision.
        const MAX_WORK: usize;
        /// Directed principal root after domain validation.
        fn root_bounds(
            x: &Bounds<Self>,
            n: u32,
            cx: &mut C,
            meter: &mut Meter,
        ) -> Result<Bounds<Self>, RealError>;
        /// Clear the sign.
        fn abs(&self) -> Self;
        /// Unsigned significand and radix for an exact logarithm argument.
        fn log_parts(&self) -> (BigUint, u8);
        /// Exact operand using shift space proportional to this pass.
        fn pass_ratio(&self, p: usize) -> Option<crate::Rational>;
        /// The exact value, within the size limit for affine forms.
        fn affine_ratio(&self) -> Result<crate::Rational, RealError>;
        /// Enclose an increasing function with the kernel for this radix.
        fn monotone(
            x: &Bounds<Self>,
            cx: &mut C,
            decimal: DecimalKernel,
            binary: Unary<binary::Float>,
        ) -> Result<Bounds<Self>, RealError>;
        /// Bounds on from + to − 2 center.
        fn shifted_sum(
            from: &Self,
            to: &Self,
            center: &Self,
            cx: C,
        ) -> Result<Bounds<Self>, ConversionError>;
        /// Enclose the product of two complex boxes.
        fn box_product(
            a: &Complex<Ball<Self>>,
            b: &Complex<Ball<Self>>,
            cx: &mut C,
        ) -> Result<Complex<Ball<Self>>, ConversionError>;
    }

    impl Sealed<Context> for Decimal {
        const MAX_WORK: usize = Context::MAX_PRECISION;
        fn root_bounds(
            x: &Bounds<Self>,
            n: u32,
            cx: &mut Context,
            _: &mut Meter,
        ) -> Result<Bounds<Self>, RealError> {
            Ok(x.nth_root_with(n, cx)?)
        }
        fn log_parts(&self) -> (BigUint, u8) {
            (self.coefficient(), 10)
        }
        fn pass_ratio(&self, p: usize) -> Option<crate::Rational> {
            if self.is_zero() {
                return Some(crate::Rational::ZERO);
            }
            let x = self.trim();
            if x.exponent().unsigned_abs() > p as u64 {
                return None;
            }
            x.to_rational().ok()
        }
        fn affine_ratio(&self) -> Result<crate::Rational, RealError> {
            if self.is_zero() {
                return Ok(crate::Rational::ZERO);
            }
            let x = self.trim();
            Ok(x.to_rational()?)
        }
        fn abs(&self) -> Self {
            self.abs()
        }
        fn monotone(
            x: &Bounds,
            cx: &mut Context,
            decimal: DecimalKernel,
            _: Unary<binary::Float>,
        ) -> Result<Bounds, RealError> {
            Ok(decimal(x, cx)?)
        }
        fn box_product(
            a: &Complex<Ball<Self>>,
            b: &Complex<Ball<Self>>,
            cx: &mut Context,
        ) -> Result<Complex<Ball<Self>>, ConversionError> {
            a.mul_with(b, cx)
        }
        // Preserve a small odd moment near symmetry by summing original
        // coordinates before rounding their difference.
        fn shifted_sum(
            from: &Decimal,
            to: &Decimal,
            center: &Decimal,
            cx: Context,
        ) -> Result<Bounds, ConversionError> {
            let mut total = DecimalSum::new();
            let minus = -center;
            for x in [from, to, &minus, &minus] {
                if !x.is_zero() {
                    total.push(x)?;
                }
            }
            let lo = total.finish_round(&mut cx.with_rounding(Rounding::Floor));
            let hi = total.finish_round(&mut cx.with_rounding(Rounding::Ceiling));
            Bounds::new(lo, hi)
        }
    }

    impl Sealed<binary::Context> for binary::Float {
        const MAX_WORK: usize = binary::Context::MAX_PRECISION;
        fn root_bounds(
            x: &Bounds<Self>,
            n: u32,
            cx: &mut binary::Context,
            meter: &mut Meter,
        ) -> Result<Bounds<Self>, RealError> {
            // Monotonicity lets us treat each endpoint independently, including
            // an odd root on an interval containing zero.
            let mut root = |v: &Self| -> Result<Bounds<Self>, RealError> {
                if v.is_zero() {
                    return Ok(Bounds::singleton(Self::ZERO)?);
                }
                // The normalized odd significand and binary exponent
                // must both be perfect nth powers in their own factors.
                let degree = i64::from(n);
                if v.exponent() % degree == 0 {
                    let sig = v.significand();
                    let root = sig.nth_root(n);
                    if root == BigUint::ONE && sig == &BigUint::ONE
                        || root != BigUint::ONE && root.pow(n) == *sig
                    {
                        return Ok(Bounds::singleton(Self::from_parts(
                            v.is_sign_negative(),
                            root,
                            v.exponent() / degree,
                        )?)?);
                    }
                }
                let mag = Bounds::singleton(v.abs())?;
                let log = crate::real::series::ln(&mag, cx, meter)?;
                let div = log.div_with(&Bounds::singleton(Self::from(n))?, cx)?;
                let y = crate::real::series::exp(&div, cx, meter)?;
                if v.is_sign_negative() {
                    Ok(y.try_neg()?)
                } else {
                    Ok(y)
                }
            };
            let (lo, hi) = x.as_bounds();
            let left = root(lo)?;
            if x.is_singleton() {
                return Ok(left);
            }
            Ok(Bounds::new(
                left.into_bounds().0,
                root(hi)?.into_bounds().1,
            )?)
        }
        fn log_parts(&self) -> (BigUint, u8) {
            (self.significand().clone(), 2)
        }
        fn pass_ratio(&self, p: usize) -> Option<crate::Rational> {
            if self.is_zero() {
                return Some(crate::Rational::ZERO);
            }
            let x = self;
            if x.exponent().unsigned_abs() > p as u64 {
                return None;
            }
            x.to_rational().ok()
        }
        fn affine_ratio(&self) -> Result<crate::Rational, RealError> {
            Ok(self.to_rational()?)
        }
        fn abs(&self) -> Self {
            self.abs()
        }
        // Evaluate both endpoints with certified series tails and round
        // outward to the requested binary grid.
        fn monotone(
            x: &Bounds<binary::Float>,
            cx: &mut binary::Context,
            _: DecimalKernel,
            f: Unary<binary::Float>,
        ) -> Result<Bounds<binary::Float>, RealError> {
            let p = cx.precision() + 24;
            let mut work = binary::Context::new(p).map_err(|_| RealError::Limit)?;
            let mut meter = Meter::new(Limits::new(p));
            // A numeric singleton can still carry both signs of zero.
            if x.is_singleton() {
                return Ok(f(x, &mut work, &mut meter)?.round_with(cx)?);
            }
            let (lo, hi) = x.as_bounds();
            let left = f(&Bounds::singleton(lo.clone())?, &mut work, &mut meter)?;
            let right = f(&Bounds::singleton(hi.clone())?, &mut work, &mut meter)?;
            Ok(Bounds::new(left.into_bounds().0, right.into_bounds().1)?.round_with(cx)?)
        }

        fn box_product(
            a: &Complex<Ball<Self>>,
            b: &Complex<Ball<Self>>,
            cx: &mut binary::Context,
        ) -> Result<Complex<Ball<Self>>, ConversionError> {
            a.mul_with(b, cx)
        }
        fn shifted_sum(
            from: &Self,
            to: &Self,
            center: &Self,
            mut cx: binary::Context,
        ) -> Result<Bounds<Self>, ConversionError> {
            let a = Bounds::singleton(from.clone())?;
            let b = Bounds::singleton(to.clone())?;
            let c = Bounds::singleton(center.clone())?;
            let twice = c.add_with(&c, &mut cx)?;
            a.add_with(&b, &mut cx)?.sub_with(&twice, &mut cx)
        }
    }
}

/// Exponential and logarithm on ranges of either radix.
pub(crate) trait ElementaryBounds<T: RealEndpoint>: Sized {
    /// Enclose the exponential.
    fn exp_bounds(&self, cx: &mut T::Context) -> Result<Self, RealError>;
    /// Enclose the natural logarithm.
    fn ln_bounds(&self, cx: &mut T::Context) -> Result<Self, RealError>;
}

impl<T: RealEndpoint> ElementaryBounds<T> for Bounds<T> {
    fn exp_bounds(&self, cx: &mut T::Context) -> Result<Self, RealError> {
        T::monotone(self, cx, Bounds::exp_with, crate::real::series::exp)
    }
    fn ln_bounds(&self, cx: &mut T::Context) -> Result<Self, RealError> {
        T::monotone(self, cx, Bounds::ln_with, crate::real::series::ln)
    }
}

/// A supported representation for outward-rounded real bounds.
///
/// The context precision and the requested absolute width use the same
/// radix. The implementations are sealed to preserve enclosure guarantees.
pub trait RealEndpoint:
    sealed::Sealed<Self::Context>
    + Math
    + From<usize>
    + From<i128>
    + From<i32>
    + From<u32>
    + From<u64>
    + From<f64>
    + Neg<Output = Self>
{
    /// Arithmetic used for directed rounding throughout a refinement pass.
    type Context: FloatContext<Value = Self> + core::fmt::Debug;
    /// Exact zero.
    const ZERO: Self = Self::Context::ZERO;
    /// Exact one.
    const ONE: Self = Self::Context::ONE;
    /// Exact spacing at the requested number of fractional places.
    ///
    /// # Errors
    ///
    /// Rejects an exponent beyond the representation's limits.
    fn unit(places: i64) -> Result<Self, ConversionError>;
}

impl RealEndpoint for Decimal {
    type Context = Context;

    fn unit(places: i64) -> Result<Self, ConversionError> {
        Self::from_parts(
            false,
            BigUint::ONE,
            places.checked_neg().ok_or(ConversionError::Range)?,
        )
    }
}

impl RealEndpoint for binary::Float {
    type Context = binary::Context;

    fn unit(places: i64) -> Result<Self, ConversionError> {
        Self::from_parts(
            false,
            BigUint::ONE,
            places.checked_neg().ok_or(ConversionError::Range)?,
        )
    }
}

//! Endpoint operations specific to adaptive real evaluation.

use core::ops::Neg;

use numkit::{BigUint, Context, ConversionError, Decimal, FloatContext, Math, binary};

use crate::{Bounds, RealError};

mod sealed {
    use numkit::{
        Ball, Complex, Context, ConversionError, Decimal, DecimalSum, FloatContext, Rounding,
        binary,
    };

    use super::{Bounds, RealError};
    use crate::{Limits, Unary, adaptive::Meter};

    type DecimalKernel = fn(&Bounds, &mut Context) -> Result<Bounds, ConversionError>;

    pub trait Sealed<C: FloatContext<Value = Self>>: Sized {
        fn abs(&self) -> Self;
        fn affine_ratio(&self) -> Result<numkit::Rational, RealError>;
        fn monotone(
            x: &Bounds<Self>,
            cx: &mut C,
            decimal: DecimalKernel,
            binary: Unary<binary::Float>,
        ) -> Result<Bounds<Self>, RealError>;
        fn shifted_sum(
            from: &Self,
            to: &Self,
            center: &Self,
            cx: C,
        ) -> Result<Bounds<Self>, ConversionError>;
        fn box_product(
            a: &Complex<Ball<Self>>,
            b: &Complex<Ball<Self>>,
            cx: &mut C,
        ) -> Result<Complex<Ball<Self>>, ConversionError>;
    }

    impl Sealed<Context> for Decimal {
        fn affine_ratio(&self) -> Result<numkit::Rational, RealError> {
            if self.is_zero() {
                return Ok(numkit::Rational::ZERO);
            }
            let x = self.trim();
            if x.adjusted().unsigned_abs() > 4096 || x.scale() > 4096 {
                return Err(RealError::Limit);
            }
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
        fn affine_ratio(&self) -> Result<numkit::Rational, RealError> {
            if self.adjusted().unsigned_abs() > 4096 || self.exponent() < -4096 {
                return Err(RealError::Limit);
            }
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
            let p = (cx.precision() + 24).min(numkit::MAX_PRECISION);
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

pub(crate) trait ElementaryBounds<T: RealEndpoint>: Sized {
    fn exp_bounds(&self, cx: &mut T::Context) -> Result<Self, RealError>;
    fn ln_bounds(&self, cx: &mut T::Context) -> Result<Self, RealError>;
}

impl<T: RealEndpoint> ElementaryBounds<T> for Bounds<T> {
    fn exp_bounds(&self, cx: &mut T::Context) -> Result<Self, RealError> {
        T::monotone(self, cx, Bounds::exp_with, crate::series::exp)
    }
    fn ln_bounds(&self, cx: &mut T::Context) -> Result<Self, RealError> {
        T::monotone(self, cx, Bounds::ln_with, crate::series::ln)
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

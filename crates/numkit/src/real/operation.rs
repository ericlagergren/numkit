//! Named operations on lazy points. Domain checks are part of evaluation,
//! including for identities that no longer need the original kernel.

mod offset;

use alloc::boxed::Box;

use super::{
    Bounds, Node, RealEndpoint, RealError, adaptive::Meter, erf, inverse_hyperbolic, quotient,
    series, shifted,
};

/// A function of a single lazy point, including domain-checked identities.
#[derive(Clone, Copy)]
pub(super) enum UnaryOp {
    /// Change the sign.
    Neg,
    /// Nonnegative square root.
    Sqrt,
    /// Raise to an integer exponent.
    Powi(i32),
    /// Principal real nth root.
    Root(u32),
    /// Difference of a defined expression with itself.
    Cancel,
    /// Product of matching square roots.
    SquaredRoot,
    /// Argument recovered from the exponential of a logarithm.
    RequirePositive,
    /// Principal arctangent.
    Atan,
    /// Principal arcsine.
    Asin,
    /// Principal arccosine.
    Acos,
    /// Natural exponential.
    Exp,
    /// Natural logarithm.
    Ln,
    /// Sine in radians.
    Sin,
    /// Cosine in radians.
    Cos,
    /// Tangent in radians.
    Tan,
    /// Sine at an explicit multiple of π/2, modulo four.
    SinQuarter(u8),
    /// Cosine at an explicit multiple of π/2, modulo four.
    CosQuarter(u8),
    /// Tangent at an explicit multiple of π/2, modulo four.
    TanQuarter(u8),
    /// Hyperbolic sine.
    Sinh,
    /// Hyperbolic cosine.
    Cosh,
    /// Hyperbolic tangent.
    Tanh,
    /// Gaussian error function.
    Erf,
    /// Complementary error function.
    Erfc,
    /// Standard normal cumulative probability.
    NormalCdf,
    /// Standard normal survival probability.
    NormalSf,
    /// Standard normal quantile.
    NormalInv,
    /// Inverse standard normal survival function.
    NormalIsf,
    /// Inverse hyperbolic sine.
    Asinh,
    /// Inverse hyperbolic cosine.
    Acosh,
    /// Inverse hyperbolic tangent.
    Atanh,
    /// Natural exponential minus one.
    ExpM1,
    /// Natural logarithm of one plus the input.
    Ln1p,
}

/// Two enclosures produced by one series, in operand order.
type Pair<T> = (Bounds<T>, Bounds<T>);

impl UnaryOp {
    /// Evaluate complementary trigonometric functions of one input.
    pub(super) async fn paired<T: RealEndpoint>(
        self,
        other: Self,
        x: &Bounds<T>,
        offset: Option<&offset::Offset<'_, T>>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Option<Pair<T>>, RealError> {
        let (s, c) = match (self, other) {
            (Self::Sin, Self::Cos) | (Self::Cos, Self::Sin) => match offset {
                Some(arg) => arg.pair(cx, meter).await?,
                None => series::sin_cos_kernel(x, cx, meter).await?,
            },
            (Self::Sinh, Self::Cosh) | (Self::Cosh, Self::Sinh) => {
                series::sinh_cosh_kernel(x, cx, meter).await?
            }
            _ => return Ok(None),
        };
        Ok(Some(if matches!(self, Self::Sin | Self::Sinh) {
            (s, c)
        } else {
            (c, s)
        }))
    }

    /// Apply the operation to outward bounds at the current precision.
    pub(super) async fn evaluate<T: RealEndpoint>(
        self,
        x: &Bounds<T>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Bounds<T>, RealError> {
        match self {
            Self::Powi(n) => {
                if n <= 0 && x.contains_zero() {
                    return Err(if x.is_singleton() {
                        RealError::Domain
                    } else {
                        RealError::Unresolved
                    });
                }
                Ok(x.powi_with(n, cx)?)
            }
            Self::Root(n) => {
                let (lo, hi) = x.as_bounds();
                if n == 0 || (n % 2 == 0 && hi < &T::ZERO) {
                    return Err(RealError::Domain);
                }
                if n % 2 == 0 && lo < &T::ZERO {
                    return Err(RealError::Unresolved);
                }
                nth_root(x, n, cx)
            }
            Self::Neg => Ok(x.clone().try_neg()?),
            // The evaluator has already established that x is defined.
            Self::Cancel => Ok(Bounds::new(-T::ZERO, T::ZERO)?),
            Self::Sqrt | Self::SquaredRoot | Self::RequirePositive => {
                let (lo, hi) = x.as_bounds();
                let outside =
                    |v: &T| v < &T::ZERO || (matches!(self, Self::RequirePositive) && v.is_zero());
                if outside(hi) {
                    return Err(RealError::Domain);
                }
                if outside(lo) {
                    return Err(RealError::Unresolved);
                }
                match self {
                    Self::Sqrt => Ok(x.sqrt_with(cx)?),
                    // Squaring a negative zero gives positive zero.
                    Self::SquaredRoot => Ok(Bounds::new(lo.try_abs()?, hi.try_abs()?)?),
                    _ => Ok(x.clone()),
                }
            }
            Self::Atan | Self::Asin | Self::Acos => {
                let inverse = match self {
                    Self::Atan => series::Inverse::Atan,
                    Self::Asin => series::Inverse::Asin,
                    _ => series::Inverse::Acos,
                };
                inverse.enclose_kernel(x, cx, meter).await
            }
            Self::Exp => series::exp_kernel(x, cx, meter).await,
            Self::Ln => series::ln_kernel(x, cx, meter).await,
            Self::Sin | Self::Cos | Self::Sinh | Self::Cosh => {
                let circular = matches!(self, Self::Sin | Self::Cos);
                let (s, c) = series::pair_kernel(x, circular, cx, meter).await?;
                Ok(if matches!(self, Self::Sin | Self::Sinh) {
                    s
                } else {
                    c
                })
            }
            Self::Tan => series::tan_kernel(x, cx, meter).await,
            Self::Tanh => series::tanh_kernel(x, cx, meter).await,
            Self::SinQuarter(1) | Self::CosQuarter(0) => Ok(Bounds::singleton(T::ONE)?),
            Self::SinQuarter(3) | Self::CosQuarter(2) => Ok(Bounds::singleton(-T::ONE)?),
            Self::TanQuarter(1 | 3) => Err(RealError::Domain),
            Self::SinQuarter(_) | Self::CosQuarter(_) | Self::TanQuarter(_) => {
                Ok(Bounds::singleton(T::ZERO)?)
            }
            Self::Erf
            | Self::Erfc
            | Self::NormalCdf
            | Self::NormalSf
            | Self::NormalInv
            | Self::NormalIsf => self.gaussian(x, cx, meter).await,
            Self::Asinh | Self::Acosh | Self::Atanh => self.hyperbolic_inverse(x, cx, meter).await,
            Self::ExpM1 | Self::Ln1p => self.shifted(x, cx, meter).await,
        }
    }

    /// Keep Gaussian dispatch and its nested arithmetic in a separate frame.
    async fn gaussian<T: RealEndpoint>(
        self,
        x: &Bounds<T>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Bounds<T>, RealError> {
        match self {
            Self::Erf | Self::Erfc => erf::point(x, matches!(self, Self::Erfc), cx, meter).await,
            Self::NormalCdf => erf::normal::cdf_kernel(x, cx, meter).await,
            Self::NormalSf => erf::normal::sf_kernel(x, cx, meter).await,
            // Quantile inversion nests a tail enclosure in its own loop.
            // Allocate that larger state only for a quantile node.
            Self::NormalInv => Box::pin(erf::normal::inverse::inv_kernel(x, cx, meter)).await,
            Self::NormalIsf => Box::pin(erf::normal::inverse::isf_kernel(x, cx, meter)).await,
            _ => Err(RealError::Arithmetic(crate::ConversionError::Invalid)),
        }
    }

    /// Evaluate an inverse hyperbolic kernel in its own frame.
    async fn hyperbolic_inverse<T: RealEndpoint>(
        self,
        x: &Bounds<T>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Bounds<T>, RealError> {
        match self {
            Self::Asinh => inverse_hyperbolic::asinh_kernel(x, cx, meter).await,
            Self::Acosh => inverse_hyperbolic::acosh_kernel(x, cx, meter).await,
            Self::Atanh => inverse_hyperbolic::atanh_kernel(x, cx, meter).await,
            _ => Err(RealError::Arithmetic(crate::ConversionError::Invalid)),
        }
    }

    /// Evaluate a shifted exponential or logarithm in its own frame.
    async fn shifted<T: RealEndpoint>(
        self,
        x: &Bounds<T>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Bounds<T>, RealError> {
        match self {
            Self::ExpM1 => shifted::exp_m1_kernel(x, cx, meter).await,
            Self::Ln1p => shifted::ln_1p_kernel(x, cx, meter).await,
            _ => Err(RealError::Arithmetic(crate::ConversionError::Invalid)),
        }
    }
}

/// Enclose an increasing root after the caller checks its domain.
pub(super) fn nth_root<T: RealEndpoint>(
    x: &Bounds<T>,
    n: u32,
    cx: &mut T::Context,
) -> Result<Bounds<T>, RealError> {
    use crate::{Rounding, interval::directed};

    let (lo, hi) = x.as_bounds();
    let mut root = |value: &T, mode| {
        if value.is_zero() {
            return Ok(value.clone());
        }
        // A pure radix power with divisible exponent needs no scaled
        // radicand. This includes ±1 at every valid degree.
        let e = value.adjusted();
        if e % i64::from(n) == 0
            && let Some(places) = e.checked_neg()
            && let Ok(power) = T::unit(places)
            && value.abs() == power
        {
            let unit = T::unit(places / i64::from(n))?;
            return Ok(if value.is_sign_negative() {
                -unit
            } else {
                unit
            });
        }
        directed(cx, mode, |work| value.root_in(n, work))
    };
    Ok(Bounds::new(
        root(lo, Rounding::Floor)?,
        root(hi, Rounding::Ceiling)?,
    )?)
}

/// A function of two lazy points.
#[derive(Clone, Copy)]
pub(super) enum BinaryOp {
    /// Sum.
    Add,
    /// Difference.
    Sub,
    /// Product.
    Mul,
    /// Quotient with a nonzero denominator.
    Div,
    /// Positive base raised to a real exponent.
    Pow,
    /// Logarithm in a positive base other than one.
    Log,
    /// Polar angle with the ordinate first.
    Atan2,
}

impl<T: RealEndpoint> Node<T> {
    /// Return the number of quarter turns modulo four for π, qπ, πq
    /// or π/q with a nonzero rational leaf q. Evaluation still checks
    /// the entire argument before using this information.
    pub(super) fn quarter_turn(&self) -> Option<u8> {
        // For a reduced positive n/d, 2n/d is integral iff d divides 2.
        // Only the low two bits of n can affect the residue.
        fn residue(
            mut numerator: impl Iterator<Item = u64>,
            mut denominator: impl ExactSizeIterator<Item = u64>,
        ) -> Option<u8> {
            if denominator.len() != 1 {
                return None;
            }
            let low = (numerator.next()? & 3) as u8;
            match denominator.next()? {
                1 => Some((2 * low) % 4),
                2 => Some(low),
                _ => None,
            }
        }

        let (op, a, b) = match self {
            Self::Pi => return Some(2),
            Self::Combine(op, a, b) => (op, a.node.as_ref(), b.node.as_ref()),
            _ => return None,
        };
        let (q, r) = match (op, a, b) {
            (BinaryOp::Mul, Self::Pi, Self::Number(q))
            | (BinaryOp::Mul, Self::Number(q), Self::Pi) => {
                (q, residue(q.numerator_limbs(), q.denominator_limbs())?)
            }
            (BinaryOp::Div, Self::Pi, Self::Number(q)) => {
                (q, residue(q.denominator_limbs(), q.numerator_limbs())?)
            }
            _ => return None,
        };
        Some(if q.is_sign_negative() { (4 - r) % 4 } else { r })
    }
}

impl BinaryOp {
    /// Apply the operation to outward bounds at the current precision.
    pub(super) async fn evaluate<T: RealEndpoint>(
        self,
        a: &Bounds<T>,
        b: &Bounds<T>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Bounds<T>, RealError> {
        match self {
            Self::Add => Ok(a.add_with(b, cx)?),
            Self::Sub => Ok(a.sub_with(b, cx)?),
            Self::Mul => Ok(a.mul_with(b, cx)?),
            Self::Div => quotient(a, b, cx),
            Self::Pow => {
                let log = series::ln_kernel(a, cx, meter).await?;
                series::exp_kernel(&log.mul_with(b, cx)?, cx, meter).await
            }
            Self::Log => {
                let log = series::ln_kernel(a, cx, meter).await?;
                let base = series::ln_kernel(b, cx, meter).await?;
                quotient(&log, &base, cx)
            }
            Self::Atan2 => {
                let (y, x) = (a, b);
                if y.contains_zero() && x.contains_zero() {
                    return Err(if y.is_singleton() && x.is_singleton() {
                        RealError::Domain
                    } else {
                        RealError::Unresolved
                    });
                }
                let (lo, hi) = y.as_bounds();
                if x.as_bounds().0 < &T::ZERO
                    && y.contains_zero()
                    && (!y.is_singleton() || lo.is_sign_negative() != hi.is_sign_negative())
                {
                    return Err(RealError::Unresolved);
                }
                series::polar_kernel(y, x, cx, meter).await
            }
        }
    }
}

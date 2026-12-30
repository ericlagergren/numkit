//! Named operations on lazy points. Domain checks are part of evaluation,
//! including for identities that no longer need the original kernel.

mod kernel;
mod offset;

use kernel::{Kernel, PointKernel};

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

/// Pick the concrete continuation before pinning it on the stack or heap.
macro_rules! unary_kernel {
    ($call:ident, $op:expr, $x:ident, $cx:ident, $meter:ident) => {
        match $op {
            UnaryOp::Atan | UnaryOp::Asin | UnaryOp::Acos => {
                let inverse = match $op {
                    UnaryOp::Atan => series::Inverse::Atan,
                    UnaryOp::Asin => series::Inverse::Asin,
                    _ => series::Inverse::Acos,
                };
                kernel::$call(|| inverse.enclose_kernel($x, $cx, $meter))
            }
            UnaryOp::Exp => kernel::$call(|| series::exp_kernel($x, $cx, $meter)),
            UnaryOp::Ln => kernel::$call(|| series::ln_kernel($x, $cx, $meter)),
            UnaryOp::Sin | UnaryOp::Cos | UnaryOp::Sinh | UnaryOp::Cosh => {
                kernel::$call(|| $op.circular_or_hyperbolic($x, $cx, $meter))
            }
            UnaryOp::Tan => kernel::$call(|| series::tan_kernel($x, $cx, $meter)),
            UnaryOp::Tanh => kernel::$call(|| series::tanh_kernel($x, $cx, $meter)),
            UnaryOp::Erf | UnaryOp::Erfc => {
                kernel::$call(|| erf::point($x, matches!($op, UnaryOp::Erfc), $cx, $meter))
            }
            UnaryOp::NormalCdf => kernel::$call(|| erf::normal::cdf_kernel($x, $cx, $meter)),
            UnaryOp::NormalSf => kernel::$call(|| erf::normal::sf_kernel($x, $cx, $meter)),
            UnaryOp::NormalInv | UnaryOp::NormalIsf => kernel::$call(|| {
                erf::normal::inverse::quantile_kernel(
                    $x,
                    matches!($op, UnaryOp::NormalIsf),
                    $cx,
                    $meter,
                )
            }),
            UnaryOp::Asinh => kernel::$call(|| inverse_hyperbolic::asinh_kernel($x, $cx, $meter)),
            UnaryOp::Acosh => kernel::$call(|| inverse_hyperbolic::acosh_kernel($x, $cx, $meter)),
            UnaryOp::Atanh => kernel::$call(|| inverse_hyperbolic::atanh_kernel($x, $cx, $meter)),
            UnaryOp::ExpM1 => kernel::$call(|| shifted::exp_m1_kernel($x, $cx, $meter)),
            UnaryOp::Ln1p => kernel::$call(|| shifted::ln_1p_kernel($x, $cx, $meter)),
            _ => kernel::$call(|| core::future::ready(Err(invalid_operation()))),
        }
    };
}

impl UnaryOp {
    /// Whether two operations can use one series evaluation.
    pub(super) const fn is_paired(self, other: Self) -> bool {
        matches!(
            (self, other),
            (Self::Sin, Self::Cos)
                | (Self::Cos, Self::Sin)
                | (Self::Sinh, Self::Cosh)
                | (Self::Cosh, Self::Sinh)
        )
    }

    /// Evaluate complementary functions on an unrestricted pass.
    pub(super) fn paired_unrestricted<T: RealEndpoint>(
        self,
        other: Self,
        x: &Bounds<T>,
        offset: Option<&offset::Offset<'_, T>>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Pair<T>, RealError> {
        kernel::run(|| self.pair_values(other, x, offset, cx, meter))
    }

    /// Construct a shared series continuation for two complementary functions.
    pub(super) fn paired_kernel<'a, T: RealEndpoint>(
        self,
        other: Self,
        x: &'a Bounds<T>,
        offset: Option<&'a offset::Offset<'_, T>>,
        cx: &'a mut T::Context,
        meter: &'a Meter,
    ) -> Kernel<'a, Pair<T>> {
        kernel::boxed(|| self.pair_values(other, x, offset, cx, meter))
    }

    /// Evaluate complementary trigonometric functions of one input.
    async fn pair_values<T: RealEndpoint>(
        self,
        other: Self,
        x: &Bounds<T>,
        offset: Option<&offset::Offset<'_, T>>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Pair<T>, RealError> {
        let (s, c) = match (self, other) {
            (Self::Sin, Self::Cos) | (Self::Cos, Self::Sin) => match offset {
                Some(arg) => arg.pair(cx, meter).await?,
                None => series::sin_cos_kernel(x, cx, meter).await?,
            },
            (Self::Sinh, Self::Cosh) | (Self::Cosh, Self::Sinh) => {
                series::sinh_cosh_kernel(x, cx, meter).await?
            }
            _ => return Err(invalid_operation()),
        };
        Ok(if matches!(self, Self::Sin | Self::Sinh) {
            (s, c)
        } else {
            (c, s)
        })
    }

    /// Apply a non-suspending operation to outward bounds.
    pub(super) fn evaluate_basic<T: RealEndpoint>(
        self,
        x: &Bounds<T>,
        cx: &mut T::Context,
    ) -> Option<Result<Bounds<T>, RealError>> {
        Some(match self {
            Self::Powi(n) => {
                if n <= 0 && x.contains_zero() {
                    Err(if x.is_singleton() {
                        RealError::Domain
                    } else {
                        RealError::Unresolved
                    })
                } else {
                    x.powi_with(n, cx).map_err(Into::into)
                }
            }
            Self::Root(n) => {
                let (lo, hi) = x.as_bounds();
                if n == 0 || (n % 2 == 0 && hi < &T::ZERO) {
                    Err(RealError::Domain)
                } else if n % 2 == 0 && lo < &T::ZERO {
                    Err(RealError::Unresolved)
                } else {
                    nth_root(x, n, cx)
                }
            }
            Self::Neg => x.clone().try_neg().map_err(Into::into),
            // The evaluator has already established that x is defined.
            Self::Cancel => Bounds::new(-T::ZERO, T::ZERO).map_err(Into::into),
            Self::Sqrt | Self::SquaredRoot | Self::RequirePositive => self.positive(x, cx),
            Self::SinQuarter(1) | Self::CosQuarter(0) => {
                Bounds::singleton(T::ONE).map_err(Into::into)
            }
            Self::SinQuarter(3) | Self::CosQuarter(2) => {
                Bounds::singleton(-T::ONE).map_err(Into::into)
            }
            Self::TanQuarter(1 | 3) => Err(RealError::Domain),
            Self::SinQuarter(_) | Self::CosQuarter(_) | Self::TanQuarter(_) => {
                Bounds::singleton(T::ZERO).map_err(Into::into)
            }
            _ => return None,
        })
    }

    /// Evaluate a square root or a domain-checked identity.
    fn positive<T: RealEndpoint>(
        self,
        x: &Bounds<T>,
        cx: &mut T::Context,
    ) -> Result<Bounds<T>, RealError> {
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

    /// Run a series operation without pauses at the current precision.
    pub(super) fn evaluate_unrestricted<T: RealEndpoint>(
        self,
        x: &Bounds<T>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Bounds<T>, RealError> {
        unary_kernel!(run, self, x, cx, meter)
    }

    /// Construct a continuation for a series operation.
    pub(super) fn evaluate_kernel<'a, T: RealEndpoint>(
        self,
        x: &'a Bounds<T>,
        cx: &'a mut T::Context,
        meter: &'a Meter,
    ) -> PointKernel<'a, T> {
        unary_kernel!(boxed, self, x, cx, meter)
    }

    /// Select one component of a circular or hyperbolic pair.
    async fn circular_or_hyperbolic<T: RealEndpoint>(
        self,
        x: &Bounds<T>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Bounds<T>, RealError> {
        let circular = matches!(self, Self::Sin | Self::Cos);
        let (s, c) = series::pair_kernel(x, circular, cx, meter).await?;
        Ok(if matches!(self, Self::Sin | Self::Sinh) {
            s
        } else {
            c
        })
    }
}

/// The caller selected a continuation for a non-suspending operation.
const fn invalid_operation() -> RealError {
    RealError::Arithmetic(crate::ConversionError::Invalid)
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

/// Pick the concrete continuation before pinning it on the stack or heap.
macro_rules! binary_kernel {
    ($call:ident, $op:expr, $a:ident, $b:ident, $cx:ident, $meter:ident) => {
        match $op {
            BinaryOp::Pow => kernel::$call(|| BinaryOp::pow_kernel($a, $b, $cx, $meter)),
            BinaryOp::Log => kernel::$call(|| BinaryOp::log_kernel($a, $b, $cx, $meter)),
            BinaryOp::Atan2 => kernel::$call(|| BinaryOp::atan2_kernel($a, $b, $cx, $meter)),
            _ => kernel::$call(|| core::future::ready(Err(invalid_operation()))),
        }
    };
}

impl BinaryOp {
    /// Apply a non-suspending operation to outward bounds.
    pub(super) fn evaluate_basic<T: RealEndpoint>(
        self,
        a: &Bounds<T>,
        b: &Bounds<T>,
        cx: &mut T::Context,
    ) -> Option<Result<Bounds<T>, RealError>> {
        Some(match self {
            Self::Add => a.add_with(b, cx).map_err(Into::into),
            Self::Sub => a.sub_with(b, cx).map_err(Into::into),
            Self::Mul => a.mul_with(b, cx).map_err(Into::into),
            Self::Div => quotient(a, b, cx),
            _ => return None,
        })
    }

    /// Run a series operation without pauses at the current precision.
    pub(super) fn evaluate_unrestricted<T: RealEndpoint>(
        self,
        a: &Bounds<T>,
        b: &Bounds<T>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Bounds<T>, RealError> {
        binary_kernel!(run, self, a, b, cx, meter)
    }

    /// Construct a continuation for a series operation.
    pub(super) fn evaluate_kernel<'a, T: RealEndpoint>(
        self,
        a: &'a Bounds<T>,
        b: &'a Bounds<T>,
        cx: &'a mut T::Context,
        meter: &'a Meter,
    ) -> PointKernel<'a, T> {
        binary_kernel!(boxed, self, a, b, cx, meter)
    }

    /// Enclose a real power through the logarithm of the base.
    pub(super) async fn pow_kernel<T: RealEndpoint>(
        a: &Bounds<T>,
        b: &Bounds<T>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Bounds<T>, RealError> {
        let log = series::ln_kernel(a, cx, meter).await?;
        series::exp_kernel(&log.mul_with(b, cx)?, cx, meter).await
    }

    /// Enclose a logarithm in a positive base other than one.
    async fn log_kernel<T: RealEndpoint>(
        a: &Bounds<T>,
        b: &Bounds<T>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Bounds<T>, RealError> {
        let log = series::ln_kernel(a, cx, meter).await?;
        let base = series::ln_kernel(b, cx, meter).await?;
        quotient(&log, &base, cx)
    }

    /// Check the polar angle's domain and enclose the result.
    async fn atan2_kernel<T: RealEndpoint>(
        y: &Bounds<T>,
        x: &Bounds<T>,
        cx: &mut T::Context,
        meter: &Meter,
    ) -> Result<Bounds<T>, RealError> {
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

//! Named operations on lazy points. Domain checks are part of evaluation,
//! including for identities that no longer need the original kernel.

mod offset;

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
    pub(super) fn paired<T: RealEndpoint>(
        self,
        other: Self,
        x: &Bounds<T>,
        offset: Option<&offset::Offset<'_, T>>,
        cx: &mut T::Context,
        meter: &mut Meter,
    ) -> Result<Option<Pair<T>>, RealError> {
        let (s, c) = match (self, other) {
            (Self::Sin, Self::Cos) | (Self::Cos, Self::Sin) => match offset {
                Some(arg) => arg.pair(cx, meter)?,
                None => series::sin_cos(x, cx, meter)?,
            },
            (Self::Sinh, Self::Cosh) | (Self::Cosh, Self::Sinh) => series::sinh_cosh(x, cx, meter)?,
            _ => return Ok(None),
        };
        Ok(Some(if matches!(self, Self::Sin | Self::Sinh) {
            (s, c)
        } else {
            (c, s)
        }))
    }

    /// Apply the operation to outward bounds at the current precision.
    pub(super) fn evaluate<T: RealEndpoint>(
        self,
        x: &Bounds<T>,
        cx: &mut T::Context,
        meter: &mut Meter,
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
            Self::Atan => series::Inverse::Atan.enclose(x, cx, meter),
            Self::Asin => series::Inverse::Asin.enclose(x, cx, meter),
            Self::Acos => series::Inverse::Acos.enclose(x, cx, meter),
            Self::Exp => series::exp(x, cx, meter),
            Self::Ln => series::ln(x, cx, meter),
            Self::Sin => series::sin(x, cx, meter),
            Self::Cos => series::cos(x, cx, meter),
            Self::Tan => series::tan(x, cx, meter),
            Self::SinQuarter(1) | Self::CosQuarter(0) => Ok(Bounds::singleton(T::ONE)?),
            Self::SinQuarter(3) | Self::CosQuarter(2) => Ok(Bounds::singleton(-T::ONE)?),
            Self::TanQuarter(1 | 3) => Err(RealError::Domain),
            Self::SinQuarter(_) | Self::CosQuarter(_) | Self::TanQuarter(_) => {
                Ok(Bounds::singleton(T::ZERO)?)
            }
            Self::Sinh => series::sinh(x, cx, meter),
            Self::Cosh => series::cosh(x, cx, meter),
            Self::Tanh => series::tanh(x, cx, meter),
            Self::Erf => erf::point(x, false, cx, meter),
            Self::Erfc => erf::point(x, true, cx, meter),
            Self::NormalCdf => erf::normal::cdf(x, cx, meter),
            Self::NormalSf => erf::normal::sf(x, cx, meter),
            Self::NormalInv => erf::normal::inverse::inv(x, cx, meter),
            Self::NormalIsf => erf::normal::inverse::isf(x, cx, meter),
            Self::Asinh => inverse_hyperbolic::asinh(x, cx, meter),
            Self::Acosh => inverse_hyperbolic::acosh(x, cx, meter),
            Self::Atanh => inverse_hyperbolic::atanh(x, cx, meter),
            Self::ExpM1 => shifted::exp_m1(x, cx, meter),
            Self::Ln1p => shifted::ln_1p(x, cx, meter),
        }
    }
}

/// Enclose an increasing root after the caller checks its domain.
fn nth_root<T: RealEndpoint>(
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
    pub(super) fn evaluate<T: RealEndpoint>(
        self,
        a: &Bounds<T>,
        b: &Bounds<T>,
        cx: &mut T::Context,
        meter: &mut Meter,
    ) -> Result<Bounds<T>, RealError> {
        match self {
            Self::Add => Ok(a.add_with(b, cx)?),
            Self::Sub => Ok(a.sub_with(b, cx)?),
            Self::Mul => Ok(a.mul_with(b, cx)?),
            Self::Div => quotient(a, b, cx, meter),
            Self::Pow => {
                let log = series::ln(a, cx, meter)?;
                series::exp(&log.mul_with(b, cx)?, cx, meter)
            }
            Self::Log => {
                let log = series::ln(a, cx, meter)?;
                let base = series::ln(b, cx, meter)?;
                quotient(&log, &base, cx, meter)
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
                series::polar(y, x, cx, meter)
            }
        }
    }
}

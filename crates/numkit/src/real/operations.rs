//! Named operations stored in lazy expressions. Dispatch stays independent of radix.

mod offset;

use super::{
    Bounds, Node, RealEndpoint, RealError, adaptive::Meter, erf, inverse_hyperbolic, series,
    shifted,
};

/// One operation on an enclosed operand.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum UnaryOp {
    /// Arithmetic negation.
    Neg,
    /// Principal nonnegative square root.
    Sqrt,
    /// Real root of the specified degree.
    NthRoot(u32),
    /// Natural exponential.
    Exp,
    /// Natural logarithm on positive inputs.
    Ln,
    /// Identity on the strictly positive reals.
    ExpLn,
    /// Natural exponential minus one.
    ExpM1,
    /// Natural logarithm of one plus the input.
    Ln1p,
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
    /// Principal arcsine.
    Asin,
    /// Principal arccosine.
    Acos,
    /// Principal arctangent.
    Atan,
    /// Hyperbolic sine.
    Sinh,
    /// Hyperbolic cosine.
    Cosh,
    /// Hyperbolic tangent.
    Tanh,
    /// Inverse hyperbolic sine.
    Asinh,
    /// Nonnegative inverse hyperbolic cosine.
    Acosh,
    /// Inverse hyperbolic tangent.
    Atanh,
    /// Gaussian error function.
    Erf,
    /// Complementary Gaussian error function.
    Erfc,
    /// Standard normal lower tail.
    NormalCdf,
    /// Standard normal upper tail.
    NormalSf,
    /// Standard normal lower quantile.
    NormalInv,
    /// Standard normal inverse survival probability.
    NormalIsf,
}

/// One operation on two enclosed operands, in expression order.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum BinaryOp {
    /// Sum of the two inputs.
    Add,
    /// First input minus second.
    Sub,
    /// Product of the two inputs.
    Mul,
    /// First input divided by second.
    Div,
    /// Principal angle with operands in (y, x) order.
    Atan2,
}

/// Two enclosures produced by one series in expression order.
type Pair<T> = (Bounds<T>, Bounds<T>);

impl UnaryOp {
    /// Return the same two components as separate evaluations, in operand order.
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

    /// Evaluate an operation after its input has been enclosed and charged.
    pub(super) fn evaluate<T: RealEndpoint>(
        &self,
        x: &Bounds<T>,
        cx: &mut T::Context,
        meter: &mut Meter,
    ) -> Result<Bounds<T>, RealError> {
        match self {
            Self::Asinh => inverse_hyperbolic::asinh(x, cx, meter),
            Self::Acosh => inverse_hyperbolic::acosh(x, cx, meter),
            Self::Atanh => inverse_hyperbolic::atanh(x, cx, meter),
            Self::ExpM1 => shifted::exp_m1(x, cx, meter),
            Self::Ln1p => shifted::ln_1p(x, cx, meter),
            Self::Erf => erf::erf(x, cx, meter),
            Self::Erfc => erf::erfc(x, cx, meter),
            Self::NormalCdf => erf::normal::cdf(x, cx, meter),
            Self::NormalSf => erf::normal::sf(x, cx, meter),
            Self::NormalInv => erf::normal::inverse::inv(x, cx, meter),
            Self::NormalIsf => erf::normal::inverse::isf(x, cx, meter),
            Self::Sin => series::sin(x, cx, meter),
            Self::Cos => series::cos(x, cx, meter),
            Self::Tan => series::tan(x, cx, meter),
            Self::SinQuarter(1) | Self::CosQuarter(0) => Ok(Bounds::singleton(T::ONE)?),
            Self::SinQuarter(3) | Self::CosQuarter(2) => Ok(Bounds::singleton(-T::ONE)?),
            Self::TanQuarter(1 | 3) => Err(RealError::Domain),
            // An exact cancellation establishes no sign of zero.
            Self::SinQuarter(_) | Self::CosQuarter(_) | Self::TanQuarter(_) => {
                Ok(Bounds::new(-T::ZERO, T::ZERO)?)
            }
            Self::Sinh => series::sinh(x, cx, meter),
            Self::Cosh => series::cosh(x, cx, meter),
            Self::Tanh => series::tanh(x, cx, meter),
            Self::Atan => series::Inverse::Atan.enclose(x, cx, meter),
            Self::Acos => series::Inverse::Acos.enclose(x, cx, meter),
            Self::Asin => series::Inverse::Asin.enclose(x, cx, meter),
            Self::Neg => Ok(x.clone().try_neg()?),
            Self::Exp => series::exp(x, cx, meter),
            Self::Ln => series::ln(x, cx, meter),
            Self::ExpLn => {
                series::log_domain(x)?;
                Ok(x.clone())
            }
            Self::NthRoot(n) => nth_root(x, *n, cx),
            Self::Sqrt => {
                let (lo, hi) = x.as_bounds();
                if hi < &T::ZERO {
                    return Err(RealError::Domain);
                }
                if lo < &T::ZERO {
                    return Err(RealError::Unresolved);
                }
                Ok(x.sqrt_with(cx)?)
            }
        }
    }
}

/// Return the number of quarter turns modulo four for π, qπ, πq
/// or π/q with a nonzero rational leaf q. The node still evaluates
/// its entire argument before using this information.
pub(super) fn quarter_turn<T: RealEndpoint>(angle: &Node<T>) -> Option<u8> {
    // For a reduced positive n/d, 2n/d is integral iff d divides 2.
    // Only the low two bits of n can affect the residue. An empty
    // numerator means zero, whose ordinary signed-zero rules apply.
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

    let (op, a, b) = match angle {
        Node::Pi => return Some(2),
        Node::Combine(op, a, b) => (op, &*a.node, &*b.node),
        _ => return None,
    };
    let (q, r) = match (op, a, b) {
        (BinaryOp::Mul, Node::Pi, Node::Number(q)) | (BinaryOp::Mul, Node::Number(q), Node::Pi) => {
            (q, residue(q.numerator_limbs(), q.denominator_limbs())?)
        }
        (BinaryOp::Div, Node::Pi, Node::Number(q)) => {
            (q, residue(q.denominator_limbs(), q.numerator_limbs())?)
        }
        _ => return None,
    };
    Some(if q.is_sign_negative() { (4 - r) % 4 } else { r })
}

/// Both endpoint maps are increasing on the allowed domain. Check the
/// whole interval before any shortcuts, including the negative unit.
fn nth_root<T: RealEndpoint>(
    x: &Bounds<T>,
    n: u32,
    cx: &mut T::Context,
) -> Result<Bounds<T>, RealError> {
    use crate::{Rounding, interval::directed};

    let (lo, hi) = x.as_bounds();
    if n == 0 || (n.is_multiple_of(2) && hi < &T::ZERO) {
        return Err(RealError::Domain);
    }
    if n.is_multiple_of(2) && lo < &T::ZERO {
        return Err(RealError::Unresolved);
    }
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

impl BinaryOp {
    /// Evaluate after checking any identities that depend on the expression graph.
    pub(super) fn evaluate<T: RealEndpoint>(
        &self,
        a: &Bounds<T>,
        b: &Bounds<T>,
        cx: &mut T::Context,
        meter: &mut Meter,
    ) -> Result<Bounds<T>, RealError> {
        match self {
            Self::Add => Ok(a.add_with(b, cx)?),
            Self::Sub => super::subtract(a, b, cx, meter),
            Self::Mul => Ok(a.mul_with(b, cx)?),
            Self::Div => super::quotient(a, b, cx, meter),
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

#[cfg(test)]
mod tests {
    use alloc::rc::Rc;

    use super::{BinaryOp, UnaryOp};
    use crate::real::{DecimalReal as Real, Node};

    #[test]
    fn unary_constructors_name_their_operation_and_retain_the_input() {
        let input = Real::from(1);
        for (value, expected) in [
            (-&input, UnaryOp::Neg),
            (input.clone().sqrt(), UnaryOp::Sqrt),
            (input.clone().nth_root(2), UnaryOp::Sqrt),
            (input.clone().nth_root(7), UnaryOp::NthRoot(7)),
            (input.clone().exp(), UnaryOp::Exp),
            (input.clone().ln(), UnaryOp::Ln),
            (input.clone().ln().exp(), UnaryOp::ExpLn),
            (input.clone().exp_m1(), UnaryOp::ExpM1),
            (input.clone().ln_1p(), UnaryOp::Ln1p),
            (input.clone().sin(), UnaryOp::Sin),
            (input.clone().cos(), UnaryOp::Cos),
            (input.clone().tan(), UnaryOp::Tan),
            (input.clone().asin(), UnaryOp::Asin),
            (input.clone().acos(), UnaryOp::Acos),
            (input.clone().atan(), UnaryOp::Atan),
            (input.clone().sinh(), UnaryOp::Sinh),
            (input.clone().cosh(), UnaryOp::Cosh),
            (input.clone().tanh(), UnaryOp::Tanh),
            (input.clone().asinh(), UnaryOp::Asinh),
            (input.clone().acosh(), UnaryOp::Acosh),
            (input.clone().atanh(), UnaryOp::Atanh),
            (input.clone().erf(), UnaryOp::Erf),
            (input.clone().erfc(), UnaryOp::Erfc),
            (input.clone().normal_cdf(), UnaryOp::NormalCdf),
            (input.clone().normal_sf(), UnaryOp::NormalSf),
            (input.clone().normal_inv(), UnaryOp::NormalInv),
            (input.clone().normal_isf(), UnaryOp::NormalIsf),
        ] {
            let Node::Apply(op, x) = &*value.node else {
                panic!("expected {expected:?}");
            };
            assert_eq!(*op, expected);
            assert!(Rc::ptr_eq(&input.node, &x.node));
        }
    }

    #[test]
    fn binary_constructors_retain_operand_order() {
        let (a, b) = (Real::from(1), Real::from(2));
        for (value, expected) in [
            (&a + &b, BinaryOp::Add),
            (&a - &b, BinaryOp::Sub),
            (&a * &b, BinaryOp::Mul),
            (&a / &b, BinaryOp::Div),
            (a.clone().atan2(b.clone()), BinaryOp::Atan2),
        ] {
            let Node::Combine(op, x, y) = &*value.node else {
                panic!("expected {expected:?}");
            };
            assert_eq!(*op, expected);
            assert!(Rc::ptr_eq(&a.node, &x.node));
            assert!(Rc::ptr_eq(&b.node, &y.node));
        }
    }
}

//! Conservative facts derived from the immediate operands only.
//! Each fact except Unknown also proves the expression is defined.
use super::{BinaryOp, Node, RealEndpoint, UnaryOp};
use crate::Rational;

/// A certificate that does not require any numerical evaluation.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum Fact {
    /// A domain condition is still open or violated.
    Unknown,
    /// Finite, with undetermined sign.
    Defined,
    /// Strictly positive.
    Positive,
    /// Strictly negative.
    Negative,
    /// Mathematical zero.
    Zero,
}

impl Fact {
    /// All domain requirements have been proved.
    pub(super) fn defined(self) -> bool {
        self != Self::Unknown
    }
    /// A valid denominator.
    pub(super) const fn nonzero(self) -> bool {
        matches!(self, Self::Positive | Self::Negative)
    }
    /// Reverse a known sign.
    const fn neg(self) -> Self {
        match self {
            Self::Positive => Self::Negative,
            Self::Negative => Self::Positive,
            x => x,
        }
    }
}

impl<T: RealEndpoint> Node<T> {
    /// Construction never traverses the graph or materializes an arithmetic result.
    pub(super) fn fact(&self) -> Fact {
        use Fact::{Defined, Negative, Positive, Unknown, Zero};
        match self {
            Self::Number(r) => {
                if r == &Rational::ZERO {
                    Zero
                } else if r < &Rational::ZERO {
                    Negative
                } else {
                    Positive
                }
            }
            Self::Exact(x) => {
                if x.is_zero() {
                    Zero
                } else if x.is_sign_negative() {
                    Negative
                } else {
                    Positive
                }
            }
            Self::Pi => Positive,
            Self::Surd(_) => Defined,
            Self::Apply(op, x) if x.fact.defined() => match op {
                UnaryOp::Neg => x.fact.neg(),
                UnaryOp::Exp
                | UnaryOp::Cosh
                | UnaryOp::NormalSf
                | UnaryOp::NormalCdf
                | UnaryOp::Erfc => Positive,
                UnaryOp::Sin | UnaryOp::Cos => Defined,
                UnaryOp::Erf
                | UnaryOp::Atan
                | UnaryOp::Sinh
                | UnaryOp::Tanh
                | UnaryOp::Asinh
                | UnaryOp::ExpM1 => x.fact,
                UnaryOp::Ln if x.fact == Positive => Defined,
                UnaryOp::RequirePositive if x.fact == Positive => Positive,
                UnaryOp::Sqrt | UnaryOp::SquaredRoot if matches!(x.fact, Zero | Positive) => x.fact,
                UnaryOp::Root(n) if n % 2 == 1 || (*n > 0 && matches!(x.fact, Positive | Zero)) => {
                    x.fact
                }
                UnaryOp::Powi(n) if *n > 0 || x.fact.nonzero() => {
                    if x.fact.nonzero() && n % 2 == 0 {
                        Positive
                    } else {
                        x.fact
                    }
                }
                _ => Unknown,
            },
            Self::Combine(op, x, y) if x.fact.defined() && y.fact.defined() => match op {
                BinaryOp::Add | BinaryOp::Sub => {
                    let right = if matches!(op, BinaryOp::Add) {
                        y.fact
                    } else {
                        y.fact.neg()
                    };
                    if x.fact == right || right == Zero {
                        x.fact
                    } else if x.fact == Zero {
                        right
                    } else {
                        Defined
                    }
                }
                BinaryOp::Div if !y.fact.nonzero() => Unknown,
                BinaryOp::Mul | BinaryOp::Div => match y.fact {
                    Positive => x.fact,
                    Negative => x.fact.neg(),
                    Zero => Zero,
                    _ => Defined,
                },
                BinaryOp::Pow if x.fact == Positive => Positive,
                _ => Unknown,
            },
            _ => Unknown,
        }
    }
}

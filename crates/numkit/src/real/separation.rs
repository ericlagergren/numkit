//! A conservative separation bound for arithmetic and square roots.
//!
//! Write x = a/b with a and b algebraic integers in a common number
//! field of degree at most D. For radix R, bound the absolute values
//! of every conjugate of a and b by R^n and R^d respectively.
//! If a is nonzero, its field norm is a nonzero integer. The other
//! conjugates contribute at most R^(n(D−1)), so |x| ≥ R^(-n(D−1)−d).
//! Overflow of any bound disables the proof.

use super::{BinaryOp, Bounds, RealEndpoint, UnaryOp};
use crate::{FloatContext, QuadraticSurd, Rational};

/// Bounds for one representation as a quotient of algebraic integers.
#[derive(Clone, Copy)]
pub(super) struct Height {
    /// Radix exponent bounding all numerator conjugates.
    n: u64,
    /// Radix exponent bounding all denominator conjugates.
    d: u64,
    /// Upper bound on the degree of the common number field.
    degree: u64,
}

impl Height {
    /// Use the reduced numerator and denominator.
    pub(super) fn rational(x: &Rational) -> Self {
        // A bit count bounds the radix exponent in either supported radix.
        Self {
            n: x.numerator().bits(),
            d: if x.is_integer() {
                0
            } else {
                x.denominator().bits()
            },
            degree: 1,
        }
    }

    /// Bound the stored significand and its radix scaling.
    pub(super) fn exact<T: RealEndpoint>(x: &T) -> Self {
        // Keep the exponent symbolic, even for very small inputs.
        Self {
            n: x.precision() as u64 + x.exponent().max(0) as u64,
            d: x.exponent().min(0).unsigned_abs(),
            degree: 1,
        }
    }

    /// Apply the arithmetic rules to the rational and radical parts.
    pub(super) fn surd(x: &QuadraticSurd) -> Option<Self> {
        let (part, square, _) = x.parts();
        let root = Self::rational(square).apply(UnaryOp::Sqrt)?;
        Self::rational(part).combine(BinaryOp::Add, root)
    }

    /// Propagate height through a supported unary operation.
    pub(super) fn apply(self, op: UnaryOp) -> Option<Self> {
        match op {
            UnaryOp::Neg | UnaryOp::SquaredRoot | UnaryOp::RequirePositive => Some(self),
            // sqrt(a/b) = ±sqrt(ab)/b. Adjoining the integral root
            // increases the field degree by at most a factor of two.
            UnaryOp::Sqrt => Some(Self {
                n: self.n.checked_add(self.d)?.div_ceil(2),
                d: self.d,
                degree: self.degree.checked_mul(2)?,
            }),
            _ => None,
        }
    }

    /// Bound the numerator and denominator after cross multiplication.
    pub(super) fn combine(self, op: BinaryOp, other: Self) -> Option<Self> {
        // A product bounds the degree of the compositum even for
        // dependent roots. The evaluator separately checks all domains.
        let degree = self.degree.checked_mul(other.degree)?;
        let (n, d) = match op {
            BinaryOp::Add | BinaryOp::Sub => {
                let left = self.n.checked_add(other.d)?;
                let right = other.n.checked_add(self.d)?;
                (
                    left.max(right).checked_add(1)?,
                    self.d.checked_add(other.d)?,
                )
            }
            BinaryOp::Mul => (self.n.checked_add(other.n)?, self.d.checked_add(other.d)?),
            BinaryOp::Div => (self.n.checked_add(other.d)?, self.d.checked_add(other.n)?),
            BinaryOp::Atan2 => return None,
        };
        Some(Self { n, d, degree })
    }

    /// A strict upper bound R^(-cut) for the magnitude proves zero.
    fn cut(self) -> Option<u64> {
        self.n.checked_mul(self.degree - 1)?.checked_add(self.d)
    }

    /// Try zero first, then a short radix fraction inside the interval.
    /// The latter covers representable results and exact halfway cases.
    /// The trial precision grows with the pass, leaving room for the
    /// degree factor in the proof for x minus the proposed value.
    pub(super) fn identify<T: RealEndpoint>(
        self,
        bounds: &Bounds<T>,
        cx: &T::Context,
    ) -> Option<Bounds<T>> {
        let (lo, hi) = bounds.as_bounds();
        if bounds.contains_zero() {
            let cut = self.cut()?;
            let inside = |v: &T| v.is_zero() || i128::from(v.adjusted()) < -i128::from(cut);
            // The norm proves the value, leaving the zero sign open.
            if inside(lo) && inside(hi) {
                return Bounds::new(-T::ZERO, T::ZERO).ok();
            }
            return None;
        }

        let digits = cx.precision() as u64 / self.degree / 2;
        if digits == 0 {
            return None;
        }
        let candidate = T::Context::new(digits as usize).ok()?.round(lo);
        if !candidate.is_finite() || &candidate < lo || &candidate > hi {
            return None;
        }
        let cut = self
            .combine(BinaryOp::Sub, Self::exact(&candidate))?
            .cut()?;
        // Since the candidate lies inside, the outward width bounds
        // |x - candidate|. Compare exponents without constructing R^cut.
        let width = bounds.width_with(&mut { *cx }).ok()?;
        if !width.is_zero() && i128::from(width.adjusted()) < -i128::from(cut) {
            return Bounds::singleton(candidate).ok();
        }
        None
    }
}

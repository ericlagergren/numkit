//! A conservative separation bound for arithmetic and radicals.
//!
//! Write x = a/b with a and b algebraic integers in a common number
//! field of degree at most D. For radix R, bound the absolute values
//! of every conjugate of a and b by R^n and R^d respectively.
//! If a is nonzero, its field norm is a nonzero integer. The other
//! conjugates contribute at most R^(n(D−1)), so |x| ≥ R^(-n(D−1)−d).
//! Each distinct radical node contributes its degree once. The immutable
//! graph stays alive for the lifetime of the evaluator. Thus the node
//! address identifies the same extension even across refinement passes.

mod rounding;
use alloc::{collections::BTreeMap, rc::Rc};

use num_traits::ToPrimitive;
pub(super) use rounding::rounding_test;

use super::{BinaryOp, Bounds, RealEndpoint, UnaryOp};
use crate::{BigUint, FloatContext, QuadraticSurd, Rational};

/// Extensions are usually absent or come from a single radical.
#[derive(Clone)]
enum Roots {
    /// The rational field needs no extension.
    None,
    /// One radical can keep its identity and degree inline.
    One(usize, u32),
    /// More radical nodes still need logarithmic deduplication.
    Many(Rc<BTreeMap<usize, u32>>),
}

impl Roots {
    /// Record a root and report whether it is new to the field.
    fn insert(&mut self, key: usize, degree: u32) -> bool {
        match self {
            Self::None => *self = Self::One(key, degree),
            Self::One(old, k) if *old == key => {
                *k = degree;
                return false;
            }
            Self::One(old, k) => {
                *self = Self::Many(Rc::new(BTreeMap::from([(*old, *k), (key, degree)])))
            }
            Self::Many(roots) => {
                if roots.get(&key) == Some(&degree) {
                    return false;
                }
                return Rc::make_mut(roots).insert(key, degree).is_none();
            }
        }
        true
    }
}

/// Bounds for one representation as a quotient of algebraic integers.
#[derive(Clone)]
pub(super) struct Height {
    /// Radix exponent bounding all numerator conjugates.
    n: BigUint,
    /// Radix exponent bounding all denominator conjugates.
    d: BigUint,
    /// Upper bound on the degree of the common number field.
    degree: BigUint,
    /// Degree of each radical extension, indexed by node identity.
    roots: Roots,
}

impl Height {
    /// Use the reduced numerator and denominator.
    pub(super) fn rational(x: &Rational) -> Self {
        // A bit count bounds the radix exponent in either supported radix.
        Self {
            n: x.numerator().bits().into(),
            d: if x.is_integer() {
                BigUint::ZERO
            } else {
                x.denominator().bits().into()
            },
            degree: BigUint::ONE,
            roots: Roots::None,
        }
    }

    /// Preserve a separate radix scale in the numerator or denominator bound.
    pub(super) fn scaled(mut self, exponent: i128) -> Self {
        if exponent < 0 {
            self.d += exponent.unsigned_abs();
        } else {
            self.n += exponent as u128;
        }
        self
    }

    /// Swap numerator and denominator bounds for a nonzero value.
    pub(super) const fn reciprocal(mut self) -> Self {
        core::mem::swap(&mut self.n, &mut self.d);
        self
    }

    /// Bound the stored significand and its radix scaling.
    pub(super) fn exact<T: RealEndpoint>(x: &T) -> Self {
        // Keep the exponent symbolic, even for very small inputs.
        Self {
            n: (x.precision() as u64 + x.exponent().max(0) as u64).into(),
            d: x.exponent().min(0).unsigned_abs().into(),
            degree: BigUint::ONE,
            roots: Roots::None,
        }
    }

    /// Apply the arithmetic rules to the rational and radical parts.
    pub(super) fn surd(x: &QuadraticSurd, key: usize) -> Option<Self> {
        let (part, square, _) = x.parts();
        let rational = Self::rational(part);
        if *square == Rational::ZERO {
            return Some(rational);
        }
        let root = Self::rational(square).apply(UnaryOp::Sqrt, key)?;
        rational.combine(BinaryOp::Add, root)
    }

    /// Every conjugate bound raises to the same positive power.
    pub(super) fn positive_power(mut self, power: &BigUint) -> Self {
        self.n *= power;
        self.d *= power;
        self
    }

    /// Propagate height through a supported unary operation.
    pub(super) fn apply(mut self, op: UnaryOp, key: usize) -> Option<Self> {
        match op {
            UnaryOp::Neg | UnaryOp::SquaredRoot | UnaryOp::RequirePositive => (),
            UnaryOp::Powi(power) => {
                if power < 0 {
                    core::mem::swap(&mut self.n, &mut self.d);
                }
                self.n *= power.unsigned_abs();
                self.d *= power.unsigned_abs();
            }
            UnaryOp::Sqrt | UnaryOp::Root(_) => {
                let degree = if let UnaryOp::Root(k) = op { k } else { 2 };
                if degree == 0 {
                    return None;
                }
                // The kth root of a/b can be represented as a kth root
                // of a*b^(k-1) divided by b, choosing the correct sign.
                self.n = (self.n + &self.d * (degree - 1) + (degree - 1)) / degree;
                self.degree *= degree;
                self.roots.insert(key, degree);
            }
            _ => return None,
        }
        Some(self)
    }

    /// Combine the two fields by adjoining each additional root once.
    pub(super) fn combine(mut self, op: BinaryOp, other: Self) -> Option<Self> {
        match op {
            BinaryOp::Add | BinaryOp::Sub => {
                self.n = (self.n + &other.d).max(other.n + &self.d) + 1u8;
                self.d += other.d;
            }
            BinaryOp::Mul => {
                self.n += other.n;
                self.d += other.d;
            }
            BinaryOp::Div => {
                self.n += other.d;
                self.d += other.n;
            }
            _ => return None,
        }
        let mut adjoin = |key, k| {
            if self.roots.insert(key, k) {
                self.degree *= k;
            }
        };
        match other.roots {
            Roots::None => (),
            Roots::One(key, k) => adjoin(key, k),
            Roots::Many(roots) => roots.iter().for_each(|(&key, &k)| adjoin(key, k)),
        }
        Some(self)
    }

    /// Beyond u64 no nonzero endpoint exponent can satisfy the test.
    fn cut(&self) -> Option<u64> {
        (&self.n * (&self.degree - 1u8) + &self.d).to_u64()
    }

    /// Try zero first, then a short radix fraction inside the interval.
    /// The latter covers representable results and exact halfway cases.
    /// The trial precision grows with the pass, leaving room for the
    /// degree factor in the proof for x minus the proposed value.
    pub(super) fn identify<T: RealEndpoint>(
        &self,
        bounds: &Bounds<T>,
        cx: &T::Context,
    ) -> Option<Bounds<T>> {
        let (lo, hi) = bounds.as_bounds();
        if bounds.contains_zero() {
            let cut = self.cut()?;
            if inside(bounds, cut) {
                return Bounds::new(-T::ZERO, T::ZERO).ok();
            }
            return None;
        }

        let digits = cx.precision() as u64 / self.degree.to_u64()? / 2;
        if digits == 0 {
            return None;
        }
        let candidate = T::Context::new(digits as usize).ok()?.round(lo);
        if !candidate.is_finite() || &candidate < lo || &candidate > hi {
            return None;
        }
        let cut = self
            .clone()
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

/// The strict radix threshold excludes every nonzero value in the interval.
fn inside<T: RealEndpoint>(bounds: &Bounds<T>, cut: u64) -> bool {
    let small = |v: &T| v.is_zero() || i128::from(v.adjusted()) < -i128::from(cut);
    let (lo, hi) = bounds.as_bounds();
    small(lo) && small(hi)
}

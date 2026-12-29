//! A norm bound for the distance of an arithmetic expression from zero.
//! See docs/real/SEPARATION.md for the proof and the two radix tests.

use alloc::{collections::BTreeMap, rc::Rc, vec};

use super::{BinaryOp, Bounds, Node, RealEndpoint, UnaryOp};
use crate::Rational;

mod rounding;
pub(super) use rounding::rounding_test;

/// After ordinary evaluation has proved the domains, try to narrow only
/// the requested result. Cache the exponent or its unavailability for the
/// remaining passes of this evaluation.
pub(super) fn zero_test<T: RealEndpoint>(root: &Node<T>) -> impl FnMut(Bounds<T>) -> Bounds<T> {
    let mut exponent = None;
    move |ordinary| {
        if ordinary.is_singleton() || !ordinary.contains_zero() {
            return ordinary;
        }
        if let Some(bits) = *exponent.get_or_insert_with(|| separation(root))
            && inside(&ordinary, bits)
        {
            return Bounds::new(-T::ZERO, T::ZERO).unwrap_or(ordinary);
        }
        ordinary
    }
}

/// For radix r, adjusted(x) < −k implies |x| < r⁻ᵏ.
/// Taking k = ceil(bits / floor(log₂ r)) gives r⁻ᵏ ≤ 2⁻ᵇⁱᵗˢ.
/// Never convert a large bound to a signed exponent or form the power.
fn inside<T: RealEndpoint>(bounds: &Bounds<T>, bits: u128) -> bool {
    let places = bits.div_ceil(u128::from(T::RADIX.ilog2()));
    let small = |x: &T| {
        let e = x.adjusted();
        x.is_zero() || (e < 0 && u128::from(e.unsigned_abs()) > places)
    };
    let (lo, hi) = bounds.as_bounds();
    small(lo) && small(hi)
}

/// The value is a/b with algebraic integers a,b and b nonzero.
/// Every conjugate of a has magnitude ≤ 2^top, and likewise for b.
#[derive(Clone, Copy)]
struct Height {
    /// Binary exponent bounding the numerator conjugates.
    top: u128,
    /// Binary exponent bounding the denominator conjugates.
    bottom: u128,
}

impl Height {
    /// Integer bounds for a rational leaf or one component of a surd.
    fn rational(q: &Rational) -> Self {
        Self {
            top: bits(q.numerator_limbs()),
            bottom: if q.is_integer() {
                0
            } else {
                bits(q.denominator_limbs())
            },
        }
    }

    /// x = c R^e. Move negative exponents into the denominator, without
    /// forming either power. The adjusted exponent counts all digits in
    /// the integer numerator after that shift, including trailing zeros.
    fn exact<T: RealEndpoint>(x: &T) -> Option<Self> {
        if x.is_zero() {
            return Some(Self { top: 0, bottom: 0 });
        }
        // Widen before negation or subtraction. The difference of two
        // i64 exponents plus one, scaled by at most four, fits in u128.
        let low = i128::from(x.exponent().min(0));
        let digits = i128::from(x.adjusted()) + 1 - low;
        let factor = u128::from(T::RADIX.next_power_of_two().ilog2());
        Some(Self {
            top: u128::try_from(digits).ok()? * factor,
            bottom: low.unsigned_abs() * factor,
        })
    }

    /// The negative base-two exponent in the norm bound.
    fn exponent(self, degree: u128) -> Option<u128> {
        (degree - 1).checked_mul(self.top)?.checked_add(self.bottom)
    }

    /// The numerator b·root(a/b,n) has nth power a·b^(n−1).
    /// Adjoining this root increases the field degree by at most n.
    fn root(self, n: u32, degree: &mut u128) -> Option<Self> {
        let n = u128::from(n);
        let product = self.bottom.checked_mul(n.checked_sub(1)?)?;
        let top = self.top.checked_add(product)?.div_ceil(n);
        *degree = degree.checked_mul(n)?;
        Some(Self {
            top,
            bottom: self.bottom,
        })
    }

    /// Bound both conjugate magnitudes after combining two fractions.
    fn combine(self, op: BinaryOp, other: Self) -> Option<Self> {
        let (a, b) = (self.top, self.bottom);
        let (c, d) = (other.top, other.bottom);
        let (top, bottom) = match op {
            BinaryOp::Add | BinaryOp::Sub => (
                a.checked_add(d)?.max(b.checked_add(c)?).checked_add(1)?,
                b.checked_add(d)?,
            ),
            BinaryOp::Mul => (a.checked_add(c)?, b.checked_add(d)?),
            BinaryOp::Div => (a.checked_add(d)?, b.checked_add(c)?),
            BinaryOp::Atan2 => return None,
        };
        Some(Self { top, bottom })
    }
}

/// Bit length without copying a large component. Even a 64-bit word
/// count times 64 fits in u128.
fn bits(mut words: impl DoubleEndedIterator<Item = u64> + ExactSizeIterator) -> u128 {
    match words.next_back() {
        None => 0,
        Some(high) => words.len() as u128 * 64 + u128::from(64 - high.leading_zeros()),
    }
}

/// A nonzero answer has magnitude at least 2^−((D−1)top + bottom).
fn separation<T: RealEndpoint>(root: &Node<T>) -> Option<u128> {
    let (degree, h) = estimate(root)?;
    h.exponent(degree)
}

/// Count each distinct root once, including for shared operands.
fn estimate<T: RealEndpoint>(root: &Node<T>) -> Option<(u128, Height)> {
    let mut degree = 1_u128;
    let mut heights = BTreeMap::<*const Node<T>, Height>::new();
    let mut stack = vec![root];
    while let Some(node) = stack.pop() {
        let key = core::ptr::from_ref(node);
        if heights.contains_key(&key) {
            continue;
        }
        let height = match node {
            Node::Exact(x) => Height::exact(x)?,
            Node::Number(q) => Height::rational(q),
            Node::Surd(s) => {
                let (a, q, subtract) = s.parts();
                let rational = Height::rational(a);
                if *q == Rational::ZERO {
                    rational
                } else {
                    // The stored magnitude squared already includes the
                    // coefficient. One root suffices for either sign.
                    let op = if subtract {
                        BinaryOp::Sub
                    } else {
                        BinaryOp::Add
                    };
                    rational.combine(op, Height::rational(q).root(2, &mut degree)?)?
                }
            }
            Node::Apply(op @ (UnaryOp::Neg | UnaryOp::Sqrt | UnaryOp::NthRoot(_)), arg) => {
                let Some(&h) = heights.get(&Rc::as_ptr(&arg.node)) else {
                    stack.extend([node, &arg.node]);
                    continue;
                };
                match *op {
                    UnaryOp::Sqrt => h.root(2, &mut degree)?,
                    UnaryOp::NthRoot(n) => h.root(n, &mut degree)?,
                    _ => h,
                }
            }
            Node::Combine(op, a, b) => {
                let (Some(left), Some(right)) = (
                    heights.get(&Rc::as_ptr(&a.node)),
                    heights.get(&Rc::as_ptr(&b.node)),
                ) else {
                    stack.extend([node, &b.node, &a.node]);
                    continue;
                };
                left.combine(*op, *right)?
            }
            _ => return None,
        };
        heights.insert(key, height);
    }
    Some((degree, *heights.get(&core::ptr::from_ref(root))?))
}

#[cfg(test)]
mod tests {
    use super::{Height, inside, separation, zero_test};
    use crate::{
        Decimal,
        binary::Float,
        real::{Bounds, Real, RealEndpoint},
    };

    #[test]
    fn native_input_extreme_exponents() -> Result<(), Box<dyn std::error::Error>> {
        fn check<T: RealEndpoint>(factor: u128) -> Result<(), Box<dyn std::error::Error>> {
            let k = crate::MAX_EXPONENT;
            let n = u128::try_from(k)?;
            let tiny = Height::exact(&-T::unit(k)?).ok_or("tiny")?;
            assert_eq!((tiny.top, tiny.bottom), (factor, n * factor));
            let huge = Height::exact(&T::unit(-k)?).ok_or("huge")?;
            assert_eq!((huge.top, huge.bottom), ((n + 1) * factor, 0));
            let zero = Height::exact(&-T::ZERO).ok_or("zero")?;
            assert_eq!((zero.top, zero.bottom), (0, 0));
            Ok(())
        }
        check::<Float>(1)?;
        check::<Decimal>(4)
    }

    #[test]
    fn strict_radix_thresholds() -> Result<(), Box<dyn std::error::Error>> {
        fn check<T: RealEndpoint + core::fmt::Debug>(
            k: i64,
        ) -> Result<(), Box<dyn std::error::Error>> {
            let edge = T::unit(k)?;
            let small = T::unit(k + 1)?;
            let narrow = Bounds::new(-small.clone(), small.clone())?;
            assert!(inside(&narrow, 6));
            assert!(!inside(&narrow, u128::MAX));
            assert!(!inside(&Bounds::new(-edge.clone(), T::ZERO)?, 6));
            assert!(!inside(&Bounds::new(T::ZERO, edge)?, 6));
            let positive = Bounds::new(T::unit(k + 2)?, small)?;
            let root = Real::<T>::from(0);
            assert_eq!(zero_test(&root.node)(positive.clone()), positive);
            Ok(())
        }
        check::<Float>(6)?;
        check::<Decimal>(2)
    }

    #[test]
    fn large_root_metadata_is_checked() -> Result<(), &'static str> {
        let mut degree = 1;
        let h = Height { top: 3, bottom: 2 };
        let x = h.root(u32::MAX, &mut degree).ok_or("degree")?;
        assert_eq!((x.top, x.bottom, degree), (3, 2, u128::from(u32::MAX)));
        assert!(h.root(0, &mut degree).is_none());
        let huge = Height {
            top: 0,
            bottom: u128::MAX,
        };
        assert!(huge.root(3, &mut degree).is_none());

        let mut root = Real::<Decimal>::from(1);
        for _ in 0..5 {
            root = root.nth_root(u32::MAX);
        }
        assert_eq!(separation(&root.node), None);
        let ordinary = Bounds::new(-Decimal::ONE, Decimal::ONE).map_err(|_| "bounds")?;
        assert_eq!(zero_test(&root.node)(ordinary.clone()), ordinary);
        Ok(())
    }

    #[test]
    fn checked_overflow_and_unsupported_nodes_skip_proof() {
        let mut root = Real::<Decimal>::from(2);
        let mut square = root.clone();
        for _ in 0..128 {
            root = root.sqrt();
            square = &square * &square;
        }
        for value in [root, square, Real::pi()] {
            assert_eq!(separation(&value.node), None);
        }
    }
}

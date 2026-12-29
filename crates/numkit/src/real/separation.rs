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
    visit(root, &mut BTreeMap::new())
}

/// A local field-degree bound remains usable when a later query reaches
/// this subgraph through a different parent. Overflow of this bound does
/// not invalidate a tighter count of distinct roots in a fresh traversal.
#[derive(Clone, Copy)]
struct Local {
    /// Magnitude bounds for the two algebraic integers.
    height: Height,
    /// Upper bound on the degree, possibly counting shared roots twice.
    degree: Option<u128>,
}

impl Local {
    /// Embed a rational in the base field.
    const fn rational(height: Height) -> Self {
        Self {
            height,
            degree: Some(1),
        }
    }

    /// Also update the product over the newly visited root nodes.
    fn root(self, n: u32, distinct: &mut u128) -> Option<Self> {
        Some(Self {
            height: self.height.root(n, distinct)?,
            degree: self.degree.and_then(|d| d.checked_mul(u128::from(n))),
        })
    }

    /// The compositum has degree at most the product of both degrees.
    /// Identical nodes require no field extension.
    fn combine(self, op: BinaryOp, other: Self, shared: bool) -> Option<Self> {
        let degree = if shared {
            self.degree
        } else {
            self.degree
                .zip(other.degree)
                .and_then(|(a, b)| a.checked_mul(b))
        };
        Some(Self {
            height: self.height.combine(op, other.height)?,
            degree,
        })
    }
}

/// Cache supported and unsupported subgraphs by live node address.
type Cache<T> = BTreeMap<*const Node<T>, Option<Local>>;

/// Each child has already passed ordinary evaluation. Visit at most once
/// per cache, even when many boundary queries share an unsupported leaf.
fn visit<T: RealEndpoint>(root: &Node<T>, cache: &mut Cache<T>) -> Option<(u128, Height)> {
    let fresh = cache.is_empty();
    let mut distinct = 1_u128;
    let mut stack = vec![root];
    while let Some(node) = stack.pop() {
        let key = core::ptr::from_ref(node);
        if cache.contains_key(&key) {
            continue;
        }
        let local = match node {
            Node::Exact(x) => Height::exact(x).map(Local::rational),
            Node::Number(q) => Some(Local::rational(Height::rational(q))),
            Node::Surd(s) => {
                let (a, q, subtract) = s.parts();
                let rational = Local::rational(Height::rational(a));
                if *q == Rational::ZERO {
                    Some(rational)
                } else {
                    // The stored magnitude squared already includes the
                    // coefficient. One root suffices for either sign.
                    let op = if subtract {
                        BinaryOp::Sub
                    } else {
                        BinaryOp::Add
                    };
                    Local::rational(Height::rational(q))
                        .root(2, &mut distinct)
                        .and_then(|radical| rational.combine(op, radical, false))
                }
            }
            Node::Apply(op @ (UnaryOp::Neg | UnaryOp::Sqrt | UnaryOp::NthRoot(_)), arg) => {
                let Some(&h) = cache.get(&Rc::as_ptr(&arg.node)) else {
                    stack.extend([node, &arg.node]);
                    continue;
                };
                match *op {
                    UnaryOp::Sqrt => h.and_then(|x| x.root(2, &mut distinct)),
                    UnaryOp::NthRoot(n) => h.and_then(|x| x.root(n, &mut distinct)),
                    _ => h,
                }
            }
            Node::Combine(op, a, b) => {
                let (Some(&left), Some(&right)) = (
                    cache.get(&Rc::as_ptr(&a.node)),
                    cache.get(&Rc::as_ptr(&b.node)),
                ) else {
                    stack.extend([node, &b.node, &a.node]);
                    continue;
                };
                left.zip(right)
                    .and_then(|(x, y)| x.combine(*op, y, Rc::ptr_eq(&a.node, &b.node)))
            }
            _ => None,
        };
        cache.insert(key, local);
    }
    let h = (*cache.get(&core::ptr::from_ref(root))?)?;
    Some((if fresh { distinct } else { h.degree? }, h.height))
}

/// Construct one lazy proof cache per pass. All queried nodes must stay
/// alive throughout the pass. Do not replace a singleton, including its
/// quantum and any sign already proved by evaluation.
pub(super) fn domain_test<'a, T: RealEndpoint + 'a>() -> impl FnMut(&'a Node<T>, &Bounds<T>) -> bool
{
    let mut cache = Cache::new();
    move |node, bounds| {
        !bounds.is_singleton()
            && bounds.contains_zero()
            && visit(node, &mut cache)
                .and_then(|(degree, height)| height.exponent(degree))
                .is_some_and(|bits| inside(bounds, bits))
    }
}

#[cfg(test)]
mod tests {
    use super::{Cache, Height, estimate, inside, separation, visit, zero_test};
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
    fn overlapping_queries_share_metadata_and_bound_degree() -> Result<(), &'static str> {
        let x = Real::<Decimal>::from(2).sqrt();
        let mut cache = Cache::new();
        assert_eq!(visit(&x.node, &mut cache).ok_or("first")?.0, 2);
        let square = &x * &x;
        assert_eq!(visit(&square.node, &mut cache).ok_or("shared")?.0, 2);
        let mut overlap = &square - &x;
        assert_eq!(visit(&overlap.node, &mut cache).ok_or("product")?.0, 4);
        assert_eq!(estimate(&overlap.node).ok_or("distinct")?.0, 2);
        // Local bounds can overflow on a small graph with shared paths.
        // The final test still counts just one distinct square root.
        for _ in 0..8 {
            overlap = &overlap - (-&overlap);
        }
        assert!(visit(&overlap.node, &mut cache).is_none());
        assert_eq!(estimate(&overlap.node).ok_or("distinct")?.0, 2);
        assert_eq!(cache.len(), 4 + 2 * 8);
        let unsupported = overlap + Real::pi();
        assert!(visit(&unsupported.node, &mut cache).is_none());
        assert!(visit(&unsupported.node, &mut cache).is_none());
        assert_eq!(cache.len(), 4 + 2 * 8 + 2);
        Ok(())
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

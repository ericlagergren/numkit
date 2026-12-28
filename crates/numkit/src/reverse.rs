//! Reverse-mode differentiation of scalar expressions with shared subexpressions.
//!
//! Record the forward pass on a [`Tape`], then choose a scalar output
//! and ask for its derivatives with respect to any recorded values.
//! A pullback costs one pass over the prefix ending at the output.
//! Variables can be cloned and reused until the tape is reset.
//!
//! ```
//! use numkit::{Rational, reverse::Tape};
//! let mut tape = Tape::new(5);
//! let x = tape.input(Rational::from_integer(3))?;
//! let y = tape.input(Rational::from_integer(2))?;
//! let xy = tape.mul(&x, &y)?;
//! let square = tape.mul(&xy, &xy)?;
//! let f = tape.add(&square, &xy)?;
//! assert_eq!(tape.value(&f)?, &Rational::from_integer(42));
//! let gradient = tape.gradient(&f, &[&x, &y])?;
//! assert_eq!(gradient, [26, 39].map(Rational::from_integer));
//! # Ok::<(), numkit::ConversionError>(())
//! ```

use alloc::{rc::Rc, vec::Vec};
use core::ops::Div;

#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, Global};
use crate::{ConversionError, DecimalArithmetic, DecimalExp, DecimalTrig, PairScalar};

/// Handle to a recorded scalar. Cloning a handle does not add a node.
#[derive(Debug, Clone)]
pub struct Variable {
    /// Allocation identity prevents accidental reuse after reset or across tapes.
    owner: Rc<()>,
    /// Nodes are immutable and appended in topological order.
    slot: usize,
}

/// A primal value and at most two local derivatives with respect to earlier nodes.
#[derive(Debug)]
struct Node<T> {
    /// Function value at the recorded point.
    value: T,
    /// The same parent may occur twice, for instance when squaring a variable.
    parents: [Option<(usize, T)>; 2],
}

/// Single-threaded reverse-mode tape with a caller-specified node limit.
///
/// The limit bounds the number of stored scalars, not their individual
/// sizes. Decimal operations retain the scalar's rounding and nonfinite
/// behavior. The tape differentiates the underlying formulas at the
/// recorded primal values. It does not differentiate the rounding steps.
/// Use `Rational` for exact arithmetic at the cost of growing coefficients.
#[derive(Debug)]
pub struct Tape<T, #[cfg(has_allocator_api)] A: Allocator = Global> {
    /// Identity for the current recording.
    owner: Rc<()>,
    /// Storage for at most `limit` nodes.
    #[cfg(not(has_allocator_api))]
    nodes: Vec<Node<T>>,
    /// Storage allocated by the caller.
    #[cfg(has_allocator_api)]
    nodes: Vec<Node<T>, A>,
    /// Maximum node count for each recording.
    limit: usize,
}

impl<T> Tape<T> {
    /// Create a tape that can record at most `limit` inputs and operations
    /// in total. Storage grows as values are recorded.
    pub fn new(limit: usize) -> Self {
        Self {
            owner: Rc::new(()),
            nodes: Vec::new(),
            limit,
        }
    }
}

impl<T, #[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Tape, T) {
    /// Use `allocator` for recorded nodes and temporary adjoints (Rust 1.100+).
    /// Variable identities, returned gradients and scalar values remain independent.
    #[cfg(has_allocator_api)]
    pub fn new_in(limit: usize, allocator: A) -> Self {
        Self {
            owner: Rc::new(()),
            nodes: Vec::new_in(allocator),
            limit,
        }
    }

    /// Number of recorded inputs and operations.
    pub const fn len(&self) -> usize {
        self.nodes.len()
    }

    /// Whether the current recording is empty.
    pub const fn is_empty(&self) -> bool {
        self.nodes.is_empty()
    }

    /// Invalidate all existing handles, retaining the node buffer for reuse.
    pub fn reset(&mut self) {
        self.nodes.clear();
        self.owner = Rc::new(());
    }

    /// Borrow a recorded value.
    ///
    /// # Errors
    ///
    /// Foreign handles and handles from an earlier recording give `Invalid`.
    pub fn value(&self, v: &Variable) -> Result<&T, ConversionError> {
        if !Rc::ptr_eq(&self.owner, &v.owner) {
            return Err(ConversionError::Invalid);
        }
        self.nodes
            .get(v.slot)
            .map(|node| &node.value)
            .ok_or(ConversionError::Invalid)
    }

    /// Commit a complete node only after the capacity check succeeds.
    fn record(&mut self, node: Node<T>) -> Result<Variable, ConversionError> {
        if self.len() >= self.limit {
            return Err(ConversionError::Range);
        }
        self.nodes
            .try_reserve(1)
            .map_err(|_| ConversionError::Range)?;
        let slot = self.len();
        self.nodes.push(node);
        Ok(Variable {
            owner: self.owner.clone(),
            slot,
        })
    }

    /// Record an input or constant.
    ///
    /// # Errors
    ///
    /// Returns `Range` at the node or allocation limit.
    pub fn input(&mut self, value: T) -> Result<Variable, ConversionError> {
        self.record(Node {
            value,
            parents: [None, None],
        })
    }
}

impl<T: PairScalar, #[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Tape, T) {
    /// Record a sum.
    ///
    /// # Errors
    ///
    /// Rejects invalid handles and an exhausted tape.
    pub fn add(&mut self, a: &Variable, b: &Variable) -> Result<Variable, ConversionError> {
        let value = self.value(a)?.clone() + self.value(b)?.clone();
        self.record(Node {
            value,
            parents: [Some((a.slot, T::PAIR_ONE)), Some((b.slot, T::PAIR_ONE))],
        })
    }

    /// Record a difference.
    ///
    /// # Errors
    ///
    /// Rejects invalid handles and an exhausted tape.
    pub fn sub(&mut self, a: &Variable, b: &Variable) -> Result<Variable, ConversionError> {
        let value = self.value(a)?.clone() - self.value(b)?.clone();
        self.record(Node {
            value,
            parents: [Some((a.slot, T::PAIR_ONE)), Some((b.slot, -T::PAIR_ONE))],
        })
    }

    /// Record a product.
    ///
    /// # Errors
    ///
    /// Rejects invalid handles and an exhausted tape.
    pub fn mul(&mut self, a: &Variable, b: &Variable) -> Result<Variable, ConversionError> {
        let (x, y) = (self.value(a)?.clone(), self.value(b)?.clone());
        self.record(Node {
            value: x.clone() * y.clone(),
            parents: [Some((a.slot, y)), Some((b.slot, x))],
        })
    }

    /// Record a quotient. Use the rounded quotient to compute the
    /// denominator derivative without forming the denominator squared.
    ///
    /// # Errors
    ///
    /// Rejects invalid handles, zero denominators and an exhausted tape.
    pub fn div(&mut self, a: &Variable, b: &Variable) -> Result<Variable, ConversionError>
    where
        T: Div<Output = T>,
    {
        let (x, y) = (self.value(a)?.clone(), self.value(b)?.clone());
        if y == T::PAIR_ZERO {
            return Err(ConversionError::DivisionByZero);
        }
        let value = x / y.clone();
        let dx = T::PAIR_ONE / y.clone();
        let dy = -value.clone() / y;
        self.record(Node {
            value,
            parents: [Some((a.slot, dx)), Some((b.slot, dy))],
        })
    }

    /// Return partial derivatives in request order. Repeated requests
    /// repeat the result. Unrelated nodes have derivative zero. A fresh
    /// sweep uses at most one adjoint per recorded node through `output`.
    /// Multiple sweeps can share the same recording.
    ///
    /// # Errors
    ///
    /// Returns `Invalid` for foreign or stale variables and `Range`
    /// if the gradient or the working array cannot be allocated.
    pub fn gradient(
        &self,
        output: &Variable,
        inputs: &[&Variable],
    ) -> Result<Vec<T>, ConversionError> {
        self.value(output)?;
        for input in inputs {
            self.value(input)?;
        }
        let mut adjoints = vec_in!(0, self.nodes.allocator().clone());
        adjoints
            .try_reserve_exact(output.slot + 1)
            .map_err(|_| ConversionError::Range)?;
        adjoints.resize(output.slot, None);
        adjoints.push(Some(T::PAIR_ONE));
        for (i, node) in self.nodes.iter().take(adjoints.len()).enumerate().rev() {
            let (parents, rest) = adjoints.split_at_mut(i);
            // An unrelated node can have a nonfinite local derivative.
            // Skip it entirely rather than multiplying that derivative by zero.
            let Some(Some(seed)) = rest.first() else {
                continue;
            };
            for (j, slope) in node.parents.iter().flatten() {
                let slot = parents.get_mut(*j).ok_or(ConversionError::Invalid)?;
                let contribution = seed.clone() * slope.clone();
                *slot = Some(match slot.take() {
                    None => contribution,
                    Some(previous) => previous + contribution,
                });
            }
        }
        let mut result = Vec::new();
        result
            .try_reserve_exact(inputs.len())
            .map_err(|_| ConversionError::Range)?;
        for v in inputs {
            result.push(
                adjoints
                    .get(v.slot)
                    .and_then(Option::as_ref)
                    .cloned()
                    .unwrap_or(T::PAIR_ZERO),
            );
        }
        Ok(result)
    }
}

impl<T: PairScalar + DecimalArithmetic, #[cfg(has_allocator_api)] A: Allocator + Clone>
    allocated!(A, Tape, T)
{
    /// Record an exponential and its local derivative.
    ///
    /// # Errors
    ///
    /// Rejects invalid handles, an exhausted tape and scalar operation errors.
    pub fn exp(&mut self, x: &Variable) -> Result<Variable, ConversionError>
    where
        T: DecimalExp,
    {
        let y = self.value(x)?.try_exp()?;
        self.record(Node {
            value: y.clone(),
            parents: [Some((x.slot, y)), None],
        })
    }

    /// Record a natural logarithm on a positive input.
    ///
    /// # Errors
    ///
    /// Rejects nonpositive inputs, invalid handles, scalar errors or an exhausted tape.
    pub fn ln(&mut self, x: &Variable) -> Result<Variable, ConversionError>
    where
        T: DecimalExp,
    {
        let a = self.value(x)?;
        if a <= &T::PAIR_ZERO {
            return Err(ConversionError::Invalid);
        }
        let value = a.try_ln()?;
        let slope = T::PAIR_ONE.try_div(a)?;
        self.record(Node {
            value,
            parents: [Some((x.slot, slope)), None],
        })
    }

    /// Record the sine of an angle in radians.
    ///
    /// # Errors
    ///
    /// Rejects invalid handles, an exhausted tape and scalar operation errors.
    pub fn sin(&mut self, x: &Variable) -> Result<Variable, ConversionError>
    where
        T: DecimalTrig,
    {
        let (value, slope) = self.value(x)?.try_sin_cos()?;
        self.record(Node {
            value,
            parents: [Some((x.slot, slope)), None],
        })
    }

    /// Record the cosine of an angle in radians.
    ///
    /// # Errors
    ///
    /// Rejects invalid handles, an exhausted tape and scalar operation errors.
    pub fn cos(&mut self, x: &Variable) -> Result<Variable, ConversionError>
    where
        T: DecimalTrig,
    {
        let (sin, value) = self.value(x)?.try_sin_cos()?;
        self.record(Node {
            value,
            parents: [Some((x.slot, -sin)), None],
        })
    }
}

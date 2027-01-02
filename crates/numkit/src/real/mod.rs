//! Experimental real arithmetic with inclusive decimal or binary bounds.
//!
//! [`Real`] builds lazy expressions from integers, finite floats, rationals
//! and quadratic surds. [`Real::enclose`] computes bounds to a requested absolute
//! width. [`Real::bounds_with`] gives one pass at a chosen precision. Use
//! [`Real::evaluator`] to inspect or pause refinement.
//! [`interval_newton`] refines scalar root candidates using function and
//! derivative enclosures supplied by the caller.
//!
//! Choose [`BinaryReal`] for binary bits or [`DecimalReal`] for decimal digits.
//! Both use directed interval arithmetic and the same refinement algorithm.
//!
//! ```
//! use numkit::binary::{Context, Float};
//! use numkit::real::{Bounds, Real};
//!
//! let root = Real::<Float>::from(2).sqrt();
//! let bounds: Bounds<Float> = root.enclose(128)?;
//! let (lo, hi) = bounds.as_bounds();
//! assert!(lo * lo < Float::from(2) && hi * hi > Float::from(2));
//! let rounded = root.round_with(&Context::BINARY64)?;
//! assert_eq!(rounded, Float::from(core::f64::consts::SQRT_2));
//! # Ok::<(), numkit::real::RealError>(())
//! ```
//!
//! Enable `real` to use this module. It works without `std`.

use alloc::{rc::Rc, vec::Vec};
use core::{
    fmt,
    iter::{Product, Sum},
    ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Sub, SubAssign},
};

use crate::{
    ConversionError, Decimal, FloatContext, Interval, QuadraticSurd, Rational, Rounding, binary,
};

mod endpoint;
pub use endpoint::RealEndpoint;

#[cfg(feature = "real")]
pub mod global;

mod adaptive;
use adaptive::Limits;
#[cfg(all(test, feature = "solve"))]
pub(crate) use adaptive::Progress;
pub use adaptive::{Accuracy, Evaluator};
#[cfg(feature = "real")]
mod affine;
#[cfg(feature = "real")]
pub use affine::Affine;
#[cfg(feature = "real")]
mod complex_hyperbolic;
#[cfg(feature = "real")]
pub use complex_hyperbolic::ComplexBoxHyperbolic;
#[cfg(feature = "real")]
pub mod cubature;
mod decision;
#[cfg(feature = "real")]
mod densities;
mod facts;
#[cfg(feature = "real")]
mod hypergeometric;
mod logarithms;
use facts::Fact;
#[cfg(feature = "real")]
mod newton;
mod operation;
use operation::{BinaryOp, UnaryOp};
#[cfg(feature = "real")]
pub mod picard;
mod separation;
mod series;
mod shifted;
#[cfg(feature = "real")]
mod taylor;
#[cfg(feature = "real")]
pub mod trajectory;
mod workspace;

#[cfg(feature = "real")]
pub use newton::{NewtonOutcome, NewtonReport, NewtonStop, interval_newton};
#[cfg(feature = "real")]
pub use taylor::{
    TaylorIntegral, TaylorModel, TaylorStop,
    arcsine::{
        ArcsineIntegral, ArcsineStop, PowerLog, TanhSinhIntegral, TanhSinhStop,
        integrate_arcsine_tanh_sinh, integrate_power_log_tanh_sinh,
    },
    integrate_taylor,
};

/// Finite inclusive bounds in the chosen radix.
pub type Bounds<T = Decimal> = Interval<T>;

/// Lazy real with decimal enclosures and precision in decimal digits.
pub type DecimalReal = Real<Decimal>;

/// Lazy real with binary enclosures and precision in bits.
pub type BinaryReal = Real<binary::Float>;

/// A measurement with decimal endpoints.
#[cfg(feature = "real")]
pub type DecimalSet = RealSet<Decimal>;

/// A measurement with binary endpoints. Precision is in bits.
///
/// ```
/// use numkit::{Ball, Complex, binary::Float};
/// use numkit::real::{BinarySet, ComplexBoxFunctions, RealError};
///
/// let input = Ball::new(Float::ZERO, Float::from(0.25))?;
/// let x = BinarySet::from(input.clone());
/// let t = x.taylor(8, 80)?.ok_or(RealError::Domain)?;
/// assert!(t.exp()?.range()?.contains(Float::ONE));
///
/// let z = Complex::new(input, Ball::new(Float::ZERO, Float::ZERO)?);
/// assert!(z.exp_at(80)?.contains(&Complex::new(Float::ONE, Float::ZERO)));
/// # Ok::<(), RealError>(())
/// ```
#[cfg(feature = "real")]
pub type BinarySet = RealSet<binary::Float>;

#[cfg(feature = "real")]
mod isolation;
#[cfg(feature = "real")]
pub use isolation::{BallRefinementStop, BallRootIsolation, BallRootRefinement};

#[cfg(feature = "real")]
mod complex;
#[cfg(feature = "real")]
pub use complex::{ComplexBoxFunctions, ComplexBoxTangents};

#[cfg(feature = "real")]
mod ray;
#[cfg(feature = "real")]
pub use ray::{
    EndpointPower, ImproperIntegral, ImproperStop, RaySide, RayTail, integrate_endpoint,
    integrate_ray,
};

/// Evaluation failed to establish an enclosure or certify a decision.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RealError {
    /// The expression is provably outside the operation's domain.
    Domain,
    /// A narrower interval is required to certify the result.
    Unresolved,
    /// The expression exceeds an implementation limit.
    Limit,
    /// An endpoint operation failed.
    Arithmetic(ConversionError),
}

impl From<ConversionError> for RealError {
    fn from(e: ConversionError) -> Self {
        Self::Arithmetic(e)
    }
}

impl fmt::Display for RealError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(match self {
            Self::Domain => "outside the real domain",
            Self::Unresolved => "precision exhausted before the result could be enclosed",
            Self::Limit => "real expression or argument exceeds implementation limits",
            Self::Arithmetic(e) => return e.fmt(f),
        })
    }
}

impl core::error::Error for RealError {}

#[cfg(feature = "real")]
mod complex_inverse_sines;
#[cfg(feature = "real")]
pub use complex_inverse_sines::ComplexBoxInverseSines;

#[cfg(feature = "real")]
mod argument;
#[cfg(feature = "real")]
pub use argument::{ArgumentRange, ComplexBoxArgument};
#[cfg(feature = "real")]
mod complex_inverse_tangents;
#[cfg(feature = "real")]
pub use complex_inverse_tangents::ComplexBoxInverseTangents;
#[cfg(feature = "real")]
mod complex_log;
#[cfg(feature = "real")]
pub use complex_log::{ComplexBoxLog, LogRange};
#[cfg(feature = "real")]
mod complex_power;
#[cfg(feature = "real")]
pub use complex_power::{ComplexBoxPower, PowerRange};

/// A real-valued source that supplies closed, outward-rounded bounds.
pub trait ComputableReal<T: RealEndpoint = Decimal> {
    /// Return bounds with absolute width at most `radix^(-digits)`.
    ///
    /// # Errors
    ///
    /// Evaluation may fail at domain boundaries or exhaust its working precision.
    fn enclose(&self, digits: usize) -> Result<Bounds<T>, RealError>;
}

/// A lazy expression over exact inputs. Cloning shares subexpressions.
/// Each evaluation pass computes a shared node only once. Use
/// [Self::evaluator] to inspect and resume a calculation.
///
/// `Real<Decimal>` uses decimal digits and `Real<binary::Float>` uses bits.
/// When the type cannot be inferred, use [`DecimalReal`] or [`BinaryReal`]
/// to select the radix at construction.
///
/// # Termination
///
/// The evaluator checks domain conditions before applying known identities,
/// including shared-expression cancellation, squaring a square root, and
/// `exp(ln(x))` for positive `x`. Algebraic separation can prove equality
/// for expressions built from arithmetic and roots. It can also resolve
/// context rounding at algebraic boundaries. A separate exact test
/// recognizes cancellation among rational multiples of logs of positive
/// rationals.
///
/// Other equalities, exact rounding boundaries and domain conditions can
/// require unbounded refinement. This includes some expressions mixing
/// `exp`, `ln`, π and trigonometric functions. The termination proof for
/// Richardson's general zero test for elementary constants is conditional
/// on Schanuel's conjecture. This evaluator uses directed bounds and
/// selected exact rules. Refinement can exhaust memory or reach a
/// representation limit.
///
/// [Self::bounds_with] performs one pass at a chosen precision. Use
/// [Evaluator::step_with_budget] to advance in work slices and the
/// evaluator's `try_*` methods to inspect the current result.
///
/// ```
/// use numkit::real::DecimalReal;
/// let x = DecimalReal::from(2).sqrt();
/// assert_eq!(x.enclose(5)?.to_string(), "[1.41421, 1.41422]");
/// assert!(!x.enclose(100)?.is_singleton());
/// # Ok::<(), numkit::real::RealError>(())
/// ```
#[derive(Clone)]
#[must_use]
pub struct Real<T: RealEndpoint = Decimal> {
    /// The expression, shared by its clones.
    node: Rc<Node<T>>,
    /// Domain and sign facts known without evaluating this node.
    fact: Fact,
    /// Longest chain of operations below this node.
    depth: usize,
}

impl<T: RealEndpoint> fmt::Debug for Real<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Real")
            .field("depth", &self.depth)
            .finish_non_exhaustive()
    }
}

/// Encloses a function of one argument.
type Unary<T = Decimal> = fn(
    &Bounds<T>,
    &mut <T as RealEndpoint>::Context,
    &mut adaptive::Meter,
) -> Result<Bounds<T>, RealError>;

/// One step of an expression.
enum Node<T: RealEndpoint> {
    /// An exact rational number.
    Number(Rational),
    /// An exact decimal number.
    Exact(T),
    /// An exact quadratic surd.
    Surd(QuadraticSurd),
    /// The constant π.
    Pi,
    /// A function of one expression.
    Apply(UnaryOp, Real<T>),
    /// A function of two expressions.
    Combine(BinaryOp, Real<T>, Real<T>),
}

impl<T: RealEndpoint> From<i32> for Real<T> {
    fn from(x: i32) -> Self {
        Rational::from_integer(i128::from(x)).into()
    }
}

impl<T: RealEndpoint> From<Rational> for Real<T> {
    fn from(x: Rational) -> Self {
        Self::new(Node::Number(x), 0)
    }
}

impl<T: RealEndpoint> From<QuadraticSurd> for Real<T> {
    fn from(x: QuadraticSurd) -> Self {
        Self::new(Node::Surd(x), 0)
    }
}

impl TryFrom<binary::Float> for Real<Decimal> {
    type Error = ConversionError;
    fn try_from(x: binary::Float) -> Result<Self, ConversionError> {
        Self::try_from(x.to_decimal_exact()?)
    }
}

impl TryFrom<Decimal> for Real<binary::Float> {
    type Error = ConversionError;
    fn try_from(x: Decimal) -> Result<Self, ConversionError> {
        if x.is_zero() {
            return Self::from_exact(binary::Float::ZERO);
        }
        // Decimal inputs such as 0.1 must stay exact across refinement passes.
        Ok(Self::from(x.to_rational()?))
    }
}

// Detach uniquely owned children before their Rc drops. Shared subtrees
// stay intact until the last owner visits them. Pi is a childless
// placeholder in a node which can no longer be observed.
impl<T: RealEndpoint> Drop for Real<T> {
    fn drop(&mut self) {
        /// Queue the children of a uniquely owned node for iterative destruction.
        fn detach<T: RealEndpoint>(value: &mut Real<T>, pending: &mut Vec<Real<T>>) {
            value.depth = 0;
            if let Some(node) = Rc::get_mut(&mut value.node) {
                match core::mem::replace(node, Node::Pi) {
                    Node::Apply(_, a) => pending.push(a),
                    Node::Combine(_, a, b) => {
                        pending.push(a);
                        pending.push(b);
                    }
                    _ => {}
                }
            }
        }
        if self.depth != 0 {
            let mut pending = Vec::new();
            detach(self, &mut pending);
            while let Some(mut child) = pending.pop() {
                detach(&mut child, &mut pending);
            }
        }
    }
}

impl TryFrom<Decimal> for Real<Decimal> {
    type Error = ConversionError;
    fn try_from(x: Decimal) -> Result<Self, ConversionError> {
        Self::from_exact(x)
    }
}

impl TryFrom<binary::Float> for Real<binary::Float> {
    type Error = ConversionError;
    fn try_from(x: binary::Float) -> Result<Self, ConversionError> {
        Self::from_exact(x)
    }
}

impl<T: RealEndpoint> Real<T> {
    /// Retain a finite mathematical value. Both zero signs represent zero.
    ///
    /// # Errors
    ///
    /// Rejects infinities and NaNs.
    pub fn from_exact(x: T) -> Result<Self, ConversionError> {
        if !x.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        Ok(Self::new(
            Node::Exact(if x.is_zero() { T::ZERO } else { x }),
            0,
        ))
    }

    /// Wrap a node and record the depth of its expression.
    fn new(node: Node<T>, depth: usize) -> Self {
        Self {
            fact: node.fact(),
            node: Rc::new(node),
            depth,
        }
    }

    /// Recognize a literal multiplicative identity.
    fn is_one(&self) -> bool {
        matches!(self.node.as_ref(), Node::Number(x) if x == &Rational::ONE)
            || matches!(self.node.as_ref(), Node::Exact(x) if x == &T::ONE)
    }

    /// Shared nodes and equal leaves denote the same input. Comparing
    /// rounded bounds would conflate distinct values at low precision.
    fn same_input(&self, other: &Self) -> bool {
        Rc::ptr_eq(&self.node, &other.node)
            || match (self.node.as_ref(), other.node.as_ref()) {
                (Node::Number(a), Node::Number(b)) => a == b,
                (Node::Exact(a), Node::Exact(b)) => {
                    a == b && a.is_sign_negative() == b.is_sign_negative()
                }
                (Node::Surd(a), Node::Surd(b)) => a == b,
                (Node::Pi, Node::Pi) => true,
                _ => false,
            }
    }

    /// Apply `op` to this expression.
    fn unary(self, op: UnaryOp) -> Self {
        let depth = self.depth + 1;
        Self::new(Node::Apply(op, self), depth)
    }

    /// Apply `op` to two expressions.
    fn binary(self, rhs: Self, op: BinaryOp) -> Self {
        let depth = self.depth.max(rhs.depth) + 1;
        Self::new(Node::Combine(op, self, rhs), depth)
    }

    /// Build an expression for π. Each call to [`Self::enclose`] chooses
    /// the precision needed for that request.
    ///
    /// ```
    /// use numkit::real::{DecimalReal, RealError};
    ///
    /// let pi = DecimalReal::pi();
    /// assert_eq!(pi.enclose(3)?.to_string(), "[3.141, 3.142]");
    /// assert_eq!(pi.enclose(5)?.to_string(), "[3.14159, 3.14160]");
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn pi() -> Self {
        Self::new(Node::Pi, 0)
    }

    /// Build an expression for Euler's number by applying [`Self::exp`]
    /// to one. The exponential is evaluated when bounds are requested.
    ///
    /// ```
    /// use numkit::real::{DecimalReal, RealError};
    ///
    /// assert_eq!(DecimalReal::e().enclose(3)?.to_string(), "[2.718, 2.719]");
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn e() -> Self {
        Self::from(1).exp()
    }

    /// Build the nonnegative square root. Evaluation reports
    /// [`RealError::Domain`] when the upper bound is negative. If the
    /// bounds straddle zero, evaluation retries with more precision.
    ///
    /// ```
    /// use numkit::real::{DecimalReal, RealError};
    ///
    /// let invalid = DecimalReal::from(-1).sqrt();
    /// assert_eq!(invalid.enclose(4), Err(RealError::Domain));
    /// assert!(DecimalReal::from(9).sqrt().enclose(4)?.is_singleton());
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn sqrt(self) -> Self {
        self.unary(UnaryOp::Sqrt)
    }

    /// Build e raised to this expression. The input is evaluated and
    /// reduced when bounds are requested. The result must fit the endpoint range.
    ///
    /// ```
    /// use numkit::real::{DecimalReal, RealError};
    ///
    /// let discount = DecimalReal::from(-1).exp();
    /// assert_eq!(discount.enclose(3)?.to_string(), "[0.367, 0.368]");
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn exp(self) -> Self {
        if let Node::Apply(UnaryOp::Ln, x) = self.node.as_ref() {
            return x.clone().unary(UnaryOp::RequirePositive);
        }
        self.unary(UnaryOp::Exp)
    }

    /// Build the natural logarithm of a positive expression. Evaluation
    /// reports [`RealError::Domain`] for a provably nonpositive input.
    /// If the bounds still include both zero and positive values,
    /// the evaluator needs more information.
    ///
    /// ```
    /// use numkit::real::{DecimalReal, RealError};
    ///
    /// assert_eq!(DecimalReal::from(0).ln().enclose(3), Err(RealError::Domain));
    /// assert_eq!(DecimalReal::from(2).ln().enclose(3)?.to_string(), "[0.693, 0.694]");
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn ln(self) -> Self {
        if let Node::Apply(UnaryOp::Exp, x) = self.node.as_ref() {
            return x.clone();
        }
        self.unary(UnaryOp::Ln)
    }

    /// Integer power. Zero raised to zero or a negative power is undefined.
    pub fn powi(self, exponent: i32) -> Self {
        if exponent == 1 {
            return self;
        }
        if exponent == 0 && self.fact.nonzero() {
            return Self::from(1);
        }
        self.unary(UnaryOp::Powi(exponent))
    }

    /// Build the principal real nth root. Degree one returns the input and
    /// degree two uses [`Self::sqrt`]. Odd degrees allow negative arguments.
    /// A zero degree or a negative argument to an even root gives
    /// [`RealError::Domain`] during evaluation. Even roots whose inputs
    /// straddle zero may require further refinement.
    ///
    /// ```
    /// use numkit::{Decimal, real::DecimalReal};
    /// let x = DecimalReal::from(-32).nth_root(5);
    /// assert!(x.enclose(4)?.contains(Decimal::from(-2)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn nth_root(self, degree: u32) -> Self {
        match degree {
            1 => self,
            2 => self.sqrt(),
            _ => self.unary(UnaryOp::Root(degree)),
        }
    }

    /// Exact rational power, reduced before checking the domain.
    /// Negative arguments require an odd reduced denominator.
    pub fn pow_ratio(self, numerator: i32, denominator: u32) -> Self {
        use num_integer::Integer;
        if denominator == 0 {
            return self.nth_root(0);
        }
        let g = numerator.unsigned_abs().gcd(&denominator);
        let power = (i64::from(numerator) / i64::from(g)) as i32;
        self.nth_root(denominator / g).powi(power)
    }

    /// Raise a strictly positive real to a real power. Zero and negative
    /// bases are outside this operation's domain even for integral exponents.
    ///
    /// During evaluation, a reduced rational exponent can admit an exact
    /// rational root. The evaluator cancels exponents of nested positive
    /// powers and checks the stored integer factors and symbolic radix
    /// scales for perfect roots. Numerator powering uses directed squaring,
    /// one reduction per remaining bit.
    /// If [`Evaluator::step_with_budget`] interrupts the loop, the evaluator
    /// saves the next exponent bit, projected factor and outward accumulator
    /// for the next slice at the same precision.
    ///
    /// Exact probes can decline to expand a radix shift or product that
    /// would exceed the operand sizes and working precision. When no exact
    /// root is recovered, the evaluator can use a directed endpoint root
    /// or `exp(exponent * ln(self))`. Equality of general real expressions
    /// can remain undecided.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::DecimalReal;
    /// let x = DecimalReal::from(9).pow(DecimalReal::from(1) / DecimalReal::from(2));
    /// assert!(x.enclose(20)?.contains(Decimal::from(3)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn pow(self, exponent: Self) -> Self {
        self.binary(exponent, BinaryOp::Pow)
    }

    /// Logarithm of a positive real to a positive base other than one.
    /// The quotient of natural logarithms can require refinement near
    /// these boundaries.
    pub fn log(self, base: Self) -> Self {
        if self.same_input(&base) {
            // ln(x) must be defined and nonzero.
            return self.ln().powi(0);
        }
        self.binary(base, BinaryOp::Log)
    }

    /// Build the sine of an angle in radians. Using [`Self::pi`] in
    /// the angle lets the evaluator refine π along with the sine. For
    /// π and direct products or quotients of π by a nonzero rational
    /// leaf, exact multiples of π/2 use their quarter-turn values.
    /// Exact zeros round to +0. A single addition or subtraction of a
    /// recognized quarter turn and a small nonzero rational leaf can
    /// also use the quarter turn to reduce the argument.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{DecimalReal, RealError};
    ///
    /// let angle = DecimalReal::pi() / DecimalReal::from(6);
    /// assert!(angle.sin().enclose(8)?.contains(Decimal::new(5, 1)));
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn sin(self) -> Self {
        let op = self
            .node
            .quarter_turn()
            .map_or(UnaryOp::Sin, UnaryOp::SinQuarter);
        self.unary(op)
    }

    /// Build the cosine of an angle in radians. The same explicit
    /// quarter turns as for [Self::sin] give exact values.
    ///
    /// ```
    /// use numkit::real::{DecimalReal, RealError};
    ///
    /// let angle = DecimalReal::pi() / DecimalReal::from(2);
    /// assert!(angle.cos().enclose(8)?.contains_zero());
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn cos(self) -> Self {
        let op = self
            .node
            .quarter_turn()
            .map_or(UnaryOp::Cos, UnaryOp::CosQuarter);
        self.unary(op)
    }

    /// Tangent in radians. Evaluation refines until the
    /// cosine enclosure excludes zero. At the explicit quarter turns
    /// recognized by [Self::sin], poles give [RealError::Domain].
    /// Other possible poles can remain [unresolved](RealError::Unresolved).
    pub fn tan(self) -> Self {
        let op = self
            .node
            .quarter_turn()
            .map_or(UnaryOp::Tan, UnaryOp::TanQuarter);
        self.unary(op)
    }

    /// Principal arctangent in radians. Large inputs use a reciprocal.
    ///
    /// ```
    /// use numkit::real::DecimalReal;
    /// let angle = DecimalReal::from(1).atan();
    /// assert_eq!(angle.enclose(4)?.to_string(), "[0.7853, 0.7854]");
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn atan(self) -> Self {
        self.unary(UnaryOp::Atan)
    }

    /// Principal angle of the point `(x, self)` in radians. The origin
    /// has no angle. On the negative x axis an exact zero y selects +π.
    /// A point on this cut with undecided sign may remain unresolved.
    ///
    /// ```
    /// use numkit::real::DecimalReal;
    /// let angle = DecimalReal::from(1).atan2(DecimalReal::from(-1));
    /// assert_eq!(angle.enclose(4)?.to_string(), "[2.3561, 2.3562]");
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn atan2(self, x: Self) -> Self {
        self.binary(x, BinaryOp::Atan2)
    }

    /// Principal arcsine in radians, from −π/2 to π/2 inclusive.
    /// Evaluation must establish that the input lies in [−1, 1].
    /// An enclosure crossing a boundary may remain unresolved.
    pub fn asin(self) -> Self {
        self.unary(UnaryOp::Asin)
    }

    /// Principal arccosine in radians, from 0 to π inclusive.
    /// The domain and boundary behavior are the same as for [Self::asin].
    pub fn acos(self) -> Self {
        self.unary(UnaryOp::Acos)
    }

    /// Hyperbolic sine.
    pub fn sinh(self) -> Self {
        self.unary(UnaryOp::Sinh)
    }

    /// Hyperbolic cosine.
    pub fn cosh(self) -> Self {
        self.unary(UnaryOp::Cosh)
    }

    /// Hyperbolic tangent, enclosed within [−1, 1]. At finite precision
    /// p, arguments at least 2p or at most −2p need no reduction.
    pub fn tanh(self) -> Self {
        self.unary(UnaryOp::Tanh)
    }

    /// Enclose the result between two inclusive bounds at most
    /// `radix^(-digits)` apart. This is an absolute width. Both endpoints
    /// may carry extra places if rounding outward to the requested grid
    /// would make the interval too wide.
    ///
    /// For [`BinaryReal`], `enclose(n)` guarantees width at most `2^(-n)`.
    /// For [`DecimalReal`] the width is at most `10^(-n)`. An undecided
    /// domain condition can require unbounded refinement.
    ///
    /// # Errors
    ///
    /// Domain, arithmetic and representation errors propagate.
    ///
    /// # Examples
    ///
    /// ```
    /// use numkit::real::{DecimalReal, RealError};
    ///
    /// let root = DecimalReal::from(2).sqrt();
    /// let diagonal = root.clone() + root;
    /// assert_eq!(diagonal.enclose(3)?.to_string(), "[2.828, 2.829]");
    /// assert_eq!(DecimalReal::from(-1).sqrt().enclose(3), Err(RealError::Domain));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// Squaring a lazy square root of a known nonnegative value can
    /// give an exact result through a domain-checked identity.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{DecimalReal, RealError};
    ///
    /// let root = DecimalReal::from(2).sqrt();
    /// let square = root.clone() * root;
    /// let bounds = square.enclose(3)?;
    /// assert!(bounds.is_singleton());
    /// assert!(bounds.contains(Decimal::from(2)));
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn enclose(&self, digits: usize) -> Result<Bounds<T>, RealError> {
        let scale = i64::try_from(digits).map_err(|_| RealError::Limit)?;
        if digits > T::MAX_WORK {
            return Err(RealError::Limit);
        }
        let tolerance = T::unit(scale)?;
        let mut eval = self.evaluator();
        let mut cx = T::Context::new(digits.saturating_add(16).min(T::MAX_WORK))
            .map_err(|_| RealError::Limit)?;
        eval.refine_with(&cx)?;
        let bounds = loop {
            if let Some(b) = eval.bounds()
                && (b.is_singleton() || b.width_with(&mut cx)? <= tolerance)
            {
                break b.clone();
            }
            eval.step()?;
        };
        let precision = eval.progress().precision;
        if bounds.is_singleton() {
            return Ok(bounds);
        }
        // Grid formatting is optional. Keep the finer interval if the
        // expression straddles a grid point or the grid does not fit.
        let mut cx = T::Context::new(precision).map_err(|_| RealError::Limit)?;
        let (lo, hi) = bounds.as_bounds();
        let floor = cx.with_rounding(Rounding::Floor).quantize(lo, scale);
        let ceil = cx.with_rounding(Rounding::Ceiling).quantize(hi, scale);
        if let Ok(grid) = Bounds::new(floor, ceil)
            && grid.width_with(&mut cx)? <= tolerance
        {
            return Ok(grid);
        }
        Ok(bounds)
    }
}

impl<T: RealEndpoint> ComputableReal<T> for Real<T> {
    fn enclose(&self, digits: usize) -> Result<Bounds<T>, RealError> {
        self.enclose(digits)
    }
}

impl<T: RealEndpoint> Add for Real<T> {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        if self.fact == Fact::Zero {
            return rhs;
        }
        if rhs.fact == Fact::Zero {
            return self;
        }
        self.binary(rhs, BinaryOp::Add)
    }
}

impl<T: RealEndpoint> Sub for Real<T> {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        if self.same_input(&rhs) {
            if self.fact.defined() {
                return Self::from(0);
            }
            return self.unary(UnaryOp::Cancel);
        }
        self.binary(rhs, BinaryOp::Sub)
    }
}

impl<T: RealEndpoint> Mul for Real<T> {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        if let (Node::Apply(UnaryOp::Sqrt, a), Node::Apply(UnaryOp::Sqrt, b)) =
            (self.node.as_ref(), rhs.node.as_ref())
            && a.same_input(b)
        {
            return a.clone().unary(UnaryOp::SquaredRoot);
        }
        if self.is_one() {
            return rhs;
        }
        if rhs.is_one() {
            return self;
        }
        if (self.fact == Fact::Zero && rhs.fact.defined())
            || (rhs.fact == Fact::Zero && self.fact.defined())
        {
            return Self::from(0);
        }
        self.binary(rhs, BinaryOp::Mul)
    }
}

/// Enclose a/b.
fn quotient<T: RealEndpoint>(
    a: &Bounds<T>,
    b: &Bounds<T>,
    cx: &mut T::Context,
) -> Result<Bounds<T>, RealError> {
    if b.contains_zero() {
        return Err(if b.is_singleton() {
            RealError::Domain
        } else {
            RealError::Unresolved
        });
    }
    Ok(a.div_with(b, cx)?)
}

impl<T: RealEndpoint> Div for Real<T> {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        if rhs.is_one() {
            return self;
        }
        if self.same_input(&rhs) {
            // Raising to zero checks the same nonzero domain as x/x.
            return self.powi(0);
        }
        if self.fact == Fact::Zero && rhs.fact.nonzero() {
            return Self::from(0);
        }
        self.binary(rhs, BinaryOp::Div)
    }
}

impl<T: RealEndpoint> Neg for Real<T> {
    type Output = Self;
    fn neg(self) -> Self {
        if let Node::Apply(UnaryOp::Neg, x) = self.node.as_ref() {
            return x.clone();
        }
        self.unary(UnaryOp::Neg)
    }
}

impl<T: RealEndpoint> Neg for &Real<T> {
    type Output = Real<T>;
    fn neg(self) -> Real<T> {
        -self.clone()
    }
}

/// Borrowed operands share their expressions.
macro_rules! forward {
    ($trait:ident, $name:ident, $assign:ident, $method:ident) => {
        impl<T: RealEndpoint> $trait<&Self> for Real<T> {
            type Output = Self;
            fn $name(self, rhs: &Self) -> Self {
                self.$name(rhs.clone())
            }
        }

        impl<T: RealEndpoint> $trait<Real<T>> for &Real<T> {
            type Output = Real<T>;
            fn $name(self, rhs: Real<T>) -> Real<T> {
                self.clone().$name(rhs)
            }
        }

        impl<T: RealEndpoint> $trait for &Real<T> {
            type Output = Real<T>;
            fn $name(self, rhs: Self) -> Real<T> {
                self.clone().$name(rhs.clone())
            }
        }

        impl<T: RealEndpoint> $assign for Real<T> {
            fn $method(&mut self, rhs: Self) {
                *self = self.clone().$name(rhs);
            }
        }

        impl<T: RealEndpoint> $assign<&Self> for Real<T> {
            fn $method(&mut self, rhs: &Self) {
                *self = self.clone().$name(rhs.clone());
            }
        }
    };
}
forward!(Add, add, AddAssign, add_assign);
forward!(Sub, sub, SubAssign, sub_assign);
forward!(Mul, mul, MulAssign, mul_assign);
forward!(Div, div, DivAssign, div_assign);

/// Combine neighbors in rounds. The depth grows with the logarithm of the
/// number of terms.
fn balanced<T: RealEndpoint>(
    terms: impl Iterator<Item = Real<T>>,
    op: fn(Real<T>, Real<T>) -> Real<T>,
) -> Option<Real<T>> {
    let mut terms: Vec<_> = terms.collect();
    while terms.len() > 1 {
        let mut rest = terms.into_iter();
        let mut next = Vec::with_capacity(rest.len().div_ceil(2));
        while let Some(a) = rest.next() {
            next.push(match rest.next() {
                Some(b) => op(a, b),
                None => a,
            });
        }
        terms = next;
    }
    terms.pop()
}

impl<T: RealEndpoint> Sum for Real<T> {
    fn sum<I: Iterator<Item = Self>>(iter: I) -> Self {
        balanced(iter, Add::add).unwrap_or_else(|| Self::from(0))
    }
}

impl<'a, T: RealEndpoint> Sum<&'a Self> for Real<T> {
    fn sum<I: Iterator<Item = &'a Self>>(iter: I) -> Self {
        iter.cloned().sum()
    }
}

impl<T: RealEndpoint> Product for Real<T> {
    fn product<I: Iterator<Item = Self>>(iter: I) -> Self {
        balanced(iter, Mul::mul).unwrap_or_else(|| Self::from(1))
    }
}

impl<'a, T: RealEndpoint> Product<&'a Self> for Real<T> {
    fn product<I: Iterator<Item = &'a Self>>(iter: I) -> Self {
        iter.cloned().product()
    }
}

#[cfg(feature = "real")]
mod complex_polynomial;
mod erf;
mod inverse_hyperbolic;
#[cfg(feature = "real")]
mod polynomial;
#[cfg(feature = "real")]
mod sets;
#[cfg(feature = "real")]
pub use complex_polynomial::{ComplexBallPolynomial, TruncatedComplexPolynomial};
#[cfg(feature = "real")]
pub use polynomial::{BallPolynomial, TruncatedPolynomial, TruncatedProduct};
#[cfg(feature = "real")]
pub use sets::{ComplexSetImage, PartialRange, RealSet, SetImage};

#[cfg(feature = "real")]
mod disk_cover;
#[cfg(feature = "real")]
pub use disk_cover::{DiskCover, RootClusters};

#[cfg(feature = "real")]
pub mod krawczyk;

#[cfg(feature = "real")]
pub use complex_polynomial::{DiskRefinement, DiskRefinementStop};

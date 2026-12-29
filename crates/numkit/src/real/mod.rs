//! Experimental real arithmetic with inclusive decimal or binary bounds.
//!
//! [`Real`] builds lazy expressions from integers, finite floats, rationals
//! and quadratic surds. [`Real::enclose`] computes bounds to a requested absolute
//! width. [`Real::enclose_with_limit`] also limits the working precision.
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
//! let rounded = root.round_with(&Context::BINARY64, 128)?;
//! assert_eq!(rounded.value, Float::from(core::f64::consts::SQRT_2));
//! # Ok::<(), numkit::real::RealError>(())
//! ```
//!
//! This module requires `alloc` and works without `std`.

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

pub mod global;

mod adaptive;
pub use adaptive::{
    Accuracy, Evaluation, Limits, ReductionEvaluation, ReductionLimits, Stop, Work,
};
mod affine;
pub use affine::Affine;
mod complex_hyperbolic;
pub use complex_hyperbolic::ComplexBoxHyperbolic;
pub mod cubature;
mod decision;
mod densities;
mod hypergeometric;
mod newton;
pub mod picard;
mod series;
mod shifted;
mod taylor;
pub mod trajectory;
pub use decision::{Certified, Decision};
pub use newton::{NewtonOutcome, NewtonReport, NewtonStop, interval_newton};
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
pub type BinarySet = RealSet<binary::Float>;

mod isolation;
pub use isolation::{BallRefinementStop, BallRootIsolation, BallRootRefinement};

mod complex;
pub use complex::{ComplexBoxFunctions, ComplexBoxTangents};

mod ray;
pub use ray::{
    EndpointPower, ImproperIntegral, ImproperStop, RaySide, RayTail, integrate_endpoint,
    integrate_ray,
};

/// Evaluation failed to establish an enclosure.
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

mod complex_inverse_sines;
pub use complex_inverse_sines::ComplexBoxInverseSines;

mod argument;
pub use argument::{ArgumentRange, ComplexBoxArgument};
mod complex_inverse_tangents;
pub use complex_inverse_tangents::ComplexBoxInverseTangents;
mod complex_log;
pub use complex_log::{ComplexBoxLog, LogRange};
mod complex_power;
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
/// [Limits::max_nodes] to bound evaluation of deep expressions.
///
/// `Real<Decimal>` uses decimal digits and `Real<binary::Float>` uses bits.
/// When the type cannot be inferred, use [`DecimalReal`] or [`BinaryReal`]
/// to select the radix at construction.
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
/// Encloses a function of two arguments.
type Binary<T> = fn(
    &Bounds<T>,
    &Bounds<T>,
    &mut <T as RealEndpoint>::Context,
    &mut adaptive::Meter,
) -> Result<Bounds<T>, RealError>;

/// Unary operations recognized by the expression builder or evaluator.
enum UnaryOp<T: RealEndpoint> {
    /// Nonnegative square root.
    Sqrt,
    /// Natural exponential.
    Exp,
    /// Natural logarithm.
    Ln,
    /// Identity on the strictly positive reals.
    ExpLn,
    /// A kernel without an identity rule.
    Other(Unary<T>),
}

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
    /// A product that can recognize a pair of square roots.
    Product(Real<T>, Real<T>),
    /// A function of one expression.
    Apply(UnaryOp<T>, Real<T>),
    /// A function of two expressions.
    Combine(Binary<T>, Real<T>, Real<T>),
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
            return Self::from_exact(if x.is_sign_negative() {
                -binary::Float::ZERO
            } else {
                binary::Float::ZERO
            });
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
                    Node::Combine(_, a, b) | Node::Product(a, b) => {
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
    /// Retain a finite endpoint exactly, including the sign of zero.
    ///
    /// # Errors
    ///
    /// Rejects infinities and NaNs.
    pub fn from_exact(x: T) -> Result<Self, ConversionError> {
        if !x.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        Ok(Self::new(Node::Exact(x), 0))
    }

    /// Wrap a node and record the depth of its expression.
    fn new(node: Node<T>, depth: usize) -> Self {
        Self {
            node: Rc::new(node),
            depth,
        }
    }

    /// Apply `op` to this expression.
    fn unary(self, op: Unary<T>) -> Self {
        self.apply(UnaryOp::Other(op))
    }

    /// Add one named operation to the expression.
    fn apply(self, op: UnaryOp<T>) -> Self {
        let depth = self.depth + 1;
        Self::new(Node::Apply(op, self), depth)
    }

    /// Count a binary operation above the deeper operand.
    fn binary_depth(&self, rhs: &Self) -> usize {
        self.depth.max(rhs.depth) + 1
    }

    /// Apply `op` to two expressions.
    fn binary(self, rhs: Self, op: Binary<T>) -> Self {
        let depth = self.binary_depth(&rhs);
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
        self.apply(UnaryOp::Sqrt)
    }

    /// Build e raised to this expression. The input is evaluated and
    /// reduced when bounds are requested. Very large arguments can
    /// exceed the reduction limit and return [`RealError::Limit`].
    ///
    /// For `x.ln().exp()`, evaluation first proves that x is positive.
    /// The identity adds one node above x and uses no series terms
    /// or reduction steps of its own.
    ///
    /// ```
    /// use numkit::real::{DecimalReal, RealError};
    ///
    /// let discount = DecimalReal::from(-1).exp();
    /// assert_eq!(discount.enclose(3)?.to_string(), "[0.367, 0.368]");
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn exp(self) -> Self {
        if let Node::Apply(UnaryOp::Ln, x) = &*self.node {
            // Retain x and its domain check. Other uses of this logarithm
            // keep the original node and compute its value independently.
            return x.clone().apply(UnaryOp::ExpLn);
        }
        self.apply(UnaryOp::Exp)
    }

    /// Build the natural logarithm of a positive expression. Evaluation
    /// reports [`RealError::Domain`] for a provably nonpositive input.
    /// If the bounds still include both zero and positive values at
    /// the precision limit, it reports [`RealError::Unresolved`].
    ///
    /// ```
    /// use numkit::real::{DecimalReal, RealError};
    ///
    /// assert_eq!(DecimalReal::from(0).ln().enclose(3), Err(RealError::Domain));
    /// assert_eq!(DecimalReal::from(2).ln().enclose(3)?.to_string(), "[0.693, 0.694]");
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn ln(self) -> Self {
        self.apply(UnaryOp::Ln)
    }

    /// Raise a strictly positive real to a real power by evaluating
    /// `exp(exponent * ln(self))`. Both operands share the evaluation
    /// budget. Zero and negative bases are outside this operation's
    /// domain even for integral exponents.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::DecimalReal;
    /// let x = DecimalReal::from(9).pow(DecimalReal::from(1) / DecimalReal::from(2));
    /// assert!(x.enclose(20)?.contains(Decimal::from(3)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn pow(self, exponent: Self) -> Self {
        (self.ln() * exponent).exp()
    }

    /// Logarithm of a positive real to a positive base other than one.
    /// The quotient of natural logarithms can require refinement near
    /// these boundaries.
    pub fn log(self, base: Self) -> Self {
        self.ln() / base.ln()
    }

    /// Build the sine of an angle in radians. Using [`Self::pi`] in
    /// the angle lets the evaluator refine π along with the sine.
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
        self.unary(series::sin)
    }

    /// Build the cosine of an angle in radians. Even when the exact
    /// answer is zero, the computed interval can have positive width.
    ///
    /// ```
    /// use numkit::real::{DecimalReal, RealError};
    ///
    /// let angle = DecimalReal::pi() / DecimalReal::from(2);
    /// assert!(angle.cos().enclose(8)?.contains_zero());
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn cos(self) -> Self {
        self.unary(series::cos)
    }

    /// Tangent in radians, with up to 32 halvings by default to reduce
    /// the magnitude to at most one half. Evaluation refines until the
    /// cosine enclosure excludes zero. A possible pole can remain
    /// [unresolved](RealError::Unresolved) at every precision, including
    /// for a computed π/2.
    pub fn tan(self) -> Self {
        self.unary(series::tan)
    }

    /// Principal arctangent in radians. Large inputs use a reciprocal,
    /// so the forward trigonometric reduction limit does not apply.
    ///
    /// ```
    /// use numkit::real::DecimalReal;
    /// let angle = DecimalReal::from(1).atan();
    /// assert_eq!(angle.enclose(4)?.to_string(), "[0.7853, 0.7854]");
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn atan(self) -> Self {
        self.unary(|x, cx, meter| series::Inverse::Atan.enclose(x, cx, meter))
    }

    /// Principal angle of the point `(x, self)` in radians. The origin
    /// has no angle. At negative x the sign of a zero y selects ±π.
    /// A point on this cut with undecided sign may remain unresolved.
    ///
    /// ```
    /// use numkit::real::DecimalReal;
    /// let angle = DecimalReal::from(1).atan2(DecimalReal::from(-1));
    /// assert_eq!(angle.enclose(4)?.to_string(), "[2.3561, 2.3562]");
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    pub fn atan2(self, x: Self) -> Self {
        self.binary(x, |y, x, cx, meter| {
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
        })
    }

    /// Principal arcsine in radians, from −π/2 to π/2 inclusive.
    /// Evaluation must establish that the input lies in [−1, 1].
    /// An enclosure crossing a boundary may remain unresolved.
    pub fn asin(self) -> Self {
        self.unary(|x, cx, meter| series::Inverse::Asin.enclose(x, cx, meter))
    }

    /// Principal arccosine in radians, from 0 to π inclusive.
    /// The domain and boundary behavior are the same as for [Self::asin].
    pub fn acos(self) -> Self {
        self.unary(|x, cx, meter| series::Inverse::Acos.enclose(x, cx, meter))
    }

    /// Hyperbolic sine. Like [Self::exp], evaluation allows 32 halvings
    /// by default to reduce the magnitude to at most one half.
    pub fn sinh(self) -> Self {
        self.unary(series::sinh)
    }

    /// Hyperbolic cosine with the reduction limit of [Self::sinh].
    pub fn cosh(self) -> Self {
        self.unary(series::cosh)
    }

    /// Hyperbolic tangent, enclosed within [−1, 1]. At finite precision
    /// p, arguments entirely above 2p or below −2p need no reduction.
    /// Otherwise the reduction limit of [Self::sinh] applies.
    pub fn tanh(self) -> Self {
        self.unary(series::tanh)
    }

    /// Enclose the result between two inclusive bounds at most
    /// `radix^(-digits)` apart. This is an absolute width. Both endpoints
    /// may carry extra places if rounding outward to the requested grid
    /// would make the interval too wide.
    ///
    /// For [`BinaryReal`], `enclose(n)` guarantees width at most `2^(-n)`.
    /// For [`DecimalReal`] the width is at most `10^(-n)`. The default budget
    /// is 4096 bits or decimal digits. For a different budget use [`Self::enclose_with_limit`].
    ///
    /// # Errors
    ///
    /// See [Self::enclose_with_limit].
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
    /// Two square roots of a shared expression reuse the original
    /// bounds after checking the square root domain. Independently
    /// built radicands can still give a product that straddles 2.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{DecimalReal, RealError};
    ///
    /// let root = DecimalReal::from(2).sqrt();
    /// let square = root.clone() * root;
    /// let bounds = square.enclose(3)?;
    /// assert!(bounds.is_singleton() && bounds.contains(Decimal::from(2)));
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn enclose(&self, digits: usize) -> Result<Bounds<T>, RealError> {
        self.enclose_with_limit(digits, 4096)
    }

    /// Enclose the result to the same absolute width as [`Self::enclose`],
    /// doubling the working precision as needed up to `limit` significant
    /// digits. Cancellation can require many more working digits than
    /// the requested number of fractional places. Use a trusted limit in
    /// the selected context’s precision range. Memory and runtime grow with precision.
    ///
    /// # Errors
    ///
    /// Returns [RealError::Domain] for proven domain errors and
    /// [RealError::Unresolved] if the last enclosure is too wide or a domain
    /// decision is inconclusive. Invalid precision or resource limits and
    /// underlying arithmetic errors are also reported.
    ///
    /// ```
    /// use numkit::real::{DecimalReal, RealError};
    ///
    /// let large = DecimalReal::from(100_000_000);
    /// let gap = (large.clone() + DecimalReal::from(1)) - large;
    /// assert_eq!(gap.enclose_with_limit(2, 5), Err(RealError::Unresolved));
    /// assert!(gap.enclose_with_limit(2, 20)?.is_singleton());
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn enclose_with_limit(&self, digits: usize, limit: usize) -> Result<Bounds<T>, RealError> {
        let scale = i64::try_from(digits).map_err(|_| RealError::Limit)?;
        if digits > limit || T::Context::new(limit).is_err() {
            return Err(RealError::Limit);
        }
        let tolerance = T::unit(scale)?;
        let mut limits = Limits::new(limit);
        limits.initial_precision = digits.saturating_add(16).min(limit);
        // A power of the radix is representable even at one digit. Comparing
        // an upward-rounded width against it needs no extra guard digits.
        let mut test = T::Context::new(limits.initial_precision).map_err(|_| RealError::Limit)?;
        let report = self.node.refine(limits, |bounds| {
            Ok(bounds.is_singleton() || bounds.width_with(&mut test)? <= tolerance)
        });
        let precision = report.precision;
        let bounds = report.result()?;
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
        self.binary(rhs, |a, b, cx, _| Ok(a.add_with(b, cx)?))
    }
}

/// Enclose a − b.
fn subtract<T: RealEndpoint>(
    a: &Bounds<T>,
    b: &Bounds<T>,
    cx: &mut T::Context,
    _: &mut adaptive::Meter,
) -> Result<Bounds<T>, RealError> {
    // The evaluator borrows both operands from its live node cache after
    // checking their domains. Distinct entries have distinct addresses
    // because Bounds is nonzero-sized. Equal bounds alone prove nothing.
    // Keep the usual quantum and zero signs for singleton operands.
    if core::ptr::eq(a, b) && !a.is_singleton() {
        return Ok(Bounds::new(-T::ZERO, T::ZERO)?);
    }
    Ok(a.sub_with(b, cx)?)
}

impl<T: RealEndpoint> Sub for Real<T> {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        self.binary(rhs, subtract)
    }
}

impl<T: RealEndpoint> Mul for Real<T> {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        let depth = self.binary_depth(&rhs);
        Self::new(Node::Product(self, rhs), depth)
    }
}

/// Enclose a/b.
fn quotient<T: RealEndpoint>(
    a: &Bounds<T>,
    b: &Bounds<T>,
    cx: &mut T::Context,
    _: &mut adaptive::Meter,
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
        self.binary(rhs, quotient)
    }
}

impl<T: RealEndpoint> Neg for Real<T> {
    type Output = Self;
    fn neg(self) -> Self {
        self.unary(|x, _, _| Ok(x.clone().try_neg()?))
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

mod complex_polynomial;
mod erf;
mod inverse_hyperbolic;
mod polynomial;
mod sets;
pub use complex_polynomial::{ComplexBallPolynomial, TruncatedComplexPolynomial};
pub use polynomial::{BallPolynomial, TruncatedPolynomial, TruncatedProduct};
pub use sets::{ComplexSetImage, PartialRange, RealSet, SetImage};

mod disk_cover;
pub use disk_cover::{DiskCover, RootClusters};

pub mod krawczyk;

pub use complex_polynomial::{DiskRefinement, DiskRefinementStop};

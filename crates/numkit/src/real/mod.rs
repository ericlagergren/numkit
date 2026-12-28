//! Real arithmetic with inclusive decimal bounds.
//!
//! [`Real`] builds lazy expressions from integers, decimals, rationals and
//! quadratic surds. [`Real::enclose`] computes bounds to a requested absolute
//! width. [`Real::enclose_with_limit`] also limits the working precision.
//! [`interval_newton`] refines scalar root candidates using function and
//! derivative enclosures supplied by the caller.
//!
//! This module requires `alloc` and works without `std`.

use alloc::{rc::Rc, vec::Vec};
use core::{
    fmt,
    iter::{Product, Sum},
    ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Neg, Sub, SubAssign},
};

use crate::{Context, ConversionError, Decimal, Interval, QuadraticSurd, Rational, Rounding};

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

/// Finite inclusive decimal bounds.
pub type Bounds = Interval<Decimal>;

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
    /// A decimal operation failed.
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
pub trait ComputableReal {
    /// Return bounds with absolute width at most `10^(-digits)`.
    ///
    /// # Errors
    ///
    /// Evaluation may fail at domain boundaries or exhaust its working precision.
    fn enclose(&self, digits: usize) -> Result<Bounds, RealError>;
}

/// A lazy expression over exact inputs. Cloning shares subexpressions.
/// Each evaluation pass computes a shared node only once. Use
/// [Limits::max_nodes] to bound evaluation of deep expressions.
///
/// ```
/// use numkit::real::Real;
/// let x = Real::from(2).sqrt();
/// assert_eq!(x.enclose(5)?.to_string(), "[1.41421, 1.41422]");
/// assert!(!x.enclose(100)?.is_singleton());
/// # Ok::<(), numkit::real::RealError>(())
/// ```
#[derive(Clone)]
#[must_use]
pub struct Real {
    /// The expression, shared by its clones.
    node: Rc<Node>,
    /// Longest chain of operations below this node.
    depth: usize,
}

impl fmt::Debug for Real {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Real")
            .field("depth", &self.depth)
            .finish_non_exhaustive()
    }
}

/// Encloses a function of one argument.
type Unary = fn(&Bounds, &mut Context, &mut adaptive::Meter) -> Result<Bounds, RealError>;
/// Encloses a function of two arguments.
type Binary = fn(&Bounds, &Bounds, &mut Context, &mut adaptive::Meter) -> Result<Bounds, RealError>;

/// One step of an expression.
enum Node {
    /// An exact rational number.
    Number(Rational),
    /// An exact decimal number.
    Exact(Decimal),
    /// An exact quadratic surd.
    Surd(QuadraticSurd),
    /// The constant π.
    Pi,
    /// A function of one expression.
    Apply(Unary, Real),
    /// A function of two expressions.
    Combine(Binary, Real, Real),
}

impl From<i32> for Real {
    fn from(x: i32) -> Self {
        Rational::from_integer(i128::from(x)).into()
    }
}

impl From<Rational> for Real {
    fn from(x: Rational) -> Self {
        Self::new(Node::Number(x), 0)
    }
}

impl From<QuadraticSurd> for Real {
    fn from(x: QuadraticSurd) -> Self {
        Self::new(Node::Surd(x), 0)
    }
}

impl TryFrom<Decimal> for Real {
    type Error = ConversionError;
    fn try_from(x: Decimal) -> Result<Self, ConversionError> {
        if x.is_finite() {
            Ok(Self::new(Node::Exact(x), 0))
        } else {
            Err(ConversionError::NonFinite)
        }
    }
}

// Detach uniquely owned children before their Rc drops. Shared subtrees
// stay intact until the last owner visits them. Pi is a childless
// placeholder in a node which can no longer be observed.
impl Drop for Real {
    fn drop(&mut self) {
        /// Queue the children of a uniquely owned node for iterative destruction.
        fn detach(value: &mut Real, pending: &mut Vec<Real>) {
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

impl Real {
    /// Wrap a node and record the depth of its expression.
    fn new(node: Node, depth: usize) -> Self {
        Self {
            node: Rc::new(node),
            depth,
        }
    }

    /// Apply `op` to this expression.
    fn unary(self, op: Unary) -> Self {
        let depth = self.depth + 1;
        Self::new(Node::Apply(op, self), depth)
    }

    /// Apply `op` to two expressions.
    fn binary(self, rhs: Self, op: Binary) -> Self {
        let depth = self.depth.max(rhs.depth) + 1;
        Self::new(Node::Combine(op, self, rhs), depth)
    }

    /// Build an expression for π. Each call to [`Self::enclose`] chooses
    /// the precision needed for that request.
    ///
    /// ```
    /// use numkit::real::{Real, RealError};
    ///
    /// let pi = Real::pi();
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
    /// use numkit::real::{Real, RealError};
    ///
    /// assert_eq!(Real::e().enclose(3)?.to_string(), "[2.718, 2.719]");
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
    /// use numkit::real::{Real, RealError};
    ///
    /// let invalid = Real::from(-1).sqrt();
    /// assert_eq!(invalid.enclose(4), Err(RealError::Domain));
    /// assert!(Real::from(9).sqrt().enclose(4)?.is_singleton());
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn sqrt(self) -> Self {
        self.unary(|x, cx, _| {
            let (lo, hi) = x.as_bounds();
            if hi < &Decimal::ZERO {
                return Err(RealError::Domain);
            }
            if lo < &Decimal::ZERO {
                return Err(RealError::Unresolved);
            }
            Ok(x.sqrt_with(cx)?)
        })
    }

    /// Build e raised to this expression. The input is evaluated and
    /// reduced when bounds are requested. Very large arguments can
    /// exceed the reduction limit and return [`RealError::Limit`].
    ///
    /// ```
    /// use numkit::real::{Real, RealError};
    ///
    /// let discount = Real::from(-1).exp();
    /// assert_eq!(discount.enclose(3)?.to_string(), "[0.367, 0.368]");
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn exp(self) -> Self {
        self.unary(series::exp)
    }

    /// Build the natural logarithm of a positive expression. Evaluation
    /// reports [`RealError::Domain`] for a provably nonpositive input.
    /// If the bounds still include both zero and positive values at
    /// the precision limit, it reports [`RealError::Unresolved`].
    ///
    /// ```
    /// use numkit::real::{Real, RealError};
    ///
    /// assert_eq!(Real::from(0).ln().enclose(3), Err(RealError::Domain));
    /// assert_eq!(Real::from(2).ln().enclose(3)?.to_string(), "[0.693, 0.694]");
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn ln(self) -> Self {
        self.unary(series::ln)
    }

    /// Raise a strictly positive real to a real power by evaluating
    /// `exp(exponent * ln(self))`. Both operands share the evaluation
    /// budget. Zero and negative bases are outside this operation's
    /// domain even for integral exponents.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::Real;
    /// let x = Real::from(9).pow(Real::from(1) / Real::from(2));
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
    /// use numkit::real::{Real, RealError};
    ///
    /// let angle = Real::pi() / Real::from(6);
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
    /// use numkit::real::{Real, RealError};
    ///
    /// let angle = Real::pi() / Real::from(2);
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
    /// use numkit::real::Real;
    /// let angle = Real::from(1).atan();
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
    /// use numkit::real::Real;
    /// let angle = Real::from(1).atan2(Real::from(-1));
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
            if x.as_bounds().0 < &Decimal::ZERO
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

    /// Hyperbolic tangent with the reduction limit of [Self::sinh].
    /// The enclosure stays within the closed interval from −1 to 1.
    pub fn tanh(self) -> Self {
        self.unary(series::tanh)
    }

    /// Enclose the result between two inclusive decimal bounds at most
    /// `10^(-digits)` apart. This is an absolute width. Both endpoints
    /// may carry extra places if rounding outward to the requested grid
    /// would make the interval too wide.
    ///
    /// Uses up to 4096 significant digits of working precision. For a
    /// different budget use [`Self::enclose_with_limit`].
    ///
    /// # Errors
    ///
    /// See [Self::enclose_with_limit].
    ///
    /// # Examples
    ///
    /// ```
    /// use numkit::real::{Real, RealError};
    ///
    /// let root = Real::from(2).sqrt();
    /// let diagonal = root.clone() + root;
    /// assert_eq!(diagonal.enclose(3)?.to_string(), "[2.828, 2.829]");
    /// assert_eq!(Real::from(-1).sqrt().enclose(3), Err(RealError::Domain));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// Squaring an enclosure for √2 can put the endpoints on opposite
    /// sides of 2. The width guarantee still applies.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Real, RealError};
    ///
    /// let root = Real::from(2).sqrt();
    /// let square = root.clone() * root;
    /// let bounds = square.enclose(3)?;
    /// let (lo, hi) = bounds.as_bounds();
    /// assert!(bounds.contains(Decimal::from(2)));
    /// assert!(hi - lo <= Decimal::new(1, 3));
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn enclose(&self, digits: usize) -> Result<Bounds, RealError> {
        self.enclose_with_limit(digits, 4096)
    }

    /// Enclose the result to the same absolute width as [`Self::enclose`],
    /// doubling the working precision as needed up to `limit` significant
    /// digits. Cancellation can require many more working digits than
    /// the requested number of decimal places. Use a trusted limit in
    /// `1..=Context::MAX_PRECISION`. Memory and runtime grow with precision.
    ///
    /// # Errors
    ///
    /// Returns [RealError::Domain] for proven domain errors and
    /// [RealError::Unresolved] if the last enclosure is too wide or a domain
    /// decision is inconclusive. Invalid precision or resource limits and
    /// underlying arithmetic errors are also reported.
    ///
    /// ```
    /// use numkit::real::{Real, RealError};
    ///
    /// let large = Real::from(100_000_000);
    /// let gap = (large.clone() + Real::from(1)) - large;
    /// assert_eq!(gap.enclose_with_limit(2, 5), Err(RealError::Unresolved));
    /// assert!(gap.enclose_with_limit(2, 20)?.is_singleton());
    /// # Ok::<(), RealError>(())
    /// ```
    pub fn enclose_with_limit(&self, digits: usize, limit: usize) -> Result<Bounds, RealError> {
        let scale = i64::try_from(digits).map_err(|_| RealError::Limit)?;
        if digits > limit || Context::new(limit).is_err() {
            return Err(RealError::Limit);
        }
        let tolerance = Decimal::from_parts(false, 1u8.into(), -scale)?;
        let mut limits = Limits::new(limit);
        limits.initial_precision = digits.saturating_add(16).min(limit);
        // A power of ten is representable even at one digit. Comparing
        // an upward-rounded width against it needs no extra guard digits.
        let mut test = Context::new(limits.initial_precision).map_err(|_| RealError::Limit)?;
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
        let mut cx = Context::new(precision).map_err(|_| RealError::Limit)?;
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

impl ComputableReal for Real {
    fn enclose(&self, digits: usize) -> Result<Bounds, RealError> {
        self.enclose(digits)
    }
}

impl Add for Real {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        self.binary(rhs, |a, b, cx, _| Ok(a.add_with(b, cx)?))
    }
}

/// Enclose a − b.
fn subtract(
    a: &Bounds,
    b: &Bounds,
    cx: &mut Context,
    _: &mut adaptive::Meter,
) -> Result<Bounds, RealError> {
    Ok(a.sub_with(b, cx)?)
}

impl Sub for Real {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        self.binary(rhs, subtract)
    }
}

impl Mul for Real {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        self.binary(rhs, |a, b, cx, _| Ok(a.mul_with(b, cx)?))
    }
}

/// Enclose a/b.
fn quotient(
    a: &Bounds,
    b: &Bounds,
    cx: &mut Context,
    _: &mut adaptive::Meter,
) -> Result<Bounds, RealError> {
    if b.contains_zero() {
        return Err(if b.is_singleton() {
            RealError::Domain
        } else {
            RealError::Unresolved
        });
    }
    Ok(a.div_with(b, cx)?)
}

impl Div for Real {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        self.binary(rhs, quotient)
    }
}

impl Neg for Real {
    type Output = Self;
    fn neg(self) -> Self {
        self.unary(|x, _, _| Ok(x.clone().try_neg()?))
    }
}

impl Neg for &Real {
    type Output = Real;
    fn neg(self) -> Real {
        -self.clone()
    }
}

/// Borrowed operands share their expressions.
macro_rules! forward {
    ($trait:ident, $name:ident, $assign:ident, $method:ident) => {
        impl $trait<&Self> for Real {
            type Output = Self;
            fn $name(self, rhs: &Self) -> Self {
                self.$name(rhs.clone())
            }
        }

        impl $trait<Real> for &Real {
            type Output = Real;
            fn $name(self, rhs: Real) -> Real {
                self.clone().$name(rhs)
            }
        }

        impl $trait for &Real {
            type Output = Real;
            fn $name(self, rhs: Self) -> Real {
                self.clone().$name(rhs.clone())
            }
        }

        impl $assign for Real {
            fn $method(&mut self, rhs: Self) {
                *self = self.clone().$name(rhs);
            }
        }

        impl $assign<&Self> for Real {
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
fn balanced(terms: impl Iterator<Item = Real>, op: fn(Real, Real) -> Real) -> Option<Real> {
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

impl Sum for Real {
    fn sum<I: Iterator<Item = Self>>(iter: I) -> Self {
        balanced(iter, Add::add).unwrap_or_else(|| Self::from(0))
    }
}

impl<'a> Sum<&'a Self> for Real {
    fn sum<I: Iterator<Item = &'a Self>>(iter: I) -> Self {
        iter.cloned().sum()
    }
}

impl Product for Real {
    fn product<I: Iterator<Item = Self>>(iter: I) -> Self {
        balanced(iter, Mul::mul).unwrap_or_else(|| Self::from(1))
    }
}

impl<'a> Product<&'a Self> for Real {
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

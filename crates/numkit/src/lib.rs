//! Decimal, binary and rational arithmetic with explicit control over [rounding](Rounding).
//!
//! numkit supports [fixed-point decimals](fixed), decimal floating point
//! ([`d64`], [`d128`]), and exact fractions ([`Rational64`]). It also provides
//! [interval arithmetic](Interval), [complex](Complex) and [dual](Dual) numbers,
//! [elementary functions](Math), and [statistics](Moments).
//!
//! The default build uses only `core`. Enable `alloc` for heap-backed
//! operations on fixed-width and IEEE types without arbitrary-precision
//! dependencies. Enable `apd` for `Decimal` and `Context`, `apr` for
//! `Rational` and surds, `apb` for `binary::Float`, `special`, `poly`,
//! `solve` and `stats` for higher numerical modules, and `real` for
//! certified real enclosures. The `std` feature includes `alloc`.
//! Money, day counts, rates, annuities, cash flows and bonds live in
//! `numkit-finance`.
//!
//! [Examples](https://github.com/ericlagergren/numkit/tree/main/crates/numkit/examples) ·
//! [Reference](https://github.com/ericlagergren/numkit/blob/main/SUPPORT.md) ·
//! [Verification](https://github.com/ericlagergren/numkit/blob/main/VERIFICATION.md)
#![cfg_attr(not(any(feature = "std", test)), no_std)]
#![deny(
    clippy::indexing_slicing,
    clippy::missing_const_for_fn,
    clippy::missing_docs_in_private_items,
    clippy::missing_errors_doc,
    clippy::unreachable
)]
#![cfg_attr(not(any(feature = "std", test)), deny(clippy::std_instead_of_core))]

#[cfg(feature = "alloc")]
extern crate alloc;

// Keep cost assertions in the library test build. Production evaluators
// store the current precision without accumulating diagnostic counters.
#[cfg(all(test, feature = "real", feature = "solve"))]
extern crate self as numkit;
#[cfg(all(test, feature = "real", feature = "solve"))]
#[path = "../tests/real/instrumented.rs"]
mod instrumented;

#[macro_use]
#[cfg_attr(has_allocator_api, clippy::msrv = "1.100.0")]
mod allocator;
#[cfg(all(has_allocator_api, feature = "apd"))]
pub use allocator::DecimalAllocator;

#[doc(hidden)]
#[path = "dec.rs"]
pub mod __dec;
#[cfg(feature = "solve")]
mod adaptive;
mod ball;
pub mod batch;
pub mod binary;
#[cfg(any(feature = "apd", feature = "apr"))]
mod binary128;
pub mod binary_fixed;
mod bounded;
#[cfg(feature = "solve")]
mod brent;
mod cancel;
#[cfg(feature = "poly")]
pub mod complex_roots;
mod elementary;
mod errors;
mod expansion;
mod extended;
mod fft;
pub use fft::FftDirection;
#[cfg(feature = "solve")]
pub mod fitting;
#[cfg(feature = "apd")]
mod float_context;
mod fraction;
#[cfg(feature = "solve")]
mod gauss_kronrod;
mod grouping;
#[cfg(feature = "stats")]
pub mod inference;
mod integrations;
mod interchange;
mod interval;
mod jet;
#[cfg(feature = "stats")]
mod kalman;
#[cfg(feature = "solve")]
pub mod lbfgs;
mod limbs;
mod literal;
#[cfg(feature = "solve")]
mod minimum;
#[cfg(feature = "solve")]
pub mod nonlinear;
#[cfg(feature = "apr")]
mod octonion;
mod ordered;
#[cfg(feature = "solve")]
pub mod orthogonal;
mod pairs;
mod polynomial;
#[cfg(feature = "solve")]
#[cfg_attr(has_allocator_api, clippy::msrv = "1.100.0")]
mod quadrature;
#[cfg(feature = "apr")]
mod quaternion;
#[cfg(feature = "stats")]
pub mod rank;
#[cfg(feature = "alloc")]
#[cfg_attr(has_allocator_api, clippy::msrv = "1.100.0")]
pub mod reverse;
mod roots;
pub mod sampling;

pub mod bid;
#[cfg(any(feature = "apd", feature = "apr"))]
#[cfg_attr(not(feature = "apd"), allow(dead_code, unused_imports))]
#[cfg_attr(has_allocator_api, clippy::msrv = "1.100.0")]
mod coeff;
#[cfg(feature = "apd")]
#[cfg_attr(has_allocator_api, clippy::msrv = "1.100.0")]
mod decimal;
#[cfg(feature = "stats")]
pub mod discrete;
#[cfg(all(not(feature = "stats"), any(feature = "special", feature = "solve")))]
#[allow(dead_code)]
mod discrete;
pub mod dpd;
pub mod fixed;
#[doc(inline)]
pub use fixed::Saturating;
#[cfg(feature = "serde_json")]
pub mod json_number;
#[cfg(feature = "apd")]
mod math;
#[cfg(feature = "special")]
pub use math::tanh_sinh::{TanhSinhReport, TanhSinhStop};
mod midpoint;
#[cfg(feature = "solve")]
pub mod ode;
mod operators;
#[cfg(feature = "special")]
pub use math::clenshaw_curtis::{ClenshawCurtisReport, ClenshawCurtisStop};
#[cfg(feature = "serde")]
mod serialization;
#[cfg(feature = "serde")]
pub use serialization::deserialize_exact;
mod rational;
#[cfg(feature = "real")]
pub mod real;
#[cfg(all(feature = "apb", not(feature = "real")))]
#[allow(dead_code, unused_imports)]
mod real;
mod reduction;
#[cfg(target_arch = "x86_64")]
mod simd;
#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
#[path = "simd_wasm.rs"]
mod simd;
mod status;
#[cfg(feature = "apr")]
mod surd;
pub mod syntax;
mod traits;

/// Short name for [`Bid32`].
pub use Bid32 as d32;
/// Short name for [`Bid64`].
pub use Bid64 as d64;
/// Short name for [`Bid96`].
pub use Bid96 as d96;
/// Short name for [`Bid128`].
pub use Bid128 as d128;
/// Short name for [`Bid256`].
pub use Bid256 as d256;
#[cfg(feature = "solve")]
pub use adaptive::{IntegralBound, IntegralStop};
pub use ball::Ball;
#[cfg(feature = "apd")]
pub use ball::CompactBall;
#[doc(inline)]
pub use bid::{Bid32, Bid64, Bid96, Bid128, Bid256};
pub use binary::{Conversion, HalfFormat};
#[cfg(feature = "solve")]
pub use brent::{BrentRoot, BrentRoot as BracketedRoot, BrentStop, BrentStop as BracketStop};
#[cfg(any(feature = "apd", feature = "apr"))]
use coeff::Coeff::{self, Small};
#[cfg(feature = "apd")]
pub use coeff::Scratch;
#[cfg(feature = "apd")]
pub use coeff::uint::{CoefficientLimbs, DecimalUint};
#[cfg(feature = "apd")]
pub use decimal::convert::Parts;
#[cfg(feature = "apd")]
pub use decimal::expression::{EvalInputs, Expression};
#[cfg(feature = "apd")]
pub use decimal::series::{Factors, Term};
#[cfg(feature = "apd")]
pub use decimal::simplified::Simplified;
#[cfg(feature = "apd")]
pub use decimal::{Context, Decimal, InvalidContext, MAX_EXPONENT, MAX_PRECISION};
#[doc(inline)]
pub use dpd::{Dpd, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256};
#[cfg(feature = "apd")]
pub use errors::ExactDivisionError;
pub use errors::{ConversionError, ParseError};
#[cfg(feature = "alloc")]
pub use expansion::FloatExpansion;
pub use expansion::{DoubleDouble, QuadDouble};
pub use extended::{Decoration, ExtendedInterval};
#[cfg(feature = "apd")]
pub use fixed::BigFixed;
#[doc(inline)]
pub use fixed::UScaled128;
pub use fixed::{
    AllocationWeight, ArrowDecimal, ByteOrder, Compact64, DotNetDecimal, EvenShares, Fixed32,
    Fixed64, Fixed96, Fixed128, Fixed256, Numeric, NumericPrecision, PackedDecimal, ParquetDecimal,
    ParquetStorage, PostgresNumeric, Scaled96, Scaled128, Scaled256, UFixed64, UFixed128,
    UFixed256, read_cbor_decimal, write_cbor_decimal,
};
#[cfg(feature = "apd")]
pub use float_context::FloatContext;
pub use fraction::{ContinuedFraction, Convergents, Fraction};
#[cfg(feature = "solve")]
pub use gauss_kronrod::{KronrodReport, KronrodStop};
pub use grouping::{Grouped, Grouping};
pub use interchange::{
    Bits96, Bits256, DecimalExpRound, DecimalGaussianRound, DecimalHyperbolicRound,
    DecimalTrigRound, context::InterchangeContext,
};
pub use interval::{Interval, IntervalEndpoint, IntervalTarget, Overlap};
pub use jet::Jet;
#[cfg(feature = "stats")]
pub use kalman::{KalmanInnovation, RationalKalman};
pub use midpoint::Rounding;
#[cfg(feature = "solve")]
pub use minimum::{BrentMinimum, MinimumStop, NelderMeadMinimum, SimplexStop};
#[cfg(any(feature = "apd", feature = "apr"))]
pub use num_bigint::{BigInt, BigUint};
#[cfg(feature = "apr")]
pub use octonion::Octonion;
pub use ordered::{Finite, Total};
pub use pairs::{Complex, ComplexParseError, Dual, PairScalar};
#[doc(inline)]
pub use pairs::{DualN, HyperDual};
#[cfg(feature = "poly")]
pub use polynomial::{
    AlgebraicReal, DiskRootCount, RationalPolynomial, RealRootCount, RealRootCounter,
    SquareFreeFactorization,
};
pub use polynomial::{Polynomial, PolynomialCoefficient};
#[cfg(feature = "poly")]
pub use polynomial::{RectangleIsolation, RectangleRootCount, RootRectangle};
#[cfg(feature = "solve")]
pub use quadrature::{GaussLegendre, GaussLegendreError};
#[cfg(feature = "apr")]
pub use quaternion::Quaternion;
pub use rational::{
    BoundedRationalSum, Halton, HaltonPoint, Rational32, Rational64, Rational128, Rational256,
    RationalContext, RationalRounding,
};
#[cfg(feature = "apr")]
pub use rational::{
    Rational, RationalDot, RationalHigherMoments, RationalProduct, RationalRegression, RationalSum,
    RationalVariance,
};
#[doc(inline)]
pub use reduction::ExactHigherMoments;
#[doc(inline)]
pub use reduction::ExactRegression;
#[doc(inline)]
pub use reduction::Fir;
#[doc(inline)]
pub use reduction::Iir;
#[doc(inline)]
#[cfg(feature = "solve")]
pub use reduction::MultilinearTable;
#[cfg(feature = "solve")]
pub use reduction::{BSpline, CubicSpline, TensorBSpline};
#[cfg(feature = "solve")]
pub use reduction::{BarycentricTable, PchipTable};
#[cfg(feature = "apd")]
pub use reduction::{DecimalDot, DecimalSum};
pub use reduction::{
    ExactCovariance, ExactVariance, Integrate, Interpolate, LinearTable, Mean, Moments, Norm,
    Population, Quadrature, Quantile, QuantileMethod, QuantileMethods, SparseDot, SparseSum,
    WeightedMean, WeightedQuantile,
};
#[cfg(feature = "poly")]
pub use roots::{IsolationStop, RealRootIsolation, RealRootRegion, RootIsolation};
pub use roots::{PolynomialRoot, RootBracket, RootStop};
pub use status::Status;
#[cfg(feature = "apr")]
pub use surd::{Biquadratic, QuadraticSurd};
pub use traits::{
    capabilities::{Classify, DecimalEncoding, DecimalFixed, DecimalInterchange, Neighbors, Round},
    const_convert::ConstOperand,
    decompose::Decompose,
    fused::Fused,
    inspect::{Digits, Inspect},
    integer::DivRem,
    number::{Arithmetic, Convert, Exp, Hyperbolic, Math, Operand, Roots, Special, Trig},
    polynomial::PolynomialEval,
    spacing::{Spacing, Ulps},
};

#[doc(inline)]
pub use crate::interchange::{Accumulate, BorrowedDot, BorrowedSum, ExactDot, ExactSum};
#[cfg(feature = "apr")]
#[doc(inline)]
pub use crate::rational::RationalWeightedMoments;

/// Numeric types, literals, rounding policies and the traits for method calls.
///
/// Import the trait that defines a method on a concrete type. For generic
/// functions, put that trait in the bound. This example works for any
/// representation that implements [`Arithmetic`].
///
/// ```
/// use numkit::prelude::{ConversionError, Arithmetic, Fixed64, d64, dec};
///
/// fn twice<T: Arithmetic>(x: &T) -> Result<T, ConversionError> {
///     x.try_add(x)
/// }
///
/// assert_eq!(twice(&dec!(1.25 as Fixed64<2>))?.raw(), 250);
/// assert_eq!(twice(&d64::ONE)?, dec!(2 as d64));
/// # Ok::<(), ConversionError>(())
/// ```
///
/// With `apd` the prelude also includes `BigFixed`, `Context` and `Decimal`.
/// With `apr` it includes `Rational`.
/// Import specialized tools such as [`crate::ExactDot`] from the crate root.
pub mod prelude {
    #[cfg(feature = "apr")]
    pub use crate::Rational;
    #[doc(inline)]
    pub use crate::rat;
    pub use crate::{
        Arithmetic, Bid32, Bid64, Bid96, Bid128, Bid256, Classify, Compact64, Conversion,
        ConversionError, Convert, DecimalEncoding, DecimalExpRound, DecimalFixed,
        DecimalGaussianRound, DecimalHyperbolicRound, DecimalInterchange, DecimalTrigRound,
        Decompose, Digits, DivRem, DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Exp,
        Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Fraction, Fused, Hyperbolic, Inspect,
        Integrate, InterchangeContext, Interpolate, Interval, IntervalEndpoint, IntervalTarget,
        Math, Mean, Moments, Neighbors, Norm, Numeric, NumericPrecision, Operand, PolynomialEval,
        PolynomialRoot, Population, Quantile, QuantileMethod, QuantileMethods, Rational32,
        Rational64, Rational128, Rational256, RationalContext, RationalRounding, Roots, Round,
        Rounding, Scaled96, Scaled128, Scaled256, Spacing, Special, Status, Trig, Ulps,
        WeightedMean, WeightedQuantile, d32, d64, d96, d128, d256, dec,
    };
    #[cfg(feature = "apd")]
    pub use crate::{BigFixed, Context, Decimal};
}

/// Classification of the coefficient and exponent fields.
#[derive(Copy, Clone, Debug, Eq, PartialEq, Ord, PartialOrd)]
enum Kind {
    /// A signed coefficient and decimal exponent.
    Finite,
    /// Signed infinity.
    Infinite,
    /// Quiet NaN with optional diagnostic digits.
    Quiet,
    /// NaN that signals invalid operation when consumed by arithmetic.
    Signaling,
}

// Keep each doctest failure tied to its guide and source line.
#[cfg(doctest)]
#[doc = include_str!("../../../docs/guides/allocation.md")]
mod allocation_guide {}

#[cfg(doctest)]
#[doc = include_str!("../../../docs/guides/rounding.md")]
mod rounding_guide {}

#[cfg(all(doctest, feature = "apd"))]
#[doc = include_str!("../../../docs/guides/precision.md")]
mod precision_guide {}

// Run the reference examples with each feature selection.
#[cfg(doctest)]
#[doc = include_str!("../../../SUPPORT.md")]
mod support {}

#[cfg(kani)]
mod proofs;

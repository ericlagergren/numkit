//! Decimal, binary and rational arithmetic with explicit control over [rounding](Rounding).
//!
//! numkit supports [fixed-point decimals](fixed), decimal floating point
//! ([`d64`], [`d128`]), and exact fractions ([`Rational64`]). It also provides
//! [interval arithmetic](Interval), [complex](Complex) and [dual](Dual) numbers,
//! [elementary functions](NumMath), and [statistics](NumMoments).
//!
//! The default build uses only `core`. The `alloc` feature adds arbitrary-precision
//! `Decimal`, `binary::Float` and `Rational`. The `std` feature includes `alloc`.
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

#[doc(hidden)]
#[path = "dec.rs"]
pub mod __dec;
#[cfg(feature = "alloc")]
mod adaptive;
mod ball;
pub mod batch;
pub mod binary;
#[cfg(feature = "alloc")]
mod binary128;
pub mod binary_fixed;
mod bounded;
#[cfg(feature = "alloc")]
mod brent;
mod cancel;
#[cfg(feature = "alloc")]
mod cash_flow;
#[cfg(feature = "alloc")]
pub mod complex_roots;
mod elementary;
mod errors;
mod expansion;
mod extended;
mod fft;
pub use fft::FftDirection;
#[cfg(feature = "alloc")]
pub mod fitting;
#[cfg(feature = "alloc")]
mod float_context;
mod fraction;
#[cfg(feature = "alloc")]
mod gauss_kronrod;
mod grouping;
#[cfg(feature = "alloc")]
pub mod inference;
mod integrations;
mod interchange;
mod interval;
mod jet;
#[cfg(feature = "alloc")]
pub mod lbfgs;
mod limbs;
mod literal;
#[cfg(feature = "alloc")]
mod minimum;
#[cfg(feature = "alloc")]
pub mod nonlinear;
mod ordered;
#[cfg(feature = "alloc")]
pub mod orthogonal;
mod pairs;
mod polynomial;
#[cfg(feature = "alloc")]
mod quadrature;
#[cfg(feature = "alloc")]
pub mod rank;
#[cfg(feature = "alloc")]
mod rates;
#[cfg(feature = "alloc")]
pub mod reverse;
mod roots;

pub mod bid;
#[cfg(feature = "alloc")]
mod coeff;
#[cfg(feature = "alloc")]
mod decimal;
#[cfg(feature = "alloc")]
pub mod discrete;
pub mod dpd;
pub mod fixed;
#[cfg(feature = "serde_json")]
pub mod json_number;
#[cfg(feature = "alloc")]
mod math;
#[cfg(feature = "alloc")]
pub use math::tanh_sinh::{TanhSinhReport, TanhSinhStop};
mod midpoint;
#[cfg(feature = "alloc")]
pub mod ode;
mod operators;
#[cfg(feature = "alloc")]
pub use math::clenshaw_curtis::{ClenshawCurtisReport, ClenshawCurtisStop};
#[cfg(feature = "serde")]
mod serialization;
#[cfg(feature = "serde")]
pub use serialization::deserialize_exact;
mod rational;
mod reduction;
#[cfg(target_arch = "x86_64")]
mod simd;
#[cfg(all(target_arch = "wasm32", target_feature = "simd128"))]
#[path = "simd_wasm.rs"]
mod simd;
mod status;
#[cfg(feature = "alloc")]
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
#[cfg(feature = "alloc")]
pub use adaptive::{IntegralBound, IntegralStop};
pub use ball::Ball;
#[cfg(feature = "alloc")]
pub use ball::CompactBall;
#[doc(inline)]
pub use bid::{Bid32, Bid64, Bid96, Bid128, Bid256};
pub use binary::{Conversion, HalfFormat};
#[cfg(feature = "alloc")]
pub use brent::{BrentRoot, BrentRoot as BracketedRoot, BrentStop, BrentStop as BracketStop};
#[cfg(feature = "alloc")]
pub use cash_flow::bond::{BondMeasures, BondSettlement, CouponEntitlement, FixedCouponBond};
#[cfg(feature = "alloc")]
use coeff::Coeff::{self, Small};
#[cfg(feature = "alloc")]
pub use coeff::uint::{CoefficientLimbs, DecimalUint};
#[cfg(feature = "alloc")]
pub use decimal::arithmetic::destination::{DecimalBuffer, DecimalDestination};
#[cfg(feature = "alloc")]
pub use decimal::convert::Parts;
#[cfg(feature = "alloc")]
pub use decimal::expression::{EvalInputs, Expression};
#[cfg(feature = "alloc")]
pub use decimal::series::{Factors, Term};
#[cfg(feature = "alloc")]
pub use decimal::simplified::Simplified;
#[cfg(feature = "alloc")]
pub use decimal::{Context, Decimal, InvalidContext, MAX_EXPONENT, MAX_PRECISION};
#[doc(inline)]
pub use dpd::{Dpd, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256};
#[cfg(feature = "alloc")]
pub use errors::ExactDivisionError;
pub use errors::{ConversionError, ParseError};
#[cfg(feature = "alloc")]
pub use expansion::FloatExpansion;
pub use expansion::{DoubleDouble, QuadDouble};
pub use extended::{Decoration, ExtendedInterval};
#[cfg(feature = "alloc")]
pub use fixed::BigFixed;
pub use fixed::{
    AllocationWeight, ArrowDecimal, ByteOrder, Compact64, DotNetDecimal, EvenShares, Fixed32,
    Fixed64, Fixed96, Fixed128, Fixed256, Numeric, NumericPrecision, PackedDecimal, ParquetDecimal,
    ParquetStorage, PostgresNumeric, Scaled96, Scaled128, Scaled256, UFixed64, UFixed128,
    read_cbor_decimal, write_cbor_decimal,
};
#[cfg(feature = "alloc")]
pub use float_context::FloatContext;
pub use fraction::{ContinuedFraction, Convergents, NumFraction};
#[cfg(feature = "alloc")]
pub use gauss_kronrod::{KronrodReport, KronrodStop};
pub use grouping::{Grouped, Grouping};
pub use interchange::{
    Bits96, Bits256, DecimalExpRound, DecimalHyperbolicRound, DecimalTrigRound,
    context::InterchangeContext,
};
pub use interval::{Interval, IntervalEndpoint, IntervalTarget, Overlap};
pub use jet::Jet;
pub use midpoint::Rounding;
#[cfg(feature = "alloc")]
pub use minimum::{BrentMinimum, MinimumStop, NelderMeadMinimum, SimplexStop};
#[cfg(feature = "alloc")]
pub use num_bigint::{BigInt, BigUint};
pub use ordered::{Finite, Total};
pub use pairs::{Complex, ComplexParseError, Dual, PairScalar};
#[doc(inline)]
pub use pairs::{DualN, HyperDual};
#[cfg(feature = "alloc")]
pub use polynomial::{
    AlgebraicReal, DiskRootCount, RationalPolynomial, RealRootCount, RealRootCounter,
    SquareFreeFactorization,
};
pub use polynomial::{Polynomial, PolynomialCoefficient};
#[cfg(feature = "alloc")]
pub use quadrature::{GaussLegendre, GaussLegendreError};
pub use rational::{
    BoundedRationalSum, Rational32, Rational64, Rational128, Rational256, RationalContext,
    RationalRounding,
};
#[cfg(feature = "alloc")]
pub use rational::{
    Rational, RationalDot, RationalHigherMoments, RationalProduct, RationalRegression, RationalSum,
    RationalVariance,
};
#[cfg(feature = "alloc")]
pub use reduction::CubicSpline;
#[doc(inline)]
pub use reduction::ExactHigherMoments;
#[doc(inline)]
pub use reduction::ExactRegression;
#[doc(inline)]
#[cfg(feature = "alloc")]
pub use reduction::MultilinearTable;
#[cfg(feature = "alloc")]
pub use reduction::{BarycentricTable, DecimalDot, DecimalSum, PchipTable};
pub use reduction::{
    ExactCovariance, ExactVariance, LinearTable, NumInterpolate, NumMean, NumMoments, NumNorm,
    NumQuadrature, NumQuantile, NumQuantileMethods, NumWeightedMean, NumWeightedQuantile,
    Population, Quadrature, QuantileMethod, SparseDot, SparseSum,
};
#[cfg(feature = "alloc")]
pub use roots::{IsolationStop, RealRootIsolation, RealRootRegion, RootIsolation};
pub use roots::{NumPolynomialRoot, RootBracket, RootStop};
pub use status::Status;
#[cfg(feature = "alloc")]
pub use surd::{Biquadratic, QuadraticSurd};
pub use traits::{
    capabilities::{
        DecimalEncoding, DecimalFixed, DecimalInterchange, NumClassify, NumFloat, NumRound,
    },
    const_convert::ConstOperand,
    decompose::NumDecompose,
    fused::NumFused,
    inspect::{Digits, NumInspect},
    integer::NumDivRem,
    number::{
        NumArithmetic, NumConvert, NumExp, NumHyperbolic, NumMath, NumOperand, NumRoots,
        NumSpecial, NumTrig,
    },
    polynomial::NumPolynomial,
    spacing::{NumSpacing, Ulps},
};

#[doc(inline)]
pub use crate::interchange::{Accumulate, BorrowedDot, BorrowedSum, ExactDot, ExactSum};
#[cfg(feature = "alloc")]
#[doc(inline)]
pub use crate::rational::RationalWeightedMoments;

/// Compatibility aliases for imports from the crate root and prelude.
mod legacy_traits {
    #[doc(hidden)]
    pub use crate::{
        NumArithmetic as DecimalArithmetic, NumClassify as DecimalClassify,
        NumConvert as DecimalConvert, NumDecompose as DecimalDecompose, NumDivRem as DecimalDivRem,
        NumExp as DecimalExp, NumFloat as DecimalFloat, NumFraction as DecimalFraction,
        NumFused as DecimalFused, NumHyperbolic as DecimalHyperbolic, NumInspect as DecimalInspect,
        NumInterpolate as DecimalInterpolate, NumMath as DecimalMath, NumMean as DecimalMean,
        NumMoments as DecimalMoments, NumNorm as DecimalNorm, NumOperand as DecimalOperand,
        NumPolynomial as DecimalPolynomial, NumPolynomialRoot as DecimalPolynomialRoot,
        NumQuadrature as DecimalQuadrature, NumQuantile as DecimalQuantile,
        NumQuantileMethods as DecimalQuantileMethods, NumRoots as DecimalRoots,
        NumRound as DecimalRound, NumSpacing as DecimalSpacing, NumSpecial as DecimalSpecial,
        NumTrig as DecimalTrig, NumWeightedMean as DecimalWeightedMean,
        NumWeightedQuantile as DecimalWeightedQuantile,
    };
}

#[doc(hidden)]
pub use legacy_traits::*;

/// Numeric types, literals, rounding policies and the traits for method calls.
///
/// Import the trait that defines a method on a concrete type. For generic
/// functions, put that trait in the bound. This example works for any
/// representation that implements [`NumArithmetic`].
///
/// ```
/// use numkit::prelude::{ConversionError, NumArithmetic, Fixed64, d64, dec};
///
/// fn twice<T: NumArithmetic>(x: &T) -> Result<T, ConversionError> {
///     x.try_add(x)
/// }
///
/// assert_eq!(twice(&dec!(1.25 as Fixed64<2>))?.raw(), 250);
/// assert_eq!(twice(&d64::ONE)?, dec!(2 as d64));
/// # Ok::<(), ConversionError>(())
/// ```
///
/// With `alloc` the prelude also includes `Decimal`, `Context` and `Rational`.
/// Import specialized tools such as [`crate::ExactDot`] from the crate root.
pub mod prelude {
    #[doc(hidden)]
    pub use crate::legacy_traits::*;
    #[doc(inline)]
    pub use crate::rat;
    pub use crate::{
        Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, Conversion, ConversionError,
        DecimalEncoding, DecimalExpRound, DecimalFixed, DecimalHyperbolicRound, DecimalInterchange,
        DecimalTrigRound, Digits, DotNetDecimal, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Fixed32,
        Fixed64, Fixed96, Fixed128, Fixed256, InterchangeContext, Interval, IntervalEndpoint,
        IntervalTarget, NumArithmetic, NumClassify, NumConvert, NumDecompose, NumDivRem, NumExp,
        NumFloat, NumFraction, NumFused, NumHyperbolic, NumInspect, NumInterpolate, NumMath,
        NumMean, NumMoments, NumNorm, NumOperand, NumPolynomial, NumPolynomialRoot, NumQuadrature,
        NumQuantile, NumQuantileMethods, NumRoots, NumRound, NumSpacing, NumSpecial, NumTrig,
        NumWeightedMean, NumWeightedQuantile, Numeric, NumericPrecision, Population,
        QuantileMethod, Rational32, Rational64, Rational128, Rational256, RationalContext,
        RationalRounding, Rounding, Scaled96, Scaled128, Scaled256, Status, Ulps, d32, d64, d96,
        d128, d256, dec,
    };
    #[cfg(feature = "alloc")]
    pub use crate::{BigFixed, Context, Decimal, Rational};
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

#[cfg(all(doctest, feature = "alloc"))]
#[doc = include_str!("../../../docs/guides/precision.md")]
mod precision_guide {}

// Run the reference examples with each feature selection.
#[cfg(doctest)]
#[doc = include_str!("../../../SUPPORT.md")]
mod support {}

#[cfg(kani)]
mod proofs;

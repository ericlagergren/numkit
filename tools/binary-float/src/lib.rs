//! A finite radix-two experiment. Only integer arithmetic is shared with
//! the decimal crate. The optional comparison dependencies are host tools.
//!
//! ```
//! use binary_float_lab::{Context, Round};
//! use core::cmp::Ordering;
//!
//! // At three significant bits, the neighbors of 1/3 are 5/16 and 3/8.
//! let cx = Context::new(3, Round::Down).unwrap();
//! let low = cx.from_ratio(&1.into(), &3u32.into()).unwrap();
//! assert_eq!(low.relation, Ordering::Less);
//! assert_eq!(low.value.to_ratio(), (5.into(), 16u32.into()));
//! ```
#![no_std]
#![forbid(unsafe_code)]
#![deny(missing_docs)]

mod roots;
mod transcendental;
use core::cmp::Ordering;

use num_bigint::{BigInt, BigUint, Sign};
use num_integer::Integer;
use num_traits::{One, Zero};
pub use transcendental::MAX_WORK_BITS;

/// Largest requested precision in bits.
pub const MAX_PRECISION: u32 = 8192;
/// Bound on the absolute exponent of the leading bit of a nonzero result.
pub const MAX_EXPONENT: i32 = 32_768;
/// Maximum bit width of either integer supplied to a conversion.
pub const MAX_INPUT_BITS: u64 = 131_072;

/// An operation never silently clips a result or substitutes a special value.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Error {
    /// Invalid output precision or transcendental grid budget.
    Precision,
    /// An input component or rounded result exceeded a resource bound.
    Range,
    /// Zero denominator, including zero divided by zero.
    DivisionByZero,
    /// The input is outside the real domain of this operation.
    Domain,
}

/// The direction is applied to the signed result.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Round {
    /// Nearest, choosing the even last bit on a tie.
    NearestEven,
    /// Toward minus infinity.
    Down,
    /// Toward plus infinity.
    Up,
    /// Toward zero.
    Zero,
    /// Away from zero.
    Away,
}

/// A finite signed dyadic number. The magnitude is an odd positive
/// significand times two to the exponent, or canonical positive zero.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Binary {
    negative: bool,
    significand: BigUint,
    exponent: i32,
}

/// A rounded value and its comparison with the exact mathematical result.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Rounded {
    /// Representable result.
    pub value: Binary,
    /// Less means the rounded result is below the exact answer.
    pub relation: Ordering,
}

/// The precision applies to each output. Input operands may have been
/// computed at other precisions.
#[derive(Debug, Clone, Copy)]
pub struct Context {
    bits: u32,
    mode: Round,
}

impl Binary {
    /// Return the sign, including false for zero.
    pub const fn negative(&self) -> bool {
        self.negative
    }

    /// The power of two multiplying the integer significand.
    pub const fn exponent(&self) -> i32 {
        self.exponent
    }

    /// Little-endian 64-bit limbs of the unsigned significand.
    pub fn limbs(&self) -> impl ExactSizeIterator<Item = u64> + '_ {
        self.significand.iter_u64_digits()
    }

    /// Exact reduced signed numerator and positive denominator.
    pub fn to_ratio(&self) -> (BigInt, BigUint) {
        let shift = self.exponent.min(0);
        (self.aligned(shift), BigUint::one() << (-shift) as u32)
    }

    fn aligned(&self, exponent: i32) -> BigInt {
        let sign = if self.negative {
            Sign::Minus
        } else {
            Sign::Plus
        };
        BigInt::from_biguint(sign, &self.significand << (self.exponent - exponent) as u32)
    }
}

impl Context {
    /// Check the requested precision before any allocation.
    pub fn new(bits: u32, mode: Round) -> Result<Self, Error> {
        if !(1..=MAX_PRECISION).contains(&bits) {
            return Err(Error::Precision);
        }
        Ok(Self { bits, mode })
    }

    /// Round an exact integer ratio with no intermediate floating point.
    pub fn from_ratio(self, n: &BigInt, d: &BigUint) -> Result<Rounded, Error> {
        if n.bits().max(d.bits()) > MAX_INPUT_BITS {
            return Err(Error::Range);
        }
        self.ratio(n.sign() == Sign::Minus, n.magnitude(), d, 0)
    }

    /// Round the exact dyadic value coefficient times two to the exponent.
    pub fn from_parts(self, coefficient: &BigInt, exponent: i32) -> Result<Rounded, Error> {
        if coefficient.bits() > MAX_INPUT_BITS {
            return Err(Error::Range);
        }
        self.dyadic(
            coefficient.sign() == Sign::Minus,
            coefficient.magnitude().clone(),
            i64::from(exponent),
        )
    }

    /// Round an existing value to this precision.
    pub fn round(self, x: &Binary) -> Result<Rounded, Error> {
        self.dyadic(x.negative, x.significand.clone(), i64::from(x.exponent))
    }

    /// Exact addition followed by one rounding.
    pub fn add(self, x: &Binary, y: &Binary) -> Result<Rounded, Error> {
        self.sum(x, y, false)
    }

    /// Exact subtraction followed by one rounding.
    pub fn sub(self, x: &Binary, y: &Binary) -> Result<Rounded, Error> {
        self.sum(x, y, true)
    }

    fn sum(self, x: &Binary, y: &Binary, subtract: bool) -> Result<Rounded, Error> {
        // The exponent limits bound this alignment even under cancellation.
        let e = x.exponent.min(y.exponent);
        let a = x.aligned(e);
        let b = y.aligned(e);
        let (sign, mag) = if subtract { a - b } else { a + b }.into_parts();
        self.dyadic(sign == Sign::Minus, mag, i64::from(e))
    }

    /// Exact multiplication followed by one rounding.
    pub fn mul(self, x: &Binary, y: &Binary) -> Result<Rounded, Error> {
        self.dyadic(
            x.negative != y.negative,
            &x.significand * &y.significand,
            i64::from(x.exponent + y.exponent),
        )
    }

    /// Round the quotient of two finite values.
    pub fn div(self, x: &Binary, y: &Binary) -> Result<Rounded, Error> {
        self.ratio(
            x.negative != y.negative,
            &x.significand,
            &y.significand,
            x.exponent - y.exponent,
        )
    }

    fn ratio(
        self,
        negative: bool,
        n: &BigUint,
        d: &BigUint,
        exponent: i32,
    ) -> Result<Rounded, Error> {
        if d.is_zero() {
            return Err(Error::DivisionByZero);
        }
        if n.is_zero() {
            return Ok(zero());
        }
        // n/d is in [2^(k-1), 2^(k+1)). An exact comparison resolves
        // the binade, so the truncated quotient has exactly bits digits.
        let k = n.bits() as i32 - d.bits() as i32;
        let smaller = if k >= 0 {
            n < &(d << k as u32)
        } else {
            &(n << (-k) as u32) < d
        };
        let shift = self.bits as i32 - 1 - k + i32::from(smaller);
        let (numerator, denominator) = if shift >= 0 {
            (n << shift as u32, d.clone())
        } else {
            (n.clone(), d << (-shift) as u32)
        };
        let (q, rem) = numerator.div_rem(&denominator);
        let half = (!rem.is_zero()).then(|| (rem << 1u32).cmp(&denominator));
        self.finish(negative, q, i64::from(exponent - shift), half)
    }

    fn dyadic(self, negative: bool, mut mag: BigUint, exponent: i64) -> Result<Rounded, Error> {
        let Some(zeros) = mag.trailing_zeros() else {
            return Ok(zero());
        };
        let drop = mag.bits().saturating_sub(u64::from(self.bits));
        let half = if zeros >= drop {
            None
        } else if !mag.bit(drop - 1) {
            Some(Ordering::Less)
        } else if zeros == drop - 1 {
            Some(Ordering::Equal)
        } else {
            Some(Ordering::Greater)
        };
        mag >>= drop;
        self.finish(negative, mag, exponent + drop as i64, half)
    }

    // q is nonzero. A missing comparison means no discarded bits.
    fn finish(
        self,
        negative: bool,
        mut q: BigUint,
        exponent: i64,
        half: Option<Ordering>,
    ) -> Result<Rounded, Error> {
        let mut relation = Ordering::Equal;
        if let Some(cmp) = half {
            let up = match self.mode {
                Round::NearestEven => cmp.is_gt() || (cmp.is_eq() && q.bit(0)),
                Round::Down => negative,
                Round::Up => !negative,
                Round::Zero => false,
                Round::Away => true,
            };
            if up {
                q += 1u32;
            }
            relation = if up != negative {
                Ordering::Greater
            } else {
                Ordering::Less
            };
        }
        // A carry can move the answer into a different binade.
        let leading = exponent + q.bits() as i64 - 1;
        if leading.abs() > i64::from(MAX_EXPONENT) {
            return Err(Error::Range);
        }
        let zeros = q.trailing_zeros().ok_or(Error::Range)?;
        q >>= zeros;
        Ok(Rounded {
            value: Binary {
                negative,
                significand: q,
                exponent: (exponent + zeros as i64) as i32,
            },
            relation,
        })
    }
}

fn zero() -> Rounded {
    Rounded {
        value: Binary {
            negative: false,
            significand: BigUint::zero(),
            exponent: 0,
        },
        relation: Ordering::Equal,
    }
}

pub mod ball;

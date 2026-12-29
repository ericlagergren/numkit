//! Exact real algebraic numbers from rational isolating intervals.

mod arithmetic;
mod evaluate;
mod powers;

use alloc::vec::Vec;
use core::{
    cmp::Ordering,
    ops::{Bound::Included, RangeInclusive},
};

use super::{super::common_denominator, RationalPolynomial, RealRootCounter, sign};
use crate::{BigInt, ConversionError, Rational};

mod binary;

/// A square-free integer factor containing the chosen root. Other
/// roots of this factor are outside the original isolating interval.
#[derive(Clone, Debug)]
struct Factor {
    /// Nonzero leading coefficient.
    lead: BigInt,
    /// Remaining coefficients in descending degree order.
    tail: Vec<BigInt>,
}

impl Factor {
    /// Rational evaluation by the same integer sign test as a Sturm cut.
    fn sign_at(&self, x: &Rational) -> Ordering {
        sign(
            &self.lead,
            &self.tail,
            &x.numerator(),
            &BigInt::from(x.denominator()),
        )
    }
}

mod decimal;

/// A real root of a nonconstant [`RationalPolynomial`] with a closed,
/// rational interval isolating that root. The polynomial need not be
/// irreducible or square-free. Equality is exact across representations,
/// including roots of different multiplicities.
///
/// [`Self::try_cmp`] separates unequal roots up to a caller's bisection
/// budget. No floating-point approximations enter any comparison.
///
/// ```
/// use core::cmp::Ordering;
/// use numkit::{AlgebraicReal, Rational as Q, RationalPolynomial as P};
///
/// let p = P::new([Q::ONE, Q::ZERO, Q::from_integer(-2)]);
/// let mut x = AlgebraicReal::new(p.clone(), Q::ONE..=Q::from_integer(2))?;
/// let y = AlgebraicReal::new(&p * &p, Q::ZERO..=Q::from_integer(3))?;
/// assert_eq!(x, y);
/// assert_eq!(y.multiplicity(), 2);
/// assert_eq!(x.try_cmp_rational(&Q::new(3, 2)?)?, Ordering::Less);
/// x.refine(3)?;
/// assert_eq!(x.bounds(), (&Q::new(11, 8)?, &Q::new(3, 2)?));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Clone, Debug)]
#[must_use]
pub struct AlgebraicReal {
    /// Original defining polynomial, including multiplicities.
    polynomial: RationalPolynomial,
    /// Lower endpoint of the closed isolating interval.
    lower: Rational,
    /// Upper endpoint of the isolator.
    upper: Rational,
    /// Number of copies of this root in the defining polynomial.
    multiplicity: usize,
    /// Square-free factor needed for simple sign tests.
    factor: Factor,
    /// Fixed sign on the left of a nonsingleton's root.
    left_sign: Ordering,
}

impl AlgebraicReal {
    /// Maximum degree of a defining polynomial.
    pub const MAX_DEGREE: usize = 32;
    /// Component bit limit for rational point conversions, affine parameters
    /// and selected arithmetic operations. Does not restrict [`Self::new`].
    pub const MAX_COEFFICIENT_BITS: u64 = 512;
    /// Common denominator bit limit for selected arithmetic operations.
    /// Does not restrict [`Self::new`].
    pub const MAX_DENOMINATOR_BITS: u64 = 1024;
    /// Component bit limit for arithmetic images and radical conversions.
    /// Does not restrict constructor endpoints, refinement or comparisons.
    pub const MAX_ENDPOINT_BITS: u64 = 4096;
    /// Historical bisection limit, no longer enforced on caller requests.
    pub const MAX_STEPS: u32 = 4096;

    /// Verify that a closed interval contains exactly one distinct real
    /// root. An endpoint root collapses the interval to that point.
    /// Large coefficients and endpoints can make factorization and exact
    /// sign evaluation costly. Bound their sizes for untrusted inputs.
    ///
    /// The separate coefficient limits for arithmetic and conversions
    /// are [`Self::MAX_COEFFICIENT_BITS`] per reduced component and
    /// [`Self::MAX_DENOMINATOR_BITS`] for the common denominator. Neither
    /// restricts the polynomial passed to this constructor.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for a constant polynomial,
    /// an empty interval, or any root count other than one distinct root.
    /// Returns [`ConversionError::Range`] above [`Self::MAX_DEGREE`].
    pub fn new(
        polynomial: RationalPolynomial,
        interval: RangeInclusive<Rational>,
    ) -> Result<Self, ConversionError> {
        match polynomial.degree() {
            None | Some(0) => return Err(ConversionError::Invalid),
            Some(n) if n > Self::MAX_DEGREE => return Err(ConversionError::Range),
            _ => {}
        }
        let (lower, upper) = interval.into_inner();
        if lower > upper {
            return Err(ConversionError::Invalid);
        }
        let counter = polynomial
            .real_root_counter()
            .ok_or(ConversionError::Invalid)?;
        let count = counter.count((Included(&lower), Included(&upper)));
        if count.distinct != 1 {
            return Err(ConversionError::Invalid);
        }
        Self::from_isolator(polynomial, counter, lower, upper, count.with_multiplicity)
    }

    /// Check the separate limits for polynomial evaluation and images.
    fn check_coefficients(polynomial: &RationalPolynomial) -> Result<(), ConversionError> {
        for c in polynomial.coefficients() {
            c.check_bits(Self::MAX_COEFFICIENT_BITS)?;
        }
        if common_denominator(polynomial.coefficients(), Self::MAX_DENOMINATOR_BITS).bits()
            > Self::MAX_DENOMINATOR_BITS
        {
            return Err(ConversionError::Range);
        }
        Ok(())
    }

    /// Check coefficient limits before building the Sturm chains.
    fn checked_counter(
        polynomial: &RationalPolynomial,
    ) -> Result<RealRootCounter, ConversionError> {
        Self::check_coefficients(polynomial)?;
        polynomial
            .real_root_counter()
            .ok_or(ConversionError::Invalid)
    }

    /// Consume the chains once the checked bounds isolate one
    /// distinct root with the given multiplicity.
    fn from_isolator(
        polynomial: RationalPolynomial,
        counter: RealRootCounter,
        mut lower: Rational,
        mut upper: Rational,
        multiplicity: usize,
    ) -> Result<Self, ConversionError> {
        // The multiplicity identifies the unique factor group. Retain
        // its first polynomial, discarding the remaining Sturm chains.
        let mut coefficients = counter
            .chains
            .into_iter()
            .find(|(_, m)| *m == multiplicity)
            .and_then(|(chain, _)| chain.into_iter().next())
            .ok_or(ConversionError::Invalid)?
            .into_iter();
        let factor = Factor {
            lead: coefficients.next().ok_or(ConversionError::Invalid)?,
            tail: coefficients.collect(),
        };
        let left_sign = factor.sign_at(&lower);
        if left_sign.is_eq() {
            upper.clone_from(&lower);
        } else if factor.sign_at(&upper).is_eq() {
            lower.clone_from(&upper);
        }
        Ok(Self {
            polynomial,
            lower,
            upper,
            multiplicity,
            factor,
            left_sign,
        })
    }

    /// The original defining polynomial, which need not be minimal.
    pub const fn polynomial(&self) -> &RationalPolynomial {
        &self.polynomial
    }

    /// Inclusive lower and upper bounds. Equal bounds certify a
    /// rational point. Different bounds strictly enclose the root.
    pub const fn bounds(&self) -> (&Rational, &Rational) {
        (&self.lower, &self.upper)
    }

    /// Multiplicity in [`Self::polynomial`], independent of refinement.
    pub const fn multiplicity(&self) -> usize {
        self.multiplicity
    }

    /// Compare the represented root with a rational number exactly.
    ///
    /// # Errors
    ///
    /// Currently always succeeds. The result type is retained for compatibility.
    pub fn try_cmp_rational(&self, x: &Rational) -> Result<Ordering, ConversionError> {
        Ok(self.compare_at(x))
    }

    /// The square-free factor has exactly one simple zero between
    /// distinct bounds. It changes sign only there, even when the
    /// original polynomial has an even-multiplicity root.
    fn compare_at(&self, x: &Rational) -> Ordering {
        if x < &self.lower {
            return Ordering::Greater;
        }
        if x > &self.upper {
            return Ordering::Less;
        }
        self.compare_inside(&x.numerator(), &BigInt::from(x.denominator()))
    }

    /// Compare with an interior cut n/d, d > 0. Reduction is unnecessary
    /// because the integer sign test scales by a positive power of d.
    fn compare_inside(&self, n: &BigInt, d: &BigInt) -> Ordering {
        let s = sign(&self.factor.lead, &self.factor.tail, n, d);
        if s.is_eq() {
            Ordering::Equal
        } else if s == self.left_sign {
            Ordering::Greater
        } else {
            Ordering::Less
        }
    }

    /// Bisect using the exact reduced midpoint.
    fn midpoint(a: &Rational, b: &Rational) -> Result<Rational, ConversionError> {
        Ok((a + b) * Rational::new(1, 2)?)
    }

    /// Narrow a private copy of the current isolator by one split.
    fn bisect(&self, bounds: &mut (Rational, Rational)) -> Result<(), ConversionError> {
        let (a, b) = bounds;
        let x = Self::midpoint(a, b)?;
        match self.compare_at(&x) {
            Ordering::Less => *b = x,
            Ordering::Greater => *a = x,
            Ordering::Equal => {
                a.clone_from(&x);
                *b = x;
            }
        }
        Ok(())
    }

    /// Bisect the interval `steps` times or until an exact root is
    /// encountered. Each split halves the width or collapses it to zero.
    /// Limit steps for untrusted requests. Endpoint bit lengths can grow
    /// with every split. Errors leave both endpoints unchanged.
    ///
    /// # Errors
    ///
    /// Propagates errors from constructing rational midpoints.
    pub fn refine(&mut self, steps: u32) -> Result<(), ConversionError> {
        let mut bounds = (self.lower.clone(), self.upper.clone());
        for _ in 0..steps {
            if bounds.0 == bounds.1 {
                break;
            }
            self.bisect(&mut bounds)?;
        }
        (self.lower, self.upper) = bounds;
        Ok(())
    }

    /// Try the common endpoints first. If both roots lie strictly
    /// inside the intersection, a common zero there is necessary and
    /// sufficient for equality. Common factors elsewhere do not matter.
    fn initial_order(&self, other: &Self, a: &Rational, b: &Rational) -> Option<Ordering> {
        if a > b {
            return Some(self.lower.cmp(&other.lower));
        }
        for cut in [a, b] {
            let first = self.compare_at(cut);
            let second = other.compare_at(cut);
            if first != second || first.is_eq() {
                return Some(first.cmp(&second));
            }
        }
        if self.polynomial == other.polynomial {
            return Some(Ordering::Equal);
        }
        let gcd = self.polynomial.gcd(&other.polynomial);
        let common = gcd
            .real_root_counter()
            .is_some_and(|c| c.count((Included(a), Included(b))).distinct != 0);
        common.then_some(Ordering::Equal)
    }

    /// Compare two roots exactly, allowing up to `steps` bisections of
    /// their common interval. Equality never requires bisection.
    /// `Ok(None)` means the roots are provably unequal but this budget
    /// did not determine which is larger. Neither operand changes.
    ///
    /// # Errors
    ///
    /// Propagates errors from constructing rational midpoints.
    pub fn try_cmp(&self, other: &Self, steps: u32) -> Result<Option<Ordering>, ConversionError> {
        let a = (&self.lower).max(&other.lower);
        let b = (&self.upper).min(&other.upper);
        if let Some(order) = self.initial_order(other, a, b) {
            return Ok(Some(order));
        }
        let (mut lo, mut hi) = (a.clone(), b.clone());
        for _ in 0..steps {
            let x = Self::midpoint(&lo, &hi)?;
            match (self.compare_at(&x), other.compare_at(&x)) {
                (Ordering::Less, Ordering::Less) => hi = x,
                (Ordering::Greater, Ordering::Greater) => lo = x,
                (first, second) => return Ok(Some(first.cmp(&second))),
            }
        }
        Ok(None)
    }

    /// Return the exact real number `scale * self + shift`. A negative
    /// scale reverses the isolating bounds. A zero scale produces a
    /// point with defining polynomial `x − shift` and multiplicity one.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] when a scale or shift component
    /// exceeds [`Self::MAX_COEFFICIENT_BITS`].
    pub fn checked_affine(
        &self,
        scale: &Rational,
        shift: &Rational,
    ) -> Result<Self, ConversionError> {
        scale.check_bits(Self::MAX_COEFFICIENT_BITS)?;
        shift.check_bits(Self::MAX_COEFFICIENT_BITS)?;
        if *scale == Rational::ZERO {
            return Self::try_from(shift.clone());
        }
        let a = scale * &self.lower + shift;
        let b = scale * &self.upper + shift;
        let interval = if a <= b { a..=b } else { b..=a };
        // The map is bijective. Substitute its inverse in the polynomial.
        let inverse = RationalPolynomial::new([scale.checked_recip()?, -shift.checked_div(scale)?]);
        Self::new(self.polynomial.compose(&inverse), interval)
    }

    /// Return the exact reciprocal. The isolator can contain zero
    /// provided the represented number is nonzero.
    ///
    /// # Errors
    ///
    /// A zero root gives [`ConversionError::DivisionByZero`]. The
    /// transformed representation must meet the limits of [`Self::new`].
    pub fn checked_recip(&self) -> Result<Self, ConversionError> {
        let side = self.compare_at(&Rational::ZERO);
        if side.is_eq() {
            return Err(ConversionError::DivisionByZero);
        }
        // y^n p(1/y). Normalization removes leading zeros from any
        // factors x that vanished under the substitution.
        let mut coefficients = self.polynomial.coefficients().to_vec();
        coefficients.reverse();
        let polynomial = RationalPolynomial::new(coefficients);
        // Restrict the isolator to the correct sign first. An open
        // end at zero maps beyond all finite reciprocal roots, so
        // replace that end by the Cauchy bound of the new polynomial.
        let lo = if side.is_lt() && self.upper >= Rational::ZERO {
            -polynomial.cauchy_radius()?
        } else {
            self.upper.checked_recip()?
        };
        let hi = if side.is_gt() && self.lower <= Rational::ZERO {
            polynomial.cauchy_radius()?
        } else {
            self.lower.checked_recip()?
        };
        Self::new(polynomial, lo..=hi)
    }
}

mod surd;

impl TryFrom<Rational> for AlgebraicReal {
    type Error = ConversionError;

    /// Represent a rational point by a monic linear polynomial.
    fn try_from(x: Rational) -> Result<Self, Self::Error> {
        x.check_bits(Self::MAX_COEFFICIENT_BITS)?;
        Self::new(RationalPolynomial::new([Rational::ONE, -&x]), x.clone()..=x)
    }
}

impl PartialEq for AlgebraicReal {
    fn eq(&self, other: &Self) -> bool {
        let a = (&self.lower).max(&other.lower);
        let b = (&self.upper).min(&other.upper);
        self.initial_order(other, a, b) == Some(Ordering::Equal)
    }
}

impl Eq for AlgebraicReal {}

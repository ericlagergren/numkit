//! Exact conversions between radical expressions and isolated real roots.

use core::ops::Bound::Included;

use super::{AlgebraicReal, BigInt, ConversionError, Rational, RationalPolynomial};
use crate::{Biquadratic, QuadraticSurd, RealRootRegion};

impl TryFrom<&QuadraticSurd> for AlgebraicReal {
    type Error = ConversionError;

    /// Select the indicated root of (t−a)²−q, where q already
    /// includes the square of the radical coefficient. Rational
    /// inputs use the same point conversion as [`Rational`].
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] for components above
    /// [`AlgebraicReal::MAX_ENDPOINT_BITS`] or if the monic polynomial
    /// or isolator exceeds the limits of [`AlgebraicReal::new`].
    fn try_from(value: &QuadraticSurd) -> Result<Self, Self::Error> {
        let (a, q, subtract) = value.parts();
        a.check_bits(Self::MAX_ENDPOINT_BITS)?;
        q.check_bits(Self::MAX_ENDPOINT_BITS)?;
        if *q == Rational::ZERO {
            return Self::try_from(a.clone());
        }
        let linear = -a * Rational::from_integer(2);
        linear.check_bits(Self::MAX_COEFFICIENT_BITS)?;
        let constant = a * a - q;
        constant.check_bits(Self::MAX_COEFFICIENT_BITS)?;
        let polynomial = RationalPolynomial::new([Rational::ONE, linear, constant]);
        // The two distinct real roots lie on opposite sides of a.
        let radius = polynomial.cauchy_radius()?;
        let bounds = if subtract {
            -radius..=a.clone()
        } else {
            a.clone()..=radius
        };
        Self::new(polynomial, bounds)
    }
}

impl TryFrom<QuadraticSurd> for AlgebraicReal {
    type Error = ConversionError;

    fn try_from(value: QuadraticSurd) -> Result<Self, Self::Error> {
        Self::try_from(&value)
    }
}

impl TryFrom<&Biquadratic> for AlgebraicReal {
    type Error = ConversionError;

    /// Select the exact conjugate of the minimal polynomial using
    /// [`Biquadratic::isolates`]. The rational and quadratic subfields
    /// give polynomials of degrees one and two.
    ///
    /// ```
    /// use numkit::{AlgebraicReal as A, Biquadratic, QuadraticSurd, Rational as Q};
    /// let x = QuadraticSurd::sqrt(Q::from_integer(2))?;
    /// let y = QuadraticSurd::sqrt(Q::from_integer(3))?;
    /// let pair = Biquadratic::sum_surds(&x, &y)?;
    /// let sum = A::try_from(&x)?.checked_add(&A::try_from(&y)?, 8)?;
    /// assert_eq!(sum, Some(A::try_from(pair)?));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] if the minimal polynomial
    /// exceeds the limits of [`AlgebraicReal::new`] or the selected
    /// conjugate is unresolved after 3,583 interval splits.
    fn try_from(value: &Biquadratic) -> Result<Self, Self::Error> {
        let polynomial = RationalPolynomial::new(value.minimal_polynomial()?);
        match polynomial.degree() {
            Some(1) => {
                let [a, ..] = value.coefficients();
                return Self::try_from(a.clone());
            }
            Some(2 | 4) => {}
            _ => return Err(ConversionError::Invalid),
        }
        let counter = Self::checked_counter(&polynomial)?;
        let radius = polynomial.cauchy_radius()?;
        let width = &radius + &radius;
        // A monic polynomial gives a radius of at most 513 bits per
        // component. A depth-k cut is j·radius/2^k with |j| ≤ 2^k.
        // Stop each search as soon as there is one root per region.
        let depth = Self::MAX_ENDPOINT_BITS - Self::MAX_COEFFICIENT_BITS - 1;
        let limit = Self::MAX_STEPS.min(depth as u32);
        let isolation = counter.isolate(-&radius..=radius, &width, limit)?;
        for region in isolation.regions {
            if let RealRootRegion::Isolated { lower, upper, .. } = region
                && value.isolates(&lower, &upper)?
            {
                // Nonlinear minimal polynomials have no rational
                // roots. Check the closed interval before storing it.
                let count = counter.count((Included(&lower), Included(&upper)));
                if count.distinct != 1 {
                    return Err(ConversionError::Invalid);
                }
                return Self::from_isolator(
                    polynomial,
                    counter,
                    lower,
                    upper,
                    count.with_multiplicity,
                );
            }
        }
        Err(ConversionError::Range)
    }
}

impl TryFrom<Biquadratic> for AlgebraicReal {
    type Error = ConversionError;

    fn try_from(value: Biquadratic) -> Result<Self, Self::Error> {
        Self::try_from(&value)
    }
}

impl AlgebraicReal {
    /// Recover an exact quadratic surd for a recognized rational point
    /// or a selected square-free factor of degree one or two. For
    /// a quadratic factor, compare the root with its vertex to choose
    /// the correct sign even when the original root is repeated.
    ///
    /// `Ok(None)` means this test did not recognize the value. The
    /// factor can be reducible and the root can still be rational or
    /// quadratic. No factorization into irreducibles is attempted.
    ///
    /// # Errors
    ///
    /// [`ConversionError::Range`] reports an integer quadratic factor
    /// component above 2,046 bits or an oversized rational cut.
    pub fn to_quadratic_surd(&self) -> Result<Option<QuadraticSurd>, ConversionError> {
        if let Some(x) = self.known_point()? {
            return Ok(Some(QuadraticSurd::from(x)));
        }
        let [b, c] = self.factor.tail.as_slice() else {
            return Ok(None);
        };
        let a = &self.factor.lead;
        // Keep b²−4ac and (2a)² within the rational comparison budget.
        for x in [a, b, c] {
            if x.magnitude().bits() > Self::MAX_ENDPOINT_BITS / 2 - 2 {
                return Err(ConversionError::Range);
            }
        }
        let twice = a * 2u8;
        let vertex = Rational::from_ratio(
            if twice < BigInt::ZERO { b.clone() } else { -b },
            twice.magnitude().clone(),
        )?;
        let delta = b * b - a * c * 4u8;
        let q = Rational::from_ratio(delta, twice.magnitude() * twice.magnitude())?;
        let sign = if self.try_cmp_rational(&vertex)?.is_lt() {
            -Rational::ONE
        } else {
            Rational::ONE
        };
        QuadraticSurd::new(vertex, sign, q).map(Some)
    }
}

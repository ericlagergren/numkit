//! Exact conversions between radical expressions and isolated real roots.

use core::{cmp::Ordering, ops::Bound::Included};

use super::{
    AlgebraicReal, BigInt, ConversionError, Rational, RationalPolynomial, arithmetic::Bounds,
};
use crate::{Biquadratic, QuadraticSurd};

impl TryFrom<&QuadraticSurd> for AlgebraicReal {
    type Error = ConversionError;

    /// Select the indicated root of (t−a)²−q, where q already
    /// includes the square of the radical coefficient. Rational
    /// inputs use the same point conversion as [`Rational`].
    ///
    /// # Errors
    ///
    /// Propagates errors from computing the Cauchy bound or isolating the root.
    fn try_from(value: &QuadraticSurd) -> Result<Self, Self::Error> {
        let (a, q, subtract) = value.parts();
        if *q == Rational::ZERO {
            return Self::try_from(a.clone());
        }
        let linear = -a * Rational::from_integer(2);
        let constant = a * a - q;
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

/// Enclose each nonzero radical term independently. For a magnitude
/// x ≥ 1, floor(sqrt(floor(x²))) equals floor(x). For x < 1 apply
/// this to 1/x, then invert and reverse the bounds. This keeps tiny
/// terms close to zero and the rational translation exact.
fn radical_bounds(value: &Biquadratic, quadratic: bool) -> Result<Bounds, ConversionError> {
    let [a, b, c, f] = value.coefficients();
    let [d, e] = value.basis();
    let (mut lower, mut upper) = (a.clone(), a.clone());
    for (u, r) in [(b, d), (c, e), (f, &(d * e))] {
        if *u == Rational::ZERO {
            continue;
        }
        let square = u * u * r;
        let invert = square < Rational::ONE;
        let square = if invert {
            square.checked_recip()?
        } else {
            square
        };
        let floor = square.floor().numerator().sqrt();
        let lo = Rational::from_ratio(floor, 1u8.into())?;
        let hi = &lo + Rational::ONE;
        let (lo, hi) = if invert {
            (hi.checked_recip()?, lo.checked_recip()?)
        } else {
            (lo, hi)
        };
        // A single radical and its conjugate lie on opposite sides
        // of the rational part. Retain that vertex as one endpoint.
        let lo = if quadratic { Rational::ZERO } else { lo };
        if *u < Rational::ZERO {
            lower -= hi;
            upper -= lo;
        } else {
            lower += lo;
            upper += hi;
        }
    }
    Ok((lower, upper))
}

impl TryFrom<&Biquadratic> for AlgebraicReal {
    type Error = ConversionError;

    /// Select the conjugate of the minimal polynomial by exact rational
    /// comparisons and Sturm counts. The rational and quadratic subfields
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
    /// Propagates errors from [`Biquadratic::minimal_polynomial`]
    /// and the exact isolation of its selected root.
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
        let (mut lower, mut upper) = radical_bounds(value, polynomial.degree() == Some(2))?;
        // Keep the half containing the selected value. Its distance to
        // every other distinct conjugate is positive. Once the width
        // is smaller than all such distances, only this root remains.
        loop {
            let count = counter.count((Included(&lower), Included(&upper)));
            match count.distinct {
                0 => return Err(ConversionError::Invalid),
                1 => {
                    return Self::from_isolator(
                        polynomial,
                        counter,
                        lower,
                        upper,
                        count.with_multiplicity,
                    );
                }
                _ => {}
            }
            let mid = Self::midpoint(&lower, &upper)?;
            match value.cmp_rational(&mid) {
                Ordering::Less => upper = mid,
                Ordering::Greater => lower = mid,
                Ordering::Equal => (lower, upper) = (mid.clone(), mid),
            }
        }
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
    /// Propagates errors from constructing the rational vertex and
    /// radicand or the resulting [`QuadraticSurd`].
    pub fn to_quadratic_surd(&self) -> Result<Option<QuadraticSurd>, ConversionError> {
        if let Some(x) = self.known_point()? {
            return Ok(Some(QuadraticSurd::from(x)));
        }
        let [b, c] = self.factor.tail.as_slice() else {
            return Ok(None);
        };
        let a = &self.factor.lead;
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

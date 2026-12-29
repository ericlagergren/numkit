//! Real powers and roots by polynomial transformation and exact cuts.

use alloc::vec;
use core::cmp::Ordering;

use super::{
    AlgebraicReal, ConversionError, Rational, RationalPolynomial,
    arithmetic::{Bounds, buffer, product_degree},
};

/// The monomial x^n for an already checked degree.
fn monomial(n: u32) -> RationalPolynomial {
    let mut coefficients = vec![Rational::ONE];
    coefficients.resize(n as usize + 1, Rational::ZERO);
    RationalPolynomial::new(coefficients)
}

/// Check size before powering an endpoint or a root comparison cut.
/// A b-bit component has an nth power of at least n(b−1)+1 bits.
/// Coprime components stay coprime, so cancellation cannot reduce it.
fn power(x: &Rational, n: u32) -> Result<Rational, ConversionError> {
    let limit = AlgebraicReal::MAX_ENDPOINT_BITS;
    x.check_bits(limit.div_ceil(u64::from(n)))?;
    let y = x.checked_powi(n as i32)?;
    y.check_bits(limit)?;
    Ok(y)
}

/// On one side of zero both odd and even powers are monotone.
fn image((a, b): &Bounds, n: u32) -> Result<Bounds, ConversionError> {
    let a = power(a, n)?;
    let b = power(b, n)?;
    Ok(if a <= b { (a, b) } else { (b, a) })
}

/// Integer floor or ceiling of the nth root of a nonnegative rational.
/// The floor is unchanged by discarding the fractional part first.
/// Test the ceiling against the original numerator and denominator.
fn root_bound(x: &Rational, n: u32, upper: bool) -> Result<Rational, ConversionError> {
    let (_, numerator) = x.numerator().into_parts();
    let denominator = x.denominator();
    let mut root = (&numerator / &denominator).nth_root(n);
    if upper && root.pow(n) * denominator != numerator {
        root += 1u8;
    }
    Rational::from_ratio(root.into(), 1u8.into())
}

impl AlgebraicReal {
    /// Maximum absolute exponent or root degree, including rational inputs.
    pub const MAX_POWER: u32 = 32;

    /// Restrict the interval to the side containing the selected root.
    /// This avoids introducing the other branch of an even power.
    fn signed_bounds(&self, negative: bool) -> Bounds {
        if negative {
            (self.lower.clone(), self.upper.clone().min(Rational::ZERO))
        } else {
            (self.lower.clone().max(Rational::ZERO), self.upper.clone())
        }
    }

    /// Raise to a signed integer power. Zero to zero is one.
    /// A negative exponent takes the reciprocal first. The defining
    /// polynomial of a positive power has degree at most the input
    /// degree, even when different conjugates have equal powers.
    ///
    /// `steps` bounds the number of input bisections. `Ok(None)` means
    /// the current image still contains several distinct roots.
    ///
    /// # Errors
    ///
    /// Negative powers of zero give [`ConversionError::DivisionByZero`].
    /// [`ConversionError::Range`] reports an exponent magnitude above
    /// [`Self::MAX_POWER`] or excessive
    /// polynomial, sample or endpoint sizes as in [`Self::checked_add`].
    pub fn checked_powi(&self, k: i32, steps: u32) -> Result<Option<Self>, ConversionError> {
        let n = k.unsigned_abs();
        if n > Self::MAX_POWER {
            return Err(ConversionError::Range);
        }
        match k {
            0 => return Self::try_from(Rational::ONE).map(Some),
            1 => return Ok(Some(self.clone())),
            -1 => return self.checked_recip().map(Some),
            _ => {}
        }
        if k < 0 {
            return self.checked_recip()?.checked_powi(n as i32, steps);
        }
        if let Some(point) = self.known_point()? {
            return Self::try_from(power(&point, n)?).map(Some);
        }
        let mut source = self.signed_bounds(self.compare_at(&Rational::ZERO).is_lt());
        let bounds = image(&source, n)?;
        // The resultant with t − x^n is ∏ (t − α^n), over every
        // root α of the monic input polynomial with multiplicity.
        let degree = self.polynomial.degree().ok_or(ConversionError::Invalid)?;
        let xn = monomial(n);
        let polynomial =
            self.resultant_image(degree, |t| RationalPolynomial::new([t.clone()]) - &xn)?;
        Self::isolate_image(polynomial, bounds, steps, |_, _| {
            self.bisect(&mut source)?;
            image(&source, n)
        })
    }

    /// Return the nonnegative nth root for even degrees and the signed
    /// real root for odd degrees. For a defining polynomial p, the new
    /// root satisfies p(tⁿ) = 0. Each bisection compares the nth power
    /// of a rational cut with the original algebraic number.
    ///
    /// `Ok(None)` means multiple distinct candidates remain after
    /// `steps` bisections of the result interval.
    ///
    /// ```
    /// use numkit::{AlgebraicReal as A, Rational as Q};
    /// let two = A::try_from(Q::from_integer(2))?;
    /// let fourth_root = two.checked_nth_root(4, 0)?.unwrap();
    /// assert_eq!(fourth_root.checked_powi(4, 0)?, Some(two));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Degree zero and even roots of negative numbers give
    /// [`ConversionError::Invalid`]. [`ConversionError::Range`] reports
    /// a degree above [`Self::MAX_POWER`] or excessive polynomial or
    /// powered comparison sizes.
    /// Unless a rational root is recognized, the degree of p times n
    /// and the expanded coefficient array must fit.
    pub fn checked_nth_root(&self, n: u32, steps: u32) -> Result<Option<Self>, ConversionError> {
        if n == 0 {
            return Err(ConversionError::Invalid);
        }
        if n > Self::MAX_POWER {
            return Err(ConversionError::Range);
        }
        if n == 1 {
            return Ok(Some(self.clone()));
        }
        let negative = self.compare_at(&Rational::ZERO).is_lt();
        if negative && n.is_multiple_of(2) {
            return Err(ConversionError::Invalid);
        }
        if let Some(point) = self.known_point()? {
            match point.nth_root_exact(n) {
                Ok(x) => return Self::try_from(x).map(Some),
                Err(ConversionError::Inexact) => {}
                Err(error) => return Err(error),
            }
        }
        let degree = product_degree(
            self.polynomial.degree().ok_or(ConversionError::Invalid)?,
            n as usize,
        )?;
        // In p(tⁿ) consecutive input coefficients are n slots apart.
        let mut coefficients = buffer(degree)?;
        coefficients.resize(degree + 1, Rational::ZERO);
        for (slot, c) in coefficients
            .iter_mut()
            .step_by(n as usize)
            .zip(self.polynomial.coefficients())
        {
            slot.clone_from(c);
        }
        let polynomial = RationalPolynomial::new(coefficients);
        let (a, b) = self.signed_bounds(negative);
        let bounds = if negative {
            (-root_bound(&-a, n, true)?, -root_bound(&-b, n, false)?)
        } else {
            (root_bound(&a, n, false)?, root_bound(&b, n, true)?)
        };
        // t ↦ t^n is strictly increasing on the chosen branch.
        Self::isolate_image(polynomial, bounds, steps, |(lo, hi), _| {
            let mid = Self::midpoint(&lo, &hi)?;
            Ok(match self.compare_at(&power(&mid, n)?) {
                Ordering::Less => (lo, mid),
                Ordering::Greater => (mid, hi),
                Ordering::Equal => (mid.clone(), mid),
            })
        })
    }
}

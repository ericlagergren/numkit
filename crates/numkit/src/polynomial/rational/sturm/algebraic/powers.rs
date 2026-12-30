//! Real powers and roots by polynomial transformation and exact cuts.

use core::{alloc::Layout, cmp::Ordering};

use super::{
    AlgebraicReal, ConversionError, Rational, RationalPolynomial,
    arithmetic::{Bounds, buffer, product_degree},
};

/// Multiply two residues of degree below d. Their product has at most
/// 2d−1 coefficients. Check the actual length before multiplication.
fn multiply_reduce(
    a: &RationalPolynomial,
    b: &RationalPolynomial,
    p: &RationalPolynomial,
) -> Result<RationalPolynomial, ConversionError> {
    if a.is_zero() || b.is_zero() {
        return Ok(RationalPolynomial::ZERO);
    }
    let len = a
        .coefficients()
        .len()
        .checked_add(b.coefficients().len() - 1)
        .ok_or(ConversionError::Range)?;
    Layout::array::<Rational>(len).map_err(|_| ConversionError::Range)?;
    let product = a * b;
    if len < p.coefficients().len() {
        return Ok(product);
    }
    Ok(product.checked_div_rem(p)?.1)
}

/// Compute x^n modulo the defining polynomial p. Each root α of p
/// satisfies r(α) = α^n, so every factor in the monic resultant is
/// unchanged, including repeated factors and collisions between powers.
fn power_residue(p: &RationalPolynomial, n: u32) -> Result<RationalPolynomial, ConversionError> {
    let mut exponent = usize::try_from(n).map_err(|_| ConversionError::Range)?;
    let degree = p.degree().ok_or(ConversionError::Invalid)?;
    if exponent < degree {
        let mut coefficients = buffer(exponent)?;
        coefficients.push(Rational::ONE);
        coefficients.resize(exponent + 1, Rational::ZERO);
        return Ok(RationalPolynomial::new(coefficients));
    }
    let mut result = RationalPolynomial::new([Rational::ONE]);
    let mut base = RationalPolynomial::new([Rational::ONE, Rational::ZERO])
        .checked_div_rem(p)?
        .1;
    while exponent != 0 {
        if !exponent.is_multiple_of(2) {
            result = multiply_reduce(&result, &base, p)?;
        }
        exponent >>= 1;
        if exponent != 0 {
            base = multiply_reduce(&base, &base, p)?;
        }
    }
    Ok(result)
}

/// A nonzero b-bit integer to the nth power needs at least (b−1)n+1
/// bits. On 32-bit targets BigUint has at most isize::MAX bytes of u32
/// limbs. On 64-bit targets its bit count is a u64. Reject only certain
/// overflow. This does not guarantee memory for a result or its workspace.
fn check_power_bits(bits: u64, n: u32) -> Result<(), ConversionError> {
    let limit = if cfg!(target_pointer_width = "32") {
        (isize::MAX as u64 / size_of::<u32>() as u64) * u64::from(u32::BITS)
    } else {
        u64::MAX
    };
    if u128::from(bits.saturating_sub(1)) * u128::from(n) >= u128::from(limit) {
        return Err(ConversionError::Range);
    }
    Ok(())
}

/// Positive powers of rational endpoints are exact. Coprime numerator
/// and denominator remain coprime after taking powers.
fn power(x: &Rational, n: u32) -> Result<Rational, ConversionError> {
    let numerator = x.numerator();
    let denominator = x.denominator();
    check_power_bits(numerator.bits().max(denominator.bits()), n)?;
    Rational::from_ratio(numerator.pow(n), denominator.pow(n))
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
    /// Historical maximum absolute exponent or root degree, no longer enforced.
    pub const MAX_POWER: u32 = 32;

    /// Recognize ±1 even when the selected factor has higher degree.
    /// This avoids expanding p(tⁿ) or powering wide bounds for a unit.
    fn power_point(&self) -> Result<Option<Rational>, ConversionError> {
        if let Some(point) = self.known_point()? {
            return Ok(Some(point));
        }
        Ok([Rational::ONE, -Rational::ONE]
            .into_iter()
            .find(|unit| self.compare_at(unit).is_eq()))
    }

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
    /// Limit the exponent and input sizes for untrusted data. Exact
    /// powers and intermediate coefficients can exhaust memory.
    ///
    /// # Errors
    ///
    /// Negative powers of zero give [`ConversionError::DivisionByZero`].
    /// [`ConversionError::Range`] reports detected storage overflow
    /// or failure to reserve the monomial or interpolation buffers.
    pub fn checked_powi(&self, k: i32, steps: u32) -> Result<Option<Self>, ConversionError> {
        match k {
            0 => return Self::try_from(Rational::ONE).map(Some),
            1 => return Ok(Some(self.clone())),
            -1 => return self.checked_recip().map(Some),
            _ => {}
        }
        let n = k.unsigned_abs();
        if k < 0 {
            self.checked_recip()?.positive_power(n, steps)
        } else {
            self.positive_power(n, steps)
        }
    }

    /// Keep the magnitude unsigned, including the magnitude of i32::MIN.
    fn positive_power(&self, n: u32, steps: u32) -> Result<Option<Self>, ConversionError> {
        if let Some(point) = self.power_point()? {
            return Self::try_from(power(&point, n)?).map(Some);
        }
        let mut source = self.signed_bounds(self.compare_at(&Rational::ZERO).is_lt());
        let bounds = image(&source, n)?;
        // The resultant with t − x^n is ∏ (t − α^n), over every
        // root α of the monic input polynomial with multiplicity.
        let degree = self.polynomial.degree().ok_or(ConversionError::Invalid)?;
        let xn = power_residue(&self.polynomial, n)?;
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
    /// `steps` bisections of the result interval. The result polynomial
    /// may need n times the original degree. Limit n and input sizes
    /// for untrusted data. Exact calculations can exhaust memory.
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
    /// detected storage overflow or insufficient buffer capacity.
    /// Unless a rational root is recognized, the degree of p times n
    /// and the expanded coefficient array must fit.
    pub fn checked_nth_root(&self, n: u32, steps: u32) -> Result<Option<Self>, ConversionError> {
        if n == 0 {
            return Err(ConversionError::Invalid);
        }
        if n == 1 {
            return Ok(Some(self.clone()));
        }
        let negative = self.compare_at(&Rational::ZERO).is_lt();
        if negative && n.is_multiple_of(2) {
            return Err(ConversionError::Invalid);
        }
        if let Some(point) = self.power_point()? {
            match point.nth_root_exact(n) {
                Ok(x) => return Self::try_from(x).map(Some),
                Err(ConversionError::Inexact) => {}
                Err(error) => return Err(error),
            }
        }
        let stride = usize::try_from(n).map_err(|_| ConversionError::Range)?;
        let degree = product_degree(
            self.polynomial.degree().ok_or(ConversionError::Invalid)?,
            stride,
        )?;
        // In p(tⁿ) consecutive input coefficients are n slots apart.
        let mut coefficients = buffer(degree)?;
        coefficients.resize(degree + 1, Rational::ZERO);
        for (slot, c) in coefficients
            .iter_mut()
            .step_by(stride)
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

#[cfg(test)]
mod tests {
    use super::{
        ConversionError, Rational as Q, RationalPolynomial as P, check_power_bits, power_residue,
    };

    #[test]
    fn full_width_exponents_use_small_residues() -> Result<(), ConversionError> {
        // Modulo x²+1, powers have period four.
        let p = P::new([Q::ONE, Q::ZERO, Q::ONE]);
        assert_eq!(power_residue(&p, u32::MAX)?, P::new([-Q::ONE, Q::ZERO]));
        assert_eq!(
            power_residue(&p, i32::MIN.unsigned_abs())?,
            P::new([Q::ONE])
        );
        Ok(())
    }

    #[test]
    fn power_storage() {
        assert_eq!(check_power_bits(1, u32::MAX), Ok(()));
        assert_eq!(check_power_bits(u64::MAX, 2), Err(ConversionError::Range));
        #[cfg(target_pointer_width = "32")]
        assert_eq!(
            check_power_bits(10, i32::MAX as u32),
            Err(ConversionError::Range)
        );
    }
}

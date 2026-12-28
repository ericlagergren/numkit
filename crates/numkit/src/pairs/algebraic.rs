//! Bounded exact complex arithmetic with two independent real isolators.

use crate::{AlgebraicReal, Complex, ConversionError, Rational};

/// One exact component, or an unresolved isolation.
type Component = Result<Option<AlgebraicReal>, ConversionError>;

/// Stop at the first unresolved component. Avoid performing any
/// further eliminations once the pair cannot be returned.
fn pair(
    real: Component,
    imaginary: impl FnOnce() -> Component,
) -> Result<Option<Complex<AlgebraicReal>>, ConversionError> {
    let Some(re) = real? else {
        return Ok(None);
    };
    Ok(imaginary()?.map(|im| Complex::new(re, im)))
}

/// Negating both endpoints and the odd coefficients preserves size.
fn negate(x: &AlgebraicReal) -> Result<AlgebraicReal, ConversionError> {
    x.checked_affine(&-Rational::ONE, &Rational::ZERO)
}

/// Preserve the input degree for squares, including equal values
/// with different defining polynomials.
fn product(a: &AlgebraicReal, b: &AlgebraicReal, steps: u32) -> Component {
    if core::ptr::eq(a, b) || a == b {
        a.checked_powi(2, steps)
    } else {
        a.checked_mul(b, steps)
    }
}

/// Two products followed by a sum or difference. The same step
/// limit applies separately to each of the three scalar operations.
fn products(
    (a, b): (&AlgebraicReal, &AlgebraicReal),
    (c, d): (&AlgebraicReal, &AlgebraicReal),
    combine: fn(&AlgebraicReal, &AlgebraicReal, u32) -> Component,
    steps: u32,
) -> Component {
    let Some(x) = product(a, b, steps)? else {
        return Ok(None);
    };
    let Some(y) = product(c, d, steps)? else {
        return Ok(None);
    };
    combine(&x, &y, steps)
}

impl Complex<AlgebraicReal> {
    /// Exact conjugate. Negating the imaginary part takes no bisections.
    ///
    /// # Errors
    ///
    /// Propagates errors from [`AlgebraicReal::checked_affine`].
    pub fn try_conj(&self) -> Result<Self, ConversionError> {
        Ok(Self::new(self.re.clone(), negate(&self.im)?))
    }

    /// Exact sum. Allow up to `steps` bisections per component.
    /// `Ok(None)` means either component remains unresolved.
    ///
    /// # Errors
    ///
    /// The work and size limits of [`AlgebraicReal::checked_add`] apply.
    pub fn try_add(&self, rhs: &Self, steps: u32) -> Result<Option<Self>, ConversionError> {
        pair(self.re.checked_add(&rhs.re, steps), || {
            self.im.checked_add(&rhs.im, steps)
        })
    }

    /// Exact difference. Allow up to `steps` bisections per component.
    /// `Ok(None)` means either component remains unresolved.
    ///
    /// # Errors
    ///
    /// The work and size limits of [`AlgebraicReal::checked_sub`] apply.
    pub fn try_sub(&self, rhs: &Self, steps: u32) -> Result<Option<Self>, ConversionError> {
        pair(self.re.checked_sub(&rhs.re, steps), || {
            self.im.checked_sub(&rhs.im, steps)
        })
    }

    /// Exact squared modulus. Allow up to `steps` bisections for
    /// each square and the sum. `Ok(None)` means an unresolved result.
    ///
    /// # Errors
    ///
    /// The limits of [`AlgebraicReal::checked_powi`] and
    /// [`AlgebraicReal::checked_add`] apply to intermediate results.
    pub fn try_norm_sqr(&self, steps: u32) -> Result<Option<AlgebraicReal>, ConversionError> {
        products(
            (&self.re, &self.re),
            (&self.im, &self.im),
            AlgebraicReal::checked_add,
            steps,
        )
    }

    /// Exact complex product. Up to six scalar operations each
    /// allow `steps` bisections. `Ok(None)` means one is unresolved.
    /// A square doubles one cross product and a conjugate product
    /// uses the squared modulus.
    ///
    /// ```
    /// use numkit::{AlgebraicReal as A, Complex, Rational as Q, RationalPolynomial as P};
    /// let n = Q::from_integer;
    /// let a = A::new(P::new([1, 0, -2].map(n)), n(1)..=n(2))?;
    /// let b = A::new(P::new([1, 0, -3].map(n)), n(1)..=n(2))?;
    /// let z = Complex::new(a, b);
    /// let product = z.try_mul(&z.try_conj()?, 16)?.unwrap();
    /// assert_eq!(product, Complex::new(A::try_from(n(5))?, A::try_from(n(0))?));
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// [`ConversionError::Range`] reports a step limit above
    /// [`AlgebraicReal::MAX_STEPS`] or an excessive intermediate
    /// degree, coefficient, sample or endpoint size.
    pub fn try_mul(&self, rhs: &Self, steps: u32) -> Result<Option<Self>, ConversionError> {
        if steps > AlgebraicReal::MAX_STEPS {
            return Err(ConversionError::Range);
        }
        let (a, b) = (&self.re, &self.im);
        let (c, d) = (&rhs.re, &rhs.im);
        let real = || products((a, c), (b, d), AlgebraicReal::checked_sub, steps);
        if a == c {
            if b == d {
                return pair(real(), || {
                    let Some(ab) = product(a, b, steps)? else {
                        return Ok(None);
                    };
                    ab.checked_affine(&Rational::from_integer(2), &Rational::ZERO)
                        .map(Some)
                });
            }
            if &negate(b)? == d {
                return pair(self.try_norm_sqr(steps), || {
                    AlgebraicReal::try_from(Rational::ZERO).map(Some)
                });
            }
        }
        pair(real(), || {
            products((a, d), (b, c), AlgebraicReal::checked_add, steps)
        })
    }

    /// Exact quotient. Division by an axis value needs only two
    /// scalar divisions. In general compute the two components of
    /// `self * conj(rhs)` and divide each by the squared modulus.
    ///
    /// Up to eleven scalar operations each allow `steps` bisections.
    /// `Ok(None)` means an intermediate value is still unresolved.
    ///
    /// # Errors
    ///
    /// Rejects `steps` above [`AlgebraicReal::MAX_STEPS`] with
    /// [`ConversionError::Range`]. A zero divisor gives
    /// [`ConversionError::DivisionByZero`], including for zero over
    /// zero. The scalar size limits apply to all intermediate results.
    pub fn try_div(&self, rhs: &Self, steps: u32) -> Result<Option<Self>, ConversionError> {
        if steps > AlgebraicReal::MAX_STEPS {
            return Err(ConversionError::Range);
        }
        let (a, b) = (&self.re, &self.im);
        let (c, d) = (&rhs.re, &rhs.im);
        let real_zero = c.try_cmp_rational(&Rational::ZERO)?.is_eq();
        if d.try_cmp_rational(&Rational::ZERO)?.is_eq() {
            if real_zero {
                return Err(ConversionError::DivisionByZero);
            }
            return pair(a.checked_div(c, steps), || b.checked_div(c, steps));
        }
        if real_zero {
            return pair(b.checked_div(d, steps), || negate(a)?.checked_div(d, steps));
        }
        if self == rhs {
            return Ok(Some(Self::new(
                AlgebraicReal::try_from(Rational::ONE)?,
                AlgebraicReal::try_from(Rational::ZERO)?,
            )));
        }
        if a.try_cmp_rational(&Rational::ZERO)?.is_eq()
            && b.try_cmp_rational(&Rational::ZERO)?.is_eq()
        {
            return Ok(Some(self.clone()));
        }
        let Some(norm) = rhs.try_norm_sqr(steps)? else {
            return Ok(None);
        };
        let Some(re) = products((a, c), (b, d), AlgebraicReal::checked_add, steps)? else {
            return Ok(None);
        };
        pair(re.checked_div(&norm, steps), || {
            let Some(im) = products((b, c), (a, d), AlgebraicReal::checked_sub, steps)? else {
                return Ok(None);
            };
            im.checked_div(&norm, steps)
        })
    }
}

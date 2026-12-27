//! Signed line integrals of finite complex polynomials.

use numkit::{Ball, Complex, Context, ConversionError, Decimal};

use super::{Coefficient, ComplexBallPolynomial, RealError, context, real};

impl ComplexBallPolynomial {
    /// Enclose the line integral of this polynomial times dz along
    /// the oriented straight segment between two exact decimal points.
    /// Each coefficient is fixed during integration and can take any
    /// value in its original box. Reversing the segment negates the
    /// integral. A zero-length segment gives zero.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit_real::ComplexBallPolynomial;
    ///
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let unit = Complex::new(Ball::new(Decimal::ONE, Decimal::ZERO)?, zero.clone());
    /// let f = ComplexBallPolynomial::new(&[unit, Complex::new(zero.clone(), zero)])?;
    /// let a = Complex::new(Decimal::ZERO, Decimal::ZERO);
    /// let b = Complex::new(Decimal::ONE, Decimal::ONE);
    /// // Integral of z dz from 0 to 1+i equals (1+i)²/2 = i.
    /// let integral = f.integral_between(&a, &b, 16)?;
    /// assert!(integral.contains(&Complex::new(Decimal::ZERO, Decimal::ONE)));
    /// # Ok::<(), numkit_real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] for nonfinite coordinates and
    /// [`RealError::Limit`] for precision outside 1 through 4096 digits.
    /// Propagates unrepresentable intermediate or final results.
    pub fn integral_between(
        &self,
        from: &Complex<Decimal>,
        to: &Complex<Decimal>,
        precision: usize,
    ) -> Result<Coefficient, RealError> {
        let mut out = context(precision, 0)?;
        for z in [from, to] {
            if !z.re.is_finite() || !z.im.is_finite() {
                return Err(RealError::Domain);
            }
        }
        let zero = real(Decimal::ZERO)?;
        let Some((constant, higher)) = self.coefficients.split_last() else {
            return Ok(zero);
        };
        if from == to {
            return Ok(zero);
        }
        let mut work = Context::new(precision + 24).map_err(|_| RealError::Limit)?;
        let a = endpoint(from)?;
        let b = endpoint(to)?;
        let displacement = b.sub_with(&a, &mut work)?;
        let mut average = constant.clone();
        if !higher.is_empty() {
            // Evaluate the symmetric average in the same order for either
            // orientation. The displacement alone accounts for direction.
            let (u, v) = if from.re < to.re || (from.re == to.re && from.im < to.im) {
                (&a, &b)
            } else {
                (&b, &a)
            };
            average = add_powers(average, higher, u, v, &mut work)?;
        }
        let integral = average.mul_with(&displacement, &mut work)?;
        Ok(integral.add_with(&zero, &mut out)?)
    }
}

fn endpoint(z: &Complex<Decimal>) -> Result<Coefficient, ConversionError> {
    Ok(Complex::new(
        Ball::new(z.re.clone(), Decimal::ZERO)?,
        Ball::new(z.im.clone(), Decimal::ZERO)?,
    ))
}

// Dₖ = vᵏ + u vᵏ⁻¹ + … + uᵏ. Pair neighboring powers so that the
// odd ones vanish exactly for opposite endpoints. The identities
// hold over the complex numbers without comparing magnitudes.
fn add_powers(
    mut total: Coefficient,
    higher: &[Coefficient],
    u: &Coefficient,
    v: &Coefficient,
    cx: &mut Context,
) -> Result<Coefficient, ConversionError> {
    let sum = u.add_with(v, cx)?;
    let mut geometric = real(Decimal::ONE)?;
    let mut power = geometric.clone();
    let mut terms = higher.iter().rev().peekable();
    let mut divisor = 2;
    while let Some(c) = terms.next() {
        let odd = sum.mul_with(&geometric, cx)?;
        total = accumulate(&total, c, &odd, divisor, cx)?;
        let Some(c) = terms.next() else {
            break;
        };
        power = power.mul_with(u, cx)?.mul_with(u, cx)?;
        let even = v.mul_with(&odd, cx)?.add_with(&power, cx)?;
        total = accumulate(&total, c, &even, divisor + 1, cx)?;
        if terms.peek().is_some() {
            geometric = geometric
                .mul_with(v, cx)?
                .mul_with(v, cx)?
                .add_with(&power, cx)?;
        }
        divisor += 2;
    }
    Ok(total)
}

fn accumulate(
    total: &Coefficient,
    coefficient: &Coefficient,
    sum: &Coefficient,
    divisor: usize,
    cx: &mut Context,
) -> Result<Coefficient, ConversionError> {
    let n = Ball::new(Decimal::from(divisor), Decimal::ZERO)?;
    let mean = Complex::new(sum.re.div_with(&n, cx)?, sum.im.div_with(&n, cx)?);
    total.add_with(&coefficient.mul_with(&mean, cx)?, cx)
}

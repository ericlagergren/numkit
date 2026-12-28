//! Signed integrals along segments and piecewise polynomial paths.

use super::{Coefficient, ComplexBallPolynomial, RealError, context, real};
use crate::{Ball, Complex, Context, ConversionError, Decimal, real::Bounds};

/// Most segments in one path.
const MAX_SEGMENTS: usize = 64;

impl ComplexBallPolynomial {
    /// Enclose the line integral of this polynomial times dz along
    /// the oriented straight segment between two exact decimal points.
    /// Each coefficient is fixed during integration and can take any
    /// value in its original box. Reversing the segment negates the
    /// integral. A zero-length segment gives zero.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit::real::ComplexBallPolynomial;
    ///
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let unit = Complex::new(Ball::new(Decimal::ONE, Decimal::ZERO)?, zero.clone());
    /// let f = ComplexBallPolynomial::new(&[unit, Complex::new(zero.clone(), zero)])?;
    /// let a = Complex::new(Decimal::ZERO, Decimal::ZERO);
    /// let b = Complex::new(Decimal::ONE, Decimal::ONE);
    /// // Integral of z dz from 0 to 1+i equals (1+i)²/2 = i.
    /// let integral = f.integral_between(&a, &b, 16)?;
    /// assert!(integral.contains(&Complex::new(Decimal::ZERO, Decimal::ONE)));
    /// # Ok::<(), numkit::real::RealError>(())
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
        if !finite(from) || !finite(to) {
            return Err(RealError::Domain);
        }
        let mut work = Context::new(precision + 24).map_err(|_| RealError::Limit)?;
        let value = self.segment(from, to, &mut work)?;
        Ok(value.add_with(&real(Decimal::ZERO)?, &mut out)?)
    }

    /// Enclose a piecewise polynomial line integral along an oriented
    /// polygonal path. Piece j is evaluated in the global coordinate z
    /// on the segment from vertex j to vertex j + 1. Each piece has
    /// independent coefficient choices fixed for that entire segment.
    ///
    /// Supply one more vertex than pieces, including for a path of
    /// length zero. Adjacent segments share their endpoint. Repeating
    /// a vertex gives a zero integral on that segment. The pieces can
    /// disagree at a join. Reverse both slices to reverse the integral.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit::real::ComplexBallPolynomial;
    ///
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let one = Ball::new(Decimal::ONE, Decimal::ZERO)?;
    /// let f = ComplexBallPolynomial::new(&[Complex::new(one, zero)])?;
    /// let g = ComplexBallPolynomial::new(&[])?;
    /// let a = Complex::new(Decimal::ZERO, Decimal::ZERO);
    /// let b = Complex::new(Decimal::ONE, Decimal::ZERO);
    /// // Travel from 0 to 1 with f = 1, then return with g = 0.
    /// let vertices = [a.clone(), b.clone(), a];
    /// let value = ComplexBallPolynomial::integral_along(&vertices, &[f, g], 16)?;
    /// assert!(value.contains(&b));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] for precision outside 1 through 4096
    /// digits, more than 64 pieces or more than 65 vertices. Returns
    /// [`RealError::Domain`] for inconsistent lengths or nonfinite
    /// coordinates. Arithmetic limits propagate.
    pub fn integral_along(
        vertices: &[Complex<Decimal>],
        pieces: &[Self],
        precision: usize,
    ) -> Result<Coefficient, RealError> {
        let mut out = context(precision, 0)?;
        if pieces.len() > MAX_SEGMENTS || vertices.len() > MAX_SEGMENTS + 1 {
            return Err(RealError::Limit);
        }
        if vertices.len() != pieces.len() + 1 || !vertices.iter().all(finite) {
            return Err(RealError::Domain);
        }
        let mut work = Context::new(precision + 24).map_err(|_| RealError::Limit)?;
        let mut re = Bounds::singleton(Decimal::ZERO)?;
        let mut im = re.clone();
        let edges = vertices.iter().zip(vertices.iter().skip(1));
        for (piece, (from, to)) in pieces.iter().zip(edges) {
            let value = piece.segment(from, to, &mut work)?;
            let x = value.re.interval_with(&mut work)?;
            let y = value.im.interval_with(&mut work)?;
            re = re.add_with(&x, &mut work)?;
            im = im.add_with(&y, &mut work)?;
        }
        Ok(Complex::new(
            Ball::from_interval_with(re, &mut out)?,
            Ball::from_interval_with(im, &mut out)?,
        ))
    }

    /// Integrate along one segment.
    fn segment(
        &self,
        from: &Complex<Decimal>,
        to: &Complex<Decimal>,
        work: &mut Context,
    ) -> Result<Coefficient, ConversionError> {
        let Some((constant, higher)) = self.coefficients.split_last() else {
            return real(Decimal::ZERO);
        };
        if from == to {
            return real(Decimal::ZERO);
        }
        let a = endpoint(from)?;
        let b = endpoint(to)?;
        let displacement = b.sub_with(&a, work)?;
        let mut average = constant.clone();
        if !higher.is_empty() {
            // Evaluate the symmetric average in the same order for either
            // orientation. The displacement alone accounts for direction.
            let (u, v) = if from.re < to.re || (from.re == to.re && from.im < to.im) {
                (&a, &b)
            } else {
                (&b, &a)
            };
            average = add_powers(average, higher, u, v, work)?;
        }
        average.mul_with(&displacement, work)
    }
}

/// Whether both components are finite.
const fn finite(z: &Complex<Decimal>) -> bool {
    z.re.is_finite() && z.im.is_finite()
}

/// A coefficient holding exactly `z`.
fn endpoint(z: &Complex<Decimal>) -> Result<Coefficient, ConversionError> {
    Ok(Complex::new(
        Ball::new(z.re.clone(), Decimal::ZERO)?,
        Ball::new(z.im.clone(), Decimal::ZERO)?,
    ))
}

/// Add the endpoint averages of the powers above the constant.
/// Dₖ = vᵏ + u vᵏ⁻¹ + … + uᵏ. Pair neighboring powers so that the
/// odd ones vanish exactly for opposite endpoints. The identities
/// hold over the complex numbers without comparing magnitudes.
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

/// Add `coefficient` × `sum` / `divisor` to `total`.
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

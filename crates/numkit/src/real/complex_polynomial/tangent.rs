//! Tangent quotients on complex disks with certified nonzero denominators.

use super::{
    Coefficient, ComplexBallPolynomial, RealError, context,
    guarded::{modulus, variation},
    is_zero,
};
use crate::{Context, Decimal, real::Bounds};

/// The two tangents, each the quotient of a pair.
enum Pair {
    /// sin(P)/cos(P).
    Circular,
    /// sinh(P)/cosh(P).
    Hyperbolic,
}

impl ComplexBallPolynomial {
    /// Enclose the Taylor coefficients of tan(P) about zero, in radians,
    /// through degree `order`. For a bound on the omitted terms, use
    /// [`Self::truncated_tan_on`].
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Unresolved`] if the constant cosine box
    /// contains zero. Propagates the precision, order, reduction and
    /// arithmetic limits of [`Self::sin_cos_series_at`] and series division.
    pub fn tan_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        Ok(self.tangent(Pair::Circular, order, None, precision)?.0)
    }

    /// Enclose the Taylor coefficients of tanh(P) about zero through
    /// degree `order`. Use [`Self::truncated_tanh_on`] for the tail.
    ///
    /// # Errors
    ///
    /// As for [`Self::tan_series_at`], using [`Self::sinh_cosh_series_at`]
    /// and the hyperbolic cosine box in the denominator.
    pub fn tanh_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        Ok(self.tangent(Pair::Hyperbolic, order, None, precision)?.0)
    }

    /// Enclose the Taylor coefficients of tan(P) in radians through
    /// degree `order` and bound the modulus of its analytic tail over
    /// the closed complex `domain`. For each input realization the
    /// bound applies to the corresponding exact Taylor prefix. Enlarge
    /// both components of the returned polynomial's image on any sub-box
    /// of the original domain by the full bound.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit::real::{ComplexBallPolynomial, RealError};
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let point = |x| Ok::<_, RealError>(Complex::new(Ball::new(x, Decimal::ZERO)?, zero.clone()));
    /// let z = ComplexBallPolynomial::new(&[point(Decimal::ONE)?, point(Decimal::ZERO)?])?;
    /// let (_, tail) = z.truncated_tan_on(5, &point(Decimal::new(1, 1))?, 16)?;
    /// assert!(tail > Decimal::ZERO && tail < Decimal::new(1, 6));
    /// let beyond = point(Decimal::from(2))?;
    /// assert_eq!(z.truncated_tan_on(5, &beyond, 16), Err(RealError::Unresolved));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Unresolved`] if a disk centered at zero
    /// covering the domain cannot be certified free of poles. Even a
    /// point away from a pole can fail this test. Propagates bounds
    /// from [`Self::truncated_sin_cos_on`] and [`Self::tan_series_at`],
    /// including orders above 64 or unsupported precision.
    pub fn truncated_tan_on(
        &self,
        order: usize,
        domain: &Coefficient,
        precision: usize,
    ) -> Result<(Self, Decimal), RealError> {
        self.tangent(Pair::Circular, order, Some(domain), precision)
    }

    /// Return the prefix of tanh(P) and a uniform modulus bound on the
    /// omitted terms. Apply the bound as in [`Self::truncated_tan_on`].
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Unresolved`] when the disk test cannot
    /// exclude a zero of cosh(P). Propagates [`Self::tanh_series_at`],
    /// [`Self::truncated_sinh_cosh_on`] and arithmetic failures.
    pub fn truncated_tanh_on(
        &self,
        order: usize,
        domain: &Coefficient,
        precision: usize,
    ) -> Result<(Self, Decimal), RealError> {
        self.tangent(Pair::Hyperbolic, order, Some(domain), precision)
    }

    /// Coefficients through `order`, and a tail bound if a domain is given.
    fn tangent(
        &self,
        pair: Pair,
        order: usize,
        domain: Option<&Coefficient>,
        precision: usize,
    ) -> Result<(Self, Decimal), RealError> {
        let mut out = context(precision, order)?;
        let work = super::guarded_context::<Context>(precision, 24)?.precision();
        let (s, c, tail) = if let Some(z) = domain {
            match pair {
                Pair::Circular => self.truncated_sin_cos_on(order, z, work)?,
                Pair::Hyperbolic => self.truncated_sinh_cosh_on(order, z, work)?,
            }
        } else {
            let (s, c) = match pair {
                Pair::Circular => self.sin_cos_series_at(order, work)?,
                Pair::Hyperbolic => self.sinh_cosh_series_at(order, work)?,
            };
            (s, c, Decimal::ZERO)
        };
        if c.coefficients.last().is_none_or(|z| z.contains_zero()) {
            return Err(RealError::Unresolved);
        }
        let inverse = c.recip_series_at(order, work)?;
        let t = s.mul_truncated_at(&inverse, order, work)?;
        let bound = match domain {
            Some(z) if self.degree_bound() > 0 && !is_zero(z) => {
                remainder(&t, &c, tail, order, z, &mut out)?
            }
            _ => Decimal::ZERO,
        };
        // Recenter each coefficient at the requested output precision.
        Ok((t.add_at(&Self::new(&[])?, precision)?, bound))
    }
}

/// Bound the omitted terms of T = S/C over the disk that covers `domain`.
/// For every exact realization, S − TC has no terms through degree n.
/// The numerator of the analytic error is εs − T εc − (TC)_{>n}.
fn remainder(
    t: &ComplexBallPolynomial,
    c: &ComplexBallPolynomial,
    tail: Decimal,
    order: usize,
    domain: &Coefficient,
    out: &mut Context,
) -> Result<Decimal, RealError> {
    let cx = &mut super::guarded_context::<Context>(out.precision(), 24)?;
    let r = modulus(domain, cx)?;
    let b = Bounds::singleton(tail)?;
    let cosine = variation(c, &r, cx)?;
    let constant = c.coefficients.last().ok_or(RealError::Unresolved)?;
    let mut gap = modulus(constant, cx)?.sub_with(&b, cx)?;
    for term in &cosine {
        gap = gap.sub_with(term, cx)?;
    }
    if gap.as_bounds().0 <= &Decimal::ZERO {
        return Err(RealError::Unresolved);
    }

    let mut sum = b.clone();
    if let Some(t0) = t.coefficients.last() {
        sum = modulus(t0, cx)?.mul_add_with(&b, &sum, cx)?;
    }
    // At i = 1..n, weight covers B + Σ_{j>n−i} |Cⱼ| rʲ.
    // variation starts at power one, including interior zero terms.
    let mut weight = b;
    for (a, index) in variation(t, &r, cx)?.iter().zip((0..order).rev()) {
        if let Some(term) = cosine.get(index) {
            weight = weight.add_with(term, cx)?;
        }
        sum = a.mul_add_with(&weight, &sum, cx)?;
    }
    Ok(sum.div_with(&gap, out)?.into_bounds().1)
}

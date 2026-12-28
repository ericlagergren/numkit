//! Principal square root and reciprocal square root on cut-free disks.

use alloc::{vec, vec::Vec};

use super::{
    Coefficient, ComplexBallPolynomial, RealError, context,
    formal::off_cut,
    guarded::{cut_distance, modulus, variation},
    is_zero, real,
};
use crate::{Context, Decimal, real::Bounds};

/// The two square root functions.
#[derive(Clone, Copy)]
enum Root {
    /// √P.
    Direct,
    /// 1/√P.
    Reciprocal,
}

impl ComplexBallPolynomial {
    /// Enclose the Taylor coefficients of the principal square root
    /// of P about zero through degree `order`. For an analytic tail
    /// bound use [`Self::truncated_sqrt_on`].
    ///
    /// # Errors
    ///
    /// Requires a constant box disjoint from the closed nonpositive
    /// real axis, even at order zero. Returns [`RealError::Domain`] for
    /// a box entirely on this cut, [`RealError::Unresolved`] for partial
    /// contact and [`RealError::Limit`] for an order above 64 or precision
    /// outside 1 through 4096. Propagates unrepresentable bounds.
    pub fn sqrt_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        Ok(self.root(Root::Direct, order, None, precision)?.0)
    }

    /// Enclose the Taylor coefficients of the reciprocal of the
    /// principal square root through degree `order`. For a bound on
    /// omitted terms use [`Self::truncated_recip_sqrt_on`].
    ///
    /// # Errors
    ///
    /// As for [`Self::sqrt_series_at`]. An initial root enclosure
    /// containing zero gives [`RealError::Unresolved`].
    pub fn recip_sqrt_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        Ok(self.root(Root::Reciprocal, order, None, precision)?.0)
    }

    /// Return [`Self::sqrt_series_at`] and a uniform upper bound on the
    /// modulus of the omitted terms on the closed complex `domain`.
    /// For each input realization the bound applies to the corresponding
    /// exact Taylor prefix. Enlarge both components of the polynomial
    /// image on any sub-box of the original domain by the full bound.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit::real::{ComplexBallPolynomial, RealError};
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let one = Complex::new(Ball::new(Decimal::ONE, Decimal::ZERO)?, zero.clone());
    /// let f = ComplexBallPolynomial::new(&[one.clone(), one])?;
    /// let z = Complex::new(Ball::new(Decimal::new(1, 1), Decimal::ZERO)?, zero);
    /// let (_, tail) = f.truncated_sqrt_on(3, &z, 16)?;
    /// assert!(tail > Decimal::ZERO && tail < Decimal::new(1, 5));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Propagates [`Self::sqrt_series_at`] and arithmetic failures.
    /// Returns [`RealError::Unresolved`] if the disk test cannot exclude
    /// the cut. The disk is centered at zero and covers the domain, so
    /// a single point with a safe value can still fail this test.
    pub fn truncated_sqrt_on(
        &self,
        order: usize,
        domain: &Coefficient,
        precision: usize,
    ) -> Result<(Self, Decimal), RealError> {
        self.root(Root::Direct, order, Some(domain), precision)
    }

    /// Return [`Self::recip_sqrt_series_at`] and a uniform upper bound
    /// on the modulus of the omitted terms. Apply the bound as in
    /// [`Self::truncated_sqrt_on`].
    ///
    /// # Errors
    ///
    /// Propagates [`Self::recip_sqrt_series_at`] and arithmetic failures.
    /// An inconclusive disk test gives [`RealError::Unresolved`].
    pub fn truncated_recip_sqrt_on(
        &self,
        order: usize,
        domain: &Coefficient,
        precision: usize,
    ) -> Result<(Self, Decimal), RealError> {
        self.root(Root::Reciprocal, order, Some(domain), precision)
    }

    /// Coefficients through `order`, and a tail bound if a domain is given.
    fn root(
        &self,
        root: Root,
        order: usize,
        domain: Option<&Coefficient>,
        precision: usize,
    ) -> Result<(Self, Decimal), RealError> {
        let mut out = context(precision, order)?;
        let cx = &mut Context::new(precision + 24).map_err(|_| RealError::Limit)?;
        let mut coefficients = self.coefficients.iter().rev();
        let constant = coefficients.next().ok_or(RealError::Domain)?;
        off_cut(constant)?;
        let initial = constant.sqrt_with(cx)?;
        let mut q = vec![match root {
            Root::Direct => initial,
            Root::Reciprocal if initial.contains_zero() => return Err(RealError::Unresolved),
            Root::Reciprocal => real(Decimal::ONE)?.div_with(&initial, cx)?,
        }];
        // 2P F′ = σ P′ F. Divide the nonconstant inputs by P(0) once.
        let a = coefficients
            .take(order)
            .map(|v| v.div_with(constant, cx))
            .collect::<Result<Vec<_>, _>>()?;
        if !a.is_empty() {
            for k in 1..=order {
                let mut sum = real(Decimal::ZERO)?;
                for (m, (ai, qj)) in a.iter().zip(q.iter().rev()).enumerate() {
                    let i = m + 1;
                    let weight = root.weight(i, k - i);
                    if weight != 0 && !is_zero(ai) && !is_zero(qj) {
                        let term = ai
                            .mul_with(qj, cx)?
                            .mul_with(&real(Decimal::from(weight))?, cx)?;
                        sum = sum.add_with(&term, cx)?;
                    }
                }
                q.push(sum.div_with(&real(Decimal::from(2 * k))?, cx)?);
            }
        }
        q.reverse();
        let prefix = Self::normalized(q);
        let bound = match domain {
            Some(z) if self.degree_bound() > 0 && !is_zero(z) => {
                root.remainder(self, &prefix, order, z, &mut out)?
            }
            _ => Decimal::ZERO,
        };
        Ok((prefix.add_at(&Self::new(&[])?, precision)?, bound))
    }
}

impl Root {
    /// Coefficient weight of aᵢ qⱼ in σP′Q − 2PQ′.
    const fn weight(self, i: usize, j: usize) -> i32 {
        let slope = match self {
            Self::Direct => i as i32,
            Self::Reciprocal => -(i as i32),
        };
        slope - 2 * j as i32
    }

    /// Bound the omitted terms over the disk that covers `domain`.
    fn remainder(
        self,
        p: &ComplexBallPolynomial,
        q: &ComplexBallPolynomial,
        order: usize,
        domain: &Coefficient,
        out: &mut Context,
    ) -> Result<Decimal, RealError> {
        let cx = &mut Context::new(out.precision() + 24).map_err(|_| RealError::Limit)?;
        let r = modulus(domain, cx)?;
        let inputs = variation(p, &r, cx)?;
        let constant = p.coefficients.last().ok_or(RealError::Domain)?;
        let mut gap = cut_distance(constant, cx)?;
        let mut radial = modulus(constant, cx)?;
        let mut change = Bounds::singleton(Decimal::ZERO)?;
        for term in &inputs {
            gap = gap.sub_with(term, cx)?;
            radial = radial.sub_with(term, cx)?;
            change = change.add_with(term, cx)?;
        }
        if gap.as_bounds().0 <= &Decimal::ZERO {
            return Err(RealError::Unresolved);
        }
        // Both are lower bounds on |P|. Near the cut the radial one
        // can be much stronger than the distance to the cut.
        let distance = gap.into_bounds().0;
        let radial = radial.into_bounds().0;
        let lower = Bounds::singleton(if radial > distance { radial } else { distance })?;
        let mut retained = vec![modulus(
            q.coefficients.last().ok_or(RealError::Unresolved)?,
            cx,
        )?];
        retained.extend(variation(q, &r, cx)?);
        let mut sum = Bounds::singleton(Decimal::ZERO)?;
        for (k, a) in inputs.iter().enumerate() {
            let i = k + 1;
            let first = (order + 1).saturating_sub(i);
            for (j, b) in retained.iter().enumerate().skip(first) {
                let weight = self.weight(i, j).unsigned_abs();
                if weight != 0 {
                    // Integrating along t ↦ tz supplies 1/(i+j).
                    let factor = Bounds::singleton(Decimal::from(weight))?;
                    let divisor = Bounds::singleton(Decimal::from(2 * (i + j)))?;
                    let ratio = factor.div_with(&divisor, cx)?;
                    sum = a.mul_with(b, cx)?.mul_add_with(&ratio, &sum, cx)?;
                }
            }
        }
        // Bound |F(z)/(P(tz) F(tz))| in the integrated relative error.
        // For σ = −1 this is ≤ 1/L. For σ = 1 there is an additional
        // factor sqrt(|P(z)/P(tz)|), bounded using |P(z)−P(tz)| ≤ V.
        if matches!(self, Self::Direct) {
            let v = Bounds::singleton(change.into_bounds().1)?;
            let one = Bounds::singleton(Decimal::ONE)?;
            let factor = one.add_with(&v.div_with(&lower, cx)?, cx)?.sqrt_with(cx)?;
            sum = sum.mul_with(&factor, cx)?;
        }
        Ok(sum.div_with(&lower, out)?.into_bounds().1)
    }
}

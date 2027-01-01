//! Inverse tangent prefixes by differentiation with two logarithmic tail bounds.

use alloc::{vec, vec::Vec};

use super::{
    Coefficient, ComplexBallPolynomial, RealError, context, formal::off_cut, is_zero, real,
};
use crate::{
    Ball, Context, Decimal, Small,
    real::{
        Bounds, ComplexBoxLog, LogRange,
        complex_hyperbolic::{clockwise, counterclockwise},
    },
};

/// The two inverse tangents.
#[derive(Clone, Copy)]
enum Function {
    /// Inverse tangent.
    Circular,
    /// Inverse hyperbolic tangent.
    Hyperbolic,
}

impl ComplexBallPolynomial {
    /// Enclose the Taylor coefficients of the principal inverse tangent
    /// in radians through degree `order`. The constant box must avoid
    /// both closed imaginary rays from ±i away from zero, even at order
    /// zero. For a tail bound use [`Self::truncated_atan_on`].
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Domain`] when a shifted box lies entirely
    /// on the logarithm cut, [`RealError::Unresolved`] for partial
    /// contact, and [`RealError::Limit`] for orders above 64 or unsupported precision.
    /// Propagates logarithm and arithmetic limits.
    pub fn atan_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        Ok(self
            .inverse_tangent(Function::Circular, order, None, precision)?
            .0)
    }

    /// Enclose the Taylor coefficients of the principal inverse hyperbolic
    /// tangent through degree `order`. The constant box must avoid both
    /// closed real rays from ±1 away from zero, even at order zero.
    ///
    /// # Errors
    ///
    /// As for [`Self::atan_series_at`], with the real cuts instead.
    pub fn atanh_series_at(&self, order: usize, precision: usize) -> Result<Self, RealError> {
        Ok(self
            .inverse_tangent(Function::Hyperbolic, order, None, precision)?
            .0)
    }

    /// Return [`Self::atan_series_at`] and a uniform modulus bound on
    /// the analytic tail over the closed complex `domain`. The bound
    /// applies to the exact Taylor prefix for each choice of coefficients.
    /// Enlarge both components of the returned polynomial image on any
    /// sub-box of the original domain by the full bound.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal};
    /// use numkit::real::{ComplexBallPolynomial, RealError};
    /// let zero = Ball::new(Decimal::ZERO, Decimal::ZERO)?;
    /// let one = Complex::new(Ball::new(Decimal::ONE, Decimal::ZERO)?, zero.clone());
    /// let z = ComplexBallPolynomial::new(&[one.clone(), Complex::new(zero.clone(), zero.clone())])?;
    /// let point = Complex::new(Ball::new(Decimal::new(1, 1), Decimal::ZERO)?, zero);
    /// let (_, b) = z.truncated_atan_on(3, &point, 16)?;
    /// assert!(b > Decimal::ZERO && b < Decimal::new(1, 4));
    /// // The covering disk of 1 contains ±i.
    /// assert_eq!(z.truncated_atan_on(3, &one, 16), Err(RealError::Unresolved));
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Unresolved`] if a disk centered at zero
    /// covering the domain cannot be certified free of both cuts.
    /// Propagates [`Self::atan_series_at`] and [`Self::truncated_ln_on`]
    /// failures, including unrepresentable bounds.
    pub fn truncated_atan_on(
        &self,
        order: usize,
        domain: &Coefficient,
        precision: usize,
    ) -> Result<(Self, Decimal), RealError> {
        self.inverse_tangent(Function::Circular, order, Some(domain), precision)
    }

    /// Return [`Self::atanh_series_at`] and a uniform modulus bound on
    /// the omitted terms. Apply the bound as in [`Self::truncated_atan_on`].
    ///
    /// # Errors
    ///
    /// As for [`Self::truncated_atan_on`], with the real cuts instead.
    pub fn truncated_atanh_on(
        &self,
        order: usize,
        domain: &Coefficient,
        precision: usize,
    ) -> Result<(Self, Decimal), RealError> {
        self.inverse_tangent(Function::Hyperbolic, order, Some(domain), precision)
    }

    /// Coefficients through `order`, and a tail bound if a domain is given.
    fn inverse_tangent(
        &self,
        function: Function,
        order: usize,
        domain: Option<&Coefficient>,
        precision: usize,
    ) -> Result<(Self, Decimal), RealError> {
        let mut out = context(precision, order)?;
        let cx = &mut super::guarded_context::<Context>(precision, 24)?;
        let digits = cx.precision();
        // atan(P) = −i atanh(iP). All input terms matter for the tail.
        let rotated;
        let w = match function {
            Function::Circular => {
                rotated =
                    Self::normalized(self.coefficients.iter().map(counterclockwise).collect());
                &rotated
            }
            Function::Hyperbolic => self,
        };
        let mut q = w.inverse_prefix(order, precision, cx)?;
        let tail = match domain {
            Some(z) if w.degree_bound() > 0 && !is_zero(z) => {
                let one = Self::new(&[real(Decimal::ONE)?])?;
                let plus = one.add_at(w, digits)?;
                let minus = one.sub_at(w, digits)?;
                let a = plus.truncated_ln_on(order, z, digits)?.1;
                let b = minus.truncated_ln_on(order, z, digits)?.1;
                let sum = Bounds::singleton(a)?.add_with(&Bounds::singleton(b)?, cx)?;
                let half = Bounds::singleton(Decimal::new(5, 1))?;
                sum.mul_with(&half, &mut out)?.into_bounds().1
            }
            _ => Decimal::ZERO,
        };
        if matches!(function, Function::Circular) {
            q.coefficients = q.coefficients.into_iter().map(clockwise).collect();
        }
        Ok((q.add_at(&Self::new(&[])?, precision)?, tail))
    }

    /// Coefficients of F = atanh(W) through `order`.
    /// (1 − W²)F′ = W′. Divide by 1+W₀ and 1−W₀ separately, so
    /// overestimation in W₀² cannot introduce a spurious pole.
    fn inverse_prefix(
        &self,
        order: usize,
        precision: usize,
        cx: &mut Context,
    ) -> Result<Self, RealError> {
        let zero = real(Decimal::ZERO)?;
        let c = self.coefficients.last().unwrap_or(&zero);
        let (initial, plus, minus) = start(c, precision, cx)?;
        let mut terms = vec![initial];
        if order > 0 && self.degree_bound() > 0 {
            let square = self.mul_truncated_at(self, order - 1, cx.precision())?;
            let mut derivative = Vec::with_capacity(order);
            for k in 0..order {
                let factor = real(Decimal::from(k + 1))?;
                let input = self.coefficients.iter().nth_back(k + 1).unwrap_or(&zero);
                let mut term = input.mul_with(&factor, cx)?;
                let tail = square.coefficients.iter().rev().skip(1);
                for (a, b) in tail.zip(derivative.iter().rev()) {
                    if !is_zero(a) && !is_zero(b) {
                        term = term.add_with(&a.mul_with(b, cx)?, cx)?;
                    }
                }
                let value = term.div_with(&plus, cx)?.div_with(&minus, cx)?;
                terms.push(value.div_with(&factor, cx)?);
                derivative.push(value);
            }
        }
        terms.reverse();
        Ok(Self::normalized(terms))
    }
}

/// Return atanh(c) and the same two shifted constants for division.
/// Shift the centers directly before rounding, preserving a singleton's
/// separation from ±1 even when it is smaller than one unit there.
fn start(
    c: &Coefficient,
    precision: usize,
    cx: &mut Context,
) -> Result<(Coefficient, Coefficient, Coefficient), RealError> {
    let scale = precision
        .checked_add(2)
        .ok_or(RealError::Limit)?
        .div_ceil(2);
    let scale = i64::try_from(scale).map_err(|_| RealError::Limit)?;
    let threshold = Decimal::raw(false, Small(1), -scale);
    let parts = [c.re.center(), c.re.radius(), c.im.center(), c.im.radius()];
    let tiny = parts.iter().all(|v| v.abs() <= threshold);
    let extra = if tiny {
        0
    } else {
        // Allow for digits lost in the shifts for small constants.
        let adjusted = parts
            .into_iter()
            .filter(|x| !x.is_zero())
            .map(Decimal::adjusted)
            .max()
            .unwrap_or(0);
        usize::try_from(adjusted.min(0).unsigned_abs()).map_err(|_| RealError::Limit)?
    };
    let mut work = super::guarded_context::<Context>(cx.precision(), extra)?;
    let digits = work.precision();
    let one = real(Decimal::ONE)?;
    let plus = one.add_with(c, &mut work)?;
    let minus = one.sub_with(c, &mut work)?;
    off_cut(&plus)?;
    off_cut(&minus)?;
    let initial = if tiny {
        // If |w|² ≤ 8τ², then |atanh′(w) − 1| ≤ 16τ².
        // Integrate horizontally from the imaginary axis for Re, and
        // vertically from the real axis for Im. Both components keep
        // their own scale despite the cancellation in log(1±w).
        let twice = scale.checked_mul(2).ok_or(RealError::Limit)?;
        let factor = Ball::new(Decimal::ONE, Decimal::raw(false, Small(16), -twice))?;
        Coefficient::new(c.re.mul_with(&factor, cx)?, c.im.mul_with(&factor, cx)?)
    } else {
        let (LogRange::Single(a), LogRange::Single(b)) =
            (plus.ln_at(digits)?, minus.ln_at(digits)?)
        else {
            return Err(RealError::Unresolved);
        };
        let half = Bounds::singleton(Decimal::new(5, 1))?;
        let mut difference = |x: Bounds, y: Bounds| {
            let range = x.sub_with(&y, &mut work)?.mul_with(&half, &mut work)?;
            Ball::from_interval_with(range, cx)
        };
        Coefficient::new(difference(a.re, b.re)?, difference(a.im, b.im)?)
    };
    Ok((initial, plus, minus))
}

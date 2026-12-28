//! Refinement with a lower bound on root variation over the family.

use super::{Bracket, Search, inconclusive};
use crate::{
    ConversionError, Decimal, Rounding,
    real::{BallPolynomial, Bounds, NewtonOutcome, RealError, polynomial::context},
};

/// Why refinement of a certified simple root stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BallRefinementStop {
    /// The enclosure width is at most the requested tolerance.
    Tolerance,
    /// The root spread alone provably exceeds the requested tolerance.
    Uncertainty,
    /// The enclosure stopped shrinking at this precision.
    Stalled,
    /// All allowed Newton steps were used.
    Limit,
    /// A range or arithmetic work limit prevented further contraction.
    WorkLimit,
}

/// Uniform certificate for a simple root of a ball polynomial family.
#[derive(Debug, Clone, PartialEq)]
#[must_use]
pub struct BallRootRefinement {
    /// Each polynomial has exactly one simple root in the original domain.
    /// It lies in this subinterval.
    pub bounds: Bounds,
    /// Lower bound on the width of any interval covering all those roots.
    /// Zero does not imply that the root is independent of the coefficients.
    pub minimum_width: Decimal,
    /// Upper bound on the width of [`Self::bounds`].
    pub width: Decimal,
    /// Newton steps attempted, including any last inconclusive step.
    pub steps: u32,
    /// Whether the tolerance was met, impossible, or undecided.
    pub stop: BallRefinementStop,
}

impl BallPolynomial {
    /// Certify and refine one simple real root per polynomial in `domain`.
    ///
    /// Recheck the domain even if it came from [`Self::isolate_roots_at`].
    /// An initial derivative bound must exclude zero. Exact endpoint roots
    /// and sign brackets cost no Newton steps, even with a zero budget.
    /// Otherwise a Newton existence proof must fit within `max_steps`.
    /// Every step retains all possible roots in a nested interval.
    ///
    /// [`BallRefinementStop::Uncertainty`] proves that no common enclosure
    /// can attain the requested absolute width. Check [`BallRootRefinement::steps`]
    /// for the actual work. Refinement keeps trying to narrow the enclosure
    /// even when the requested width is impossible. At degree d, the initial
    /// pass and each step use O((d+1)²) interval operations.
    ///
    /// ```
    /// use numkit::{Ball, Decimal};
    /// use numkit::real::{BallPolynomial, BallRefinementStop, Bounds};
    ///
    /// // 2x + c with c in [−1, 1]. The possible roots fill [−0.5, 0.5].
    /// let p = BallPolynomial::new(&[
    ///     Ball::new(Decimal::from(2), Decimal::ZERO)?,
    ///     Ball::new(Decimal::ZERO, Decimal::ONE)?,
    /// ])?;
    /// let domain = Bounds::new(-Decimal::ONE, Decimal::ONE)?;
    /// let report = p.refine_simple_root_at(&domain, 16, &Decimal::ZERO, 8)?;
    /// assert_eq!(report.stop, BallRefinementStop::Uncertainty);
    /// assert_eq!(report.minimum_width, Decimal::ONE);
    /// assert_eq!(report.width, Decimal::ONE);
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects precision outside 1 through 4096 or negative or nonfinite
    /// tolerance. Returns [`RealError::Domain`] on proved exclusion and
    /// [`RealError::Unresolved`] without a uniform simple-root certificate.
    /// Propagates arithmetic failures in certification or width evaluation.
    pub fn refine_simple_root_at(
        &self,
        domain: &Bounds,
        precision: usize,
        tolerance: &Decimal,
        max_steps: u32,
    ) -> Result<BallRootRefinement, RealError> {
        let cx = context(precision, 0)?;
        if !tolerance.is_finite() {
            return Err(ConversionError::NonFinite.into());
        }
        if *tolerance < Decimal::ZERO {
            return Err(ConversionError::Invalid.into());
        }
        let search = Search { p: self, cx };
        search.refine(domain, tolerance, max_steps)
    }
}

impl Search<'_> {
    /// Retain all earlier proofs while contracting. The original function
    /// range remains valid on each smaller box. Intersect derivative bounds
    /// to keep the original strict sign even if a later bound is wider.
    fn refine(
        &self,
        domain: &Bounds,
        tolerance: &Decimal,
        max_steps: u32,
    ) -> Result<BallRootRefinement, RealError> {
        let range = self.range(domain, false)?;
        if !range.contains_zero() {
            return Err(RealError::Domain);
        }
        let mut slope = self.range(domain, true)?;
        if slope.contains_zero() {
            return Err(RealError::Unresolved);
        }
        let (mut x, mut certified) = match self.bracket(domain, &slope)? {
            Bracket::Excluded => return Err(RealError::Domain),
            Bracket::Exact(point) => (point, true),
            Bracket::Uniform => (domain.clone(), true),
            Bracket::Unknown => (domain.clone(), false),
        };

        let mut cx = self.cx;
        let mut steps = 0;
        let mut stop = loop {
            if certified {
                match x.width_with(&mut cx) {
                    Ok(w) if w <= *tolerance => break BallRefinementStop::Tolerance,
                    // A later contraction can make a large width representable.
                    Ok(_) | Err(ConversionError::Range) => {}
                    Err(e) => return Err(e.into()),
                }
            }
            if steps == max_steps {
                break BallRefinementStop::Limit;
            }
            steps += 1;
            if steps > 1 {
                let current = match self.range(&x, true) {
                    Ok(y) => y,
                    Err(e) if certified && inconclusive(e) => break BallRefinementStop::WorkLimit,
                    Err(e) => return Err(e),
                };
                slope = slope
                    .intersection(current)
                    .ok_or(ConversionError::Invalid)?;
            }
            let next = match self.contract(&x, &range, &slope) {
                Ok(NewtonOutcome::Certified(y)) => {
                    certified = true;
                    y
                }
                Ok(NewtonOutcome::Unresolved(y)) => y,
                Ok(NewtonOutcome::Excluded) if certified => {
                    return Err(ConversionError::Invalid.into());
                }
                Ok(NewtonOutcome::Excluded) => return Err(RealError::Domain),
                Err(e) if certified && inconclusive(e) => break BallRefinementStop::WorkLimit,
                Err(e) => return Err(e),
            };
            if x == next {
                break BallRefinementStop::Stalled;
            }
            x = next;
        };
        if !certified {
            return Err(RealError::Unresolved);
        }
        let width = x.width_with(&mut cx)?;
        let minimum_width = self.spread(&x, &slope)?;
        // Both operands of this check are representable at p digits.
        // The lower bound must fit even the downward-rounded width.
        let (lo, hi) = x.as_bounds();
        let down = cx.with_rounding(Rounding::Floor).sub(hi, lo);
        if !down.is_finite() || minimum_width < Decimal::ZERO || minimum_width > down {
            return Err(ConversionError::Invalid.into());
        }
        if width <= *tolerance {
            stop = BallRefinementStop::Tolerance;
        } else if minimum_width > *tolerance {
            stop = BallRefinementStop::Uncertainty;
        }
        Ok(BallRootRefinement {
            bounds: x,
            width,
            minimum_width,
            steps,
            stop,
        })
    }

    /// For h = min |x| on X and L ≥ max |P′|, the two opposite extreme
    /// coefficient choices differ by at least 2 Σ rᵢ hⁱ at a root of one.
    /// Their roots therefore differ by at least this amount divided by L.
    /// On a box spanning zero vary only the constant coefficient.
    fn spread(&self, x: &Bounds, slope: &Bounds) -> Result<Decimal, RealError> {
        let (a, b) = x.as_bounds();
        let h = if a > &Decimal::ZERO {
            a.clone()
        } else if b < &Decimal::ZERO {
            -b
        } else {
            Decimal::ZERO
        };
        let (lo, hi) = slope.as_bounds();
        let limit = if lo > &Decimal::ZERO { hi.clone() } else { -lo };
        let mut down = self.cx.with_rounding(Rounding::Floor);
        let mut value = Decimal::ZERO;
        for c in self.p.coefficients() {
            value = down.fma(&value, &h, c.radius());
        }
        let twice = down.add(&value, &value);
        let spread = down.div(&twice, &limit);
        if !spread.is_finite() {
            return Err(ConversionError::Range.into());
        }
        Ok(spread)
    }
}

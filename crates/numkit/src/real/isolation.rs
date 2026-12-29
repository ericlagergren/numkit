//! Bounded real root isolation for independent polynomial coefficients.
use alloc::{collections::VecDeque, vec::Vec};

use crate::{
    Context, ConversionError, Decimal,
    real::{
        BallPolynomial, Bounds, NewtonOutcome, RealError, RealSet, SetImage, interval_newton,
        newton::midpoint, polynomial::context,
    },
};

mod refinement;
pub use refinement::{BallRefinementStop, BallRootRefinement};

/// A cover of all possible real roots in one closed interval.
///
/// Fix any choice of coefficients in the input balls. Each simple box
/// then contains exactly one root, with nonzero derivative. Every other
/// root lies in an unresolved box. Both lists are ordered by increasing
/// lower endpoint. All boxes are disjoint, even across the two lists.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct BallRootIsolation {
    /// One simple root per polynomial per box. Its position may vary.
    pub simple: Vec<Bounds>,
    /// Candidates with no root count guarantee. Includes unvisited boxes.
    pub unresolved: Vec<Bounds>,
    /// Number of boxes taken from the search queue.
    pub visited: u32,
    /// True if the node budget left boxes unvisited.
    pub exhausted: bool,
}

impl BallRootIsolation {
    /// True when there are no unresolved boxes. The simple count then
    /// gives the full count for every polynomial in the family.
    pub const fn is_complete(&self) -> bool {
        self.unresolved.is_empty()
    }
}

impl BallPolynomial {
    /// Cover the real roots in `domain` for every allowed coefficient choice.
    /// Search breadth first, processing up to `max_nodes` closed intervals.
    /// A zero budget leaves the entire domain unresolved. An identically
    /// zero polynomial in the family also leaves the entire domain unresolved.
    ///
    /// Bernstein bounds exclude empty regions. A derivative of fixed,
    /// nonzero sign permits endpoint brackets and one interval Newton step.
    /// Otherwise try the midpoint, then successively finer subdivisions
    /// through sixteenths. Only split across a proved root-free gap. Repeated
    /// roots, failed splits and uncertain signs can leave unresolved boxes.
    /// A certificate gives a root count without a width guarantee.
    ///
    /// Each visit uses at most two Bernstein bounds and fifteen additional
    /// value enclosures. For degree d, this takes O((d+1)²) interval
    /// operations per visit. Storage grows with d and the number of visits.
    /// Sorting the results takes O(v log v) comparisons for v visits.
    ///
    /// ```
    /// use numkit::{Ball, Decimal};
    /// use numkit::real::{BallPolynomial, Bounds, RealError};
    ///
    /// // x² − a for a in [1, 2].
    /// let p = BallPolynomial::new(&[
    ///     Ball::new(Decimal::ONE, Decimal::ZERO)?,
    ///     Ball::new(Decimal::ZERO, Decimal::ZERO)?,
    ///     Ball::new(Decimal::new(-15, 1), Decimal::new(5, 1))?,
    /// ])?;
    /// let domain = Bounds::new(Decimal::from(-2), Decimal::from(2))?;
    /// let roots = p.isolate_roots_at(&domain, 16, 16)?;
    /// assert!(roots.is_complete());
    /// assert_eq!(roots.simple.len(), 2);
    /// # Ok::<(), RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`RealError::Limit`] outside 1 through 4096 digits.
    /// A range or working limit inside the search retains the affected
    /// region. Other arithmetic errors propagate.
    pub fn isolate_roots_at(
        &self,
        domain: &Bounds,
        precision: usize,
        max_nodes: u32,
    ) -> Result<BallRootIsolation, RealError> {
        let cx = context(precision, 0)?;
        let mut report = BallRootIsolation {
            simple: Vec::new(),
            unresolved: Vec::new(),
            visited: 0,
            exhausted: false,
        };
        let mut pending = VecDeque::from([domain.clone()]);
        let zero_possible = max_nodes != 0
            && self
                .coefficients()
                .iter()
                .all(|c| c.contains(&Decimal::ZERO));
        let search = Search { p: self, cx };
        while report.visited < max_nodes {
            let Some(x) = pending.pop_front() else {
                break;
            };
            report.visited += 1;
            if zero_possible {
                report.unresolved.push(x);
                break;
            }
            match search.visit(&x) {
                Ok(Step::Excluded) => {}
                Ok(Step::Simple(y)) => report.simple.push(y),
                Ok(Step::Retain(y)) => report.unresolved.push(y),
                Ok(Step::Split(left, right)) => pending.extend([left, right]),
                Err(e) if inconclusive(e) => report.unresolved.push(x),
                Err(e) => return Err(e),
            }
        }
        report.exhausted = !pending.is_empty();
        report.unresolved.extend(pending);
        for list in [&mut report.simple, &mut report.unresolved] {
            list.sort_unstable_by(|x, y| x.as_bounds().0.total_cmp(y.as_bounds().0));
        }
        Ok(report)
    }
}

/// No root can be discarded on these failures.
const fn inconclusive(e: RealError) -> bool {
    matches!(
        e,
        RealError::Unresolved | RealError::Limit | RealError::Arithmetic(ConversionError::Range)
    )
}

/// One classification or subdivision.
enum Step {
    /// No possible root.
    Excluded,
    /// A simple root for every choice.
    Simple(Bounds),
    /// Undecided after any valid contraction.
    Retain(Bounds),
    /// Children separated by a root-free interval.
    Split(Bounds, Bounds),
}

/// Fixed coefficient boxes and working precision.
struct Search<'a> {
    /// The polynomial.
    p: &'a BallPolynomial,
    /// Working context.
    cx: Context,
}

/// What endpoint ranges prove on a strictly monotone box.
enum Bracket {
    /// All roots lie outside the box.
    Excluded,
    /// One endpoint is a root of every polynomial.
    Exact(Bounds),
    /// Every polynomial has opposite weak signs at the endpoints.
    Uniform,
    /// The signs alone do not decide existence.
    Unknown,
}

impl Search<'_> {
    /// Enclose P or its derivative. Singleton points may round outward.
    fn range(&self, x: &Bounds, derivative: bool) -> Result<Bounds, RealError> {
        let set = RealSet::from(x.clone());
        let a = self.p.coefficients();
        let p = self.cx.precision();
        let image = if derivative {
            set.polynomial_derivative_at(a, p, 1)?
        } else {
            set.polynomial_at(a, p, 1)?
        };
        let SetImage::Defined(y) = image else {
            return Err(RealError::Unresolved);
        };
        Ok(y)
    }

    /// Exclude, certify or split, in that order.
    fn visit(&self, x: &Bounds) -> Result<Step, RealError> {
        let range = self.range(x, false)?;
        if !range.contains_zero() {
            return Ok(Step::Excluded);
        }
        let slope = self.range(x, true)?;
        if !slope.contains_zero() {
            return self.monotone(x, &range, &slope);
        }
        if !x.is_singleton() && !slope.is_singleton() {
            let (l, r) = slope.as_bounds();
            let bound = Bounds::singleton(if -l > *r { -l } else { r.clone() })?;
            if let Some(step) = self.split(x, x, &bound, 4)? {
                return Ok(step);
            }
        }
        Ok(Step::Retain(x.clone()))
    }

    /// Compare the endpoint values in increasing function order.
    fn bracket(&self, x: &Bounds, slope: &Bounds) -> Result<Bracket, RealError> {
        let (a, b) = x.as_bounds();
        let left = Bounds::singleton(a.clone())?;
        let fa = self.range(&left, false)?;
        if fa.is_singleton() && fa.contains_zero() {
            return Ok(Bracket::Exact(left));
        }
        let right = Bounds::singleton(b.clone())?;
        let fb = self.range(&right, false)?;
        if fb.is_singleton() && fb.contains_zero() {
            return Ok(Bracket::Exact(right));
        }
        let (lower, upper) = if slope.as_bounds().0 > &Decimal::ZERO {
            (fa, fb)
        } else {
            (fb, fa)
        };
        if lower.as_bounds().0 > &Decimal::ZERO || upper.as_bounds().1 < &Decimal::ZERO {
            return Ok(Bracket::Excluded);
        }
        // Weak inequalities include roots at either endpoint.
        if lower.as_bounds().1 <= &Decimal::ZERO && upper.as_bounds().0 >= &Decimal::ZERO {
            Ok(Bracket::Uniform)
        } else {
            Ok(Bracket::Unknown)
        }
    }

    /// One interval Newton step with the given value and derivative ranges.
    fn contract(
        &self,
        x: &Bounds,
        range: &Bounds,
        slope: &Bounds,
    ) -> Result<NewtonOutcome, RealError> {
        interval_newton(
            x,
            self.cx.precision(),
            &Decimal::ZERO,
            1,
            |input, _| {
                if input == x {
                    Ok(range.clone())
                } else {
                    self.range(input, false)
                }
            },
            |_, _| Ok(slope.clone()),
        )
        .map(|report| report.outcome)
    }

    /// Strict monotonicity proves uniqueness if existence can be proved.
    fn monotone(&self, x: &Bounds, range: &Bounds, slope: &Bounds) -> Result<Step, RealError> {
        let bracket = match self.bracket(x, slope)? {
            Bracket::Excluded => return Ok(Step::Excluded),
            Bracket::Exact(point) => return Ok(Step::Simple(point)),
            Bracket::Uniform => true,
            Bracket::Unknown => false,
        };
        match self.contract(x, range, slope) {
            Ok(NewtonOutcome::Excluded) if bracket => Err(ConversionError::Invalid.into()),
            Ok(NewtonOutcome::Excluded) => Ok(Step::Excluded),
            Ok(NewtonOutcome::Certified(y)) => Ok(Step::Simple(y)),
            Ok(NewtonOutcome::Unresolved(y)) if bracket => Ok(Step::Simple(y)),
            Ok(NewtonOutcome::Unresolved(y)) => Ok(Step::Retain(y)),
            Err(e) if bracket && inconclusive(e) => Ok(Step::Simple(x.clone())),
            Err(e) => Err(e),
        }
    }

    /// Try up to 1 + 2 + 4 + 8 pivots. A root at the midpoint does not
    /// prevent a subdivision elsewhere. The slope bound covers all of x.
    fn split(
        &self,
        x: &Bounds,
        candidates: &Bounds,
        bound: &Bounds,
        depth: u8,
    ) -> Result<Option<Step>, RealError> {
        let mut cx = self.cx;
        let m = midpoint(candidates, &mut cx)?;
        let (a, b) = candidates.as_bounds();
        let point = m.as_bounds().0;
        if point <= a || point >= b {
            return Ok(None);
        }
        let value = self.range(&m, false)?;
        if !value.contains_zero() {
            // The mean value theorem excludes roots for |t−m| ≤ d/(2L)
            // when |P(m)| ≥ d > 0 and |P′(x)| ≤ L. Round toward m.
            let (l, r) = value.into_bounds();
            let d = Bounds::singleton(if l > Decimal::ZERO { l } else { -r })?;
            let two = Bounds::singleton(Decimal::from(2))?;
            let radius = d.div_with(bound, &mut cx)?.div_with(&two, &mut cx)?;
            let left = m.sub_with(&radius, &mut cx)?.into_bounds().1;
            let right = m.add_with(&radius, &mut cx)?.into_bounds().0;
            if left <= *point && *point <= right && left < right {
                let (lo, hi) = x.as_bounds();
                let left = if left < *lo { lo.clone() } else { left };
                let right = if right > *hi { hi.clone() } else { right };
                return Ok(Some(Step::Split(
                    Bounds::new(lo.clone(), left)?,
                    Bounds::new(right, hi.clone())?,
                )));
            }
        }
        if depth > 1 {
            let left = Bounds::new(a.clone(), point.clone())?;
            if let Some(step) = self.split(x, &left, bound, depth - 1)? {
                return Ok(Some(step));
            }
            let right = Bounds::new(point.clone(), b.clone())?;
            return self.split(x, &right, bound, depth - 1);
        }
        Ok(None)
    }
}

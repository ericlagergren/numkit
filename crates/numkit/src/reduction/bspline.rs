//! Exact B-spline evaluation on a nondecreasing rational knot sequence.

mod tensor;

use alloc::vec::Vec;

pub use tensor::TensorBSpline;

use super::barycentric::{bounded, check};
use crate::{BarycentricTable, Context, ConversionError, Decimal, Rational as Q};

/// A univariate B-spline borrowing rational knots and control coefficients.
///
/// For degree p and n coefficients the active domain is [tₚ, tₙ].
/// Interior knots select the polynomial to their right. At the final
/// endpoint select the polynomial to its left. The same convention
/// applies at jumps. Control coefficients need not be values of the
/// resulting curve at knots.
///
/// Construction validates the inputs in linear time. Evaluation uses
/// binary search and at most p(p+1)/2 de Boor blends on p+1 local
/// coefficients. Numerators and denominators can grow during a blend.
///
/// ```
/// use numkit::{BSpline, Rational as Q};
/// let knots = [0, 0, 0, 1, 1, 1].map(Q::from_integer);
/// let controls = [0, 0, 1].map(Q::from_integer);
/// let square = BSpline::new(2, &knots, &controls)?;
/// assert_eq!(square.at_with_derivative(&Q::new(1, 2)?)?, (Q::new(1, 4)?, Q::ONE));
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Clone, Copy, Debug)]
pub struct BSpline<'a> {
    /// Validated knot sequence and active interval.
    axis: Axis<'a>,
    /// Coefficients in increasing basis index order.
    coefficients: &'a [Q],
}

/// Knot validation and span selection on one axis.
#[derive(Clone, Copy, Debug)]
struct Axis<'a> {
    /// Polynomial degree on each nonempty span.
    degree: usize,
    /// Knots including the two exterior parts.
    knots: &'a [Q],
    /// Closed domain endpoints t[p] and t[n].
    domain: (&'a Q, &'a Q),
}

impl<'a> BSpline<'a> {
    /// At most 512 local coefficients, or 130,816 blends.
    pub const MAX_DEGREE: usize = BarycentricTable::MAX_NODES - 1;

    /// Maximum bits of each input or reduced intermediate numerator or
    /// denominator. A single rational operation may use larger temporaries.
    pub const MAX_COMPONENT_BITS: usize = BarycentricTable::MAX_COMPONENT_BITS;

    /// Validate n ≥ degree+1 coefficients and n+degree+1 knots. Knots
    /// must be nondecreasing with multiplicity at most degree+1 and a
    /// positive-length active interval. Clamping is optional.
    ///
    /// # Errors
    ///
    /// Invalid shape, order, multiplicity or domain gives
    /// [`ConversionError::Invalid`]. Size overflow or exceeding
    /// [`Self::MAX_DEGREE`] or [`Self::MAX_COMPONENT_BITS`] gives
    /// [`ConversionError::Range`].
    pub fn new(
        degree: usize,
        knots: &'a [Q],
        coefficients: &'a [Q],
    ) -> Result<Self, ConversionError> {
        let axis = Axis::new(degree, knots, coefficients.len())?;
        for y in coefficients {
            check(y)?;
        }
        Ok(Self { axis, coefficients })
    }

    /// Polynomial degree, including degree zero for piecewise constants.
    pub const fn degree(&self) -> usize {
        self.axis.degree
    }

    /// Closed active domain, excluding any exterior knot spans.
    pub const fn domain(&self) -> (&'a Q, &'a Q) {
        self.axis.domain
    }

    /// Evaluate on the closed domain using the selected one-sided value.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] for extrapolation, a query or
    /// reduced intermediate exceeding [`Self::MAX_COMPONENT_BITS`], or
    /// failure to reserve the local row.
    pub fn at(&self, x: &Q) -> Result<Q, ConversionError> {
        Ok(self.evaluate(x, false)?.0)
    }

    /// Evaluate the value and the derivative of the selected polynomial.
    /// At a knot, including a jump, use the right-hand piece except at
    /// the upper endpoint, where the left-hand piece applies. A two-sided
    /// derivative need not exist. Degree zero gives slope zero.
    ///
    /// # Errors
    ///
    /// As for [`Self::at`]. A derivative can exceed the component limit
    /// even when the value fits.
    pub fn at_with_derivative(&self, x: &Q) -> Result<(Q, Q), ConversionError> {
        self.evaluate(x, true)
    }

    /// Evaluate exactly and project once into the supplied decimal context.
    ///
    /// # Errors
    ///
    /// Same as [`Self::at`], plus final decimal conversion errors, such
    /// as [`ConversionError::Inexact`] for a nonterminating exact quotient.
    pub fn at_decimal(&self, x: &Q, cx: &mut Context) -> Result<Decimal, ConversionError> {
        let (n, d) = self.at(x)?.into_parts();
        super::big::ratio(cx, Decimal::from(n), Decimal::from(d))
    }

    /// Copy only the control coefficients active on the chosen span.
    fn evaluate(&self, x: &Q, derivative: bool) -> Result<(Q, Q), ConversionError> {
        let span = self.axis.span(x)?;
        let controls = self
            .coefficients
            .get(span - self.degree()..=span)
            .ok_or(ConversionError::Invalid)?;
        let mut row = Vec::new();
        row.try_reserve_exact(controls.len())
            .map_err(|_| ConversionError::Range)?;
        row.extend_from_slice(controls);
        self.axis.blend(x, span, &mut row, derivative)
    }
}

impl<'a> Axis<'a> {
    /// Check shape arithmetic before inspecting either endpoint.
    fn new(degree: usize, knots: &'a [Q], n: usize) -> Result<Self, ConversionError> {
        if degree > BSpline::MAX_DEGREE {
            return Err(ConversionError::Range);
        }
        let width = degree + 1;
        let expected = n.checked_add(width).ok_or(ConversionError::Range)?;
        if n < width || knots.len() != expected {
            return Err(ConversionError::Invalid);
        }
        for t in knots {
            check(t)?;
        }
        let mut count = 1;
        for [a, b] in knots.array_windows() {
            if a > b {
                return Err(ConversionError::Invalid);
            }
            count = if a == b { count + 1 } else { 1 };
            if count > width {
                return Err(ConversionError::Invalid);
            }
        }
        let domain = knots
            .get(degree)
            .zip(knots.get(n))
            .ok_or(ConversionError::Invalid)?;
        if domain.0 >= domain.1 {
            return Err(ConversionError::Invalid);
        }
        Ok(Self {
            degree,
            knots,
            domain,
        })
    }

    /// Select a nonempty span s with degree ≤ s < n. At the final
    /// endpoint skip the entire run of repeated knots to its right.
    fn span(&self, x: &Q) -> Result<usize, ConversionError> {
        check(x)?;
        let (lo, hi) = self.domain;
        if x < lo || x > hi {
            return Err(ConversionError::Range);
        }
        let split = if x == hi {
            self.knots.partition_point(|t| t < x)
        } else {
            self.knots.partition_point(|t| t <= x)
        };
        split.checked_sub(1).ok_or(ConversionError::Invalid)
    }

    /// Shrink one row in place, blending left to right while the right
    /// operand still belongs to the previous row. The derivative follows
    /// from the last two coefficients and their common knot interval.
    fn blend(
        &self,
        x: &Q,
        span: usize,
        row: &mut [Q],
        derivative: bool,
    ) -> Result<(Q, Q), ConversionError> {
        let p = self.degree;
        let mut slope = Q::ZERO;
        for r in 1..=p {
            for i in 0..=p - r {
                let Some([a, b, ..]) = row.get_mut(i..) else {
                    return Err(ConversionError::Invalid);
                };
                if a == b {
                    continue;
                }
                // The two knots enclose the entire positive-width span.
                let l = self
                    .knots
                    .get(span - p + r + i)
                    .ok_or(ConversionError::Invalid)?;
                let u = self
                    .knots
                    .get(span + 1 + i)
                    .ok_or(ConversionError::Invalid)?;
                let last = derivative && r == p;
                if !last && (x == l || x == u) {
                    if x == u {
                        a.clone_from(b);
                    }
                    continue;
                }
                let width = bounded(u - l)?;
                let delta = bounded(&*b - &*a)?;
                if last {
                    slope = bounded(
                        bounded(&delta * Q::from_integer(p as i128))?.checked_div(&width)?,
                    )?;
                }
                let t = bounded(bounded(x - l)?.checked_div(&width)?)?;
                *a = bounded(&*a + bounded(t * delta)?)?;
            }
        }
        let value = core::mem::replace(row.first_mut().ok_or(ConversionError::Invalid)?, Q::ZERO);
        Ok((value, slope))
    }
}

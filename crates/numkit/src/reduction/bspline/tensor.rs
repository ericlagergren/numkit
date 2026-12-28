//! Exact tensor products of univariate rational B-splines.

use alloc::vec::Vec;

use super::{Axis, BSpline, check};
use crate::{Context, ConversionError, Decimal, Rational as Q};

/// A scalar tensor-product B-spline borrowing rational knots and controls.
///
/// Axes can differ in degree and knot spacing. Store the controls in
/// row-major order, with the last axis varying fastest. Each query
/// contracts only the active block of ∏(pᵢ+1) coefficients, evaluating
/// one row at a time from the last axis to the first. The same knot
/// conventions and component limits apply as for [`BSpline`].
///
/// ```
/// use numkit::{Rational as Q, TensorBSpline};
/// let x = [0, 0, 0, 1, 1, 1].map(Q::from_integer);
/// let y = [0, 0, 1, 1].map(Q::from_integer);
/// // x² (1 + 2y) on the unit square.
/// let controls = [0, 0, 0, 0, 1, 3].map(Q::from_integer);
/// let surface = TensorBSpline::new(&[2, 1], &[&x, &y], &controls)?;
/// let half = Q::new(1, 2)?;
/// let (value, gradient) = surface.at_with_gradient(&[half.clone(), half.clone()])?;
/// assert_eq!(value, half);
/// assert_eq!(gradient, [Q::from_integer(2), half]);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Clone, Debug)]
pub struct TensorBSpline<'a> {
    /// Validated axis metadata in the supplied order.
    axes: Vec<Dimension<'a>>,
    /// Complete row-major control tensor.
    coefficients: &'a [Q],
}

/// One axis and the storage layout for its coefficients.
#[derive(Clone, Copy, Debug)]
struct Dimension<'a> {
    /// Validated degree and knot vector.
    axis: Axis<'a>,
    /// Full number of controls along the axis.
    size: usize,
    /// Product of the sizes of all following axes.
    stride: usize,
}

/// One query's span and reusable local row along an axis.
struct Slice<'a> {
    /// Knot vector and stride from construction.
    dimension: Dimension<'a>,
    /// Coordinate inside the active domain.
    x: &'a Q,
    /// Selected nonempty span, including one-sided choices.
    span: usize,
    /// Scratch space for degree+1 coefficients.
    row: Vec<Q>,
}

impl<'a> TensorBSpline<'a> {
    /// Maximum number of axes, also bounding recursion depth.
    pub const MAX_DIMENSIONS: usize = 16;

    /// Maximum de Boor blends for a value or for one partial derivative.
    pub const MAX_BLENDS: usize = BSpline::MAX_DEGREE * (BSpline::MAX_DEGREE + 1) / 2;

    /// Construct one axis per degree and knot vector. Each control count
    /// equals the knot count minus the degree minus one. The supplied
    /// coefficients must fill the resulting tensor exactly.
    ///
    /// # Errors
    ///
    /// Empty or mismatched dimensions, malformed knots or a wrong number
    /// of controls give [`ConversionError::Invalid`]. Excess dimensions,
    /// degrees, component sizes, work, shape overflow or failure to
    /// reserve axis metadata give [`ConversionError::Range`].
    pub fn new(
        degrees: &[usize],
        knots: &[&'a [Q]],
        coefficients: &'a [Q],
    ) -> Result<Self, ConversionError> {
        if degrees.is_empty() || degrees.len() != knots.len() {
            return Err(ConversionError::Invalid);
        }
        if degrees.len() > Self::MAX_DIMENSIONS {
            return Err(ConversionError::Range);
        }
        let mut axes = reserve(degrees.len())?;
        let mut active = 1usize;
        let mut budget = Self::MAX_BLENDS;
        let mut count = 1usize;
        for (&degree, &ts) in degrees.iter().zip(knots) {
            if degree > BSpline::MAX_DEGREE {
                return Err(ConversionError::Range);
            }
            let width = degree + 1;
            let size = ts
                .len()
                .checked_sub(width)
                .ok_or(ConversionError::Invalid)?;
            let axis = Axis::new(degree, ts, size)?;
            count = count.checked_mul(size).ok_or(ConversionError::Range)?;

            // One row for each active prefix. Its triangular number
            // of blends also bounds the increase in active entries.
            let cost = active
                .checked_mul(degree * width / 2)
                .ok_or(ConversionError::Range)?;
            budget = budget.checked_sub(cost).ok_or(ConversionError::Range)?;
            active = active.checked_mul(width).ok_or(ConversionError::Range)?;
            axes.push(Dimension {
                axis,
                size,
                stride: 0,
            });
        }
        if coefficients.len() != count {
            return Err(ConversionError::Invalid);
        }
        // The full product fits and every size is positive.
        let mut stride = count;
        for dimension in &mut axes {
            stride /= dimension.size;
            dimension.stride = stride;
        }
        for c in coefficients {
            check(c)?;
        }
        Ok(Self { axes, coefficients })
    }

    /// Control counts in axis order.
    pub fn shape(&self) -> impl ExactSizeIterator<Item = usize> {
        self.axes.iter().map(|dim| dim.size)
    }

    /// Closed active intervals in axis order.
    pub fn domain(&self) -> impl ExactSizeIterator<Item = (&'a Q, &'a Q)> {
        self.axes.iter().map(|dim| dim.axis.domain)
    }

    /// Return the exact spline value on the product of the active intervals.
    ///
    /// # Errors
    ///
    /// A dimension mismatch gives [`ConversionError::Invalid`]. An
    /// out-of-domain coordinate, an oversized query or intermediate or
    /// failure to reserve local scratch gives [`ConversionError::Range`].
    pub fn at(&self, point: &[Q]) -> Result<Q, ConversionError> {
        contract(&mut self.prepare(point)?, self.coefficients, None)
    }

    /// Return the value and all first partial derivatives in axis order.
    /// Every axis selects the right-hand polynomial at interior knots and
    /// the left-hand polynomial at its upper endpoint, including jumps.
    /// A degree-zero axis has partial derivative zero. In d dimensions
    /// this takes at most d+1 passes over the active block.
    ///
    /// # Errors
    ///
    /// Same as [`Self::at`]. Derivative intermediates can exceed
    /// [`BSpline::MAX_COMPONENT_BITS`] even when a value fits.
    pub fn at_with_gradient(&self, point: &[Q]) -> Result<(Q, Vec<Q>), ConversionError> {
        let mut slices = self.prepare(point)?;
        let value = contract(&mut slices, self.coefficients, None)?;
        let mut gradient = reserve(slices.len())?;
        for (i, dim) in self.axes.iter().enumerate() {
            gradient.push(if dim.axis.degree == 0 {
                Q::ZERO
            } else {
                contract(&mut slices, self.coefficients, Some(i))?
            });
        }
        Ok((value, gradient))
    }

    /// Compute the exact value and round once into the supplied context.
    ///
    /// # Errors
    ///
    /// Same as [`Self::at`], plus conversion failures including
    /// [`ConversionError::Inexact`] on a nonterminating exact quotient.
    pub fn at_decimal(&self, point: &[Q], cx: &mut Context) -> Result<Decimal, ConversionError> {
        let (n, d) = self.at(point)?.into_parts();
        super::super::big::ratio(cx, Decimal::from(n), Decimal::from(d))
    }

    /// Locate all spans and allocate one scratch row per axis. The
    /// metadata and rows are reused by the value and gradient passes.
    fn prepare<'q>(&'q self, point: &'q [Q]) -> Result<Vec<Slice<'q>>, ConversionError> {
        if point.len() != self.axes.len() {
            return Err(ConversionError::Invalid);
        }
        let mut slices = reserve(point.len())?;
        for (&dimension, x) in self.axes.iter().zip(point) {
            let axis = dimension.axis;
            slices.push(Slice {
                dimension,
                x,
                span: axis.span(x)?,
                row: reserve(axis.degree + 1)?,
            });
        }
        Ok(slices)
    }
}

/// Contract the active rows of the remaining axes. Some(i) differentiates
/// the axis at relative position i. All other rows use their ordinary
/// values, so the innermost controls still come from the original tensor.
fn contract(
    slices: &mut [Slice<'_>],
    coefficients: &[Q],
    derivative: Option<usize>,
) -> Result<Q, ConversionError> {
    let Some((s, rest)) = slices.split_first_mut() else {
        return coefficients
            .first()
            .cloned()
            .ok_or(ConversionError::Invalid);
    };
    let axis = s.dimension.axis;
    s.row.clear();
    for i in s.span - axis.degree..=s.span {
        // i is less than the full control count on this axis. The
        // checked total shape bounds each successive offset.
        let offset = i * s.dimension.stride;
        let tail = coefficients.get(offset..).ok_or(ConversionError::Invalid)?;
        s.row.push(contract(
            rest,
            tail,
            derivative.and_then(|i| i.checked_sub(1)),
        )?);
    }
    let differentiate = derivative == Some(0);
    let (value, slope) = axis.blend(s.x, s.span, &mut s.row, differentiate)?;
    Ok(if differentiate { slope } else { value })
}

/// Reserve scratch space without growing the vector during contraction.
fn reserve<T>(len: usize) -> Result<Vec<T>, ConversionError> {
    let mut values = Vec::new();
    values
        .try_reserve_exact(len)
        .map_err(|_| ConversionError::Range)?;
    Ok(values)
}

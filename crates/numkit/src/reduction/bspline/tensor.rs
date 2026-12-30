//! Exact tensor products of univariate rational B-splines.

use alloc::vec::Vec;

use super::{Axis, BSpline};
use crate::{Context, ConversionError, Decimal, Rational as Q};

/// A scalar tensor-product B-spline borrowing rational knots and controls.
///
/// Axes can differ in degree and knot spacing. Store the controls in
/// row-major order, with the last axis varying fastest. Each query
/// contracts only the active block of ∏(pᵢ+1) coefficients, evaluating
/// one row at a time from the last axis to the first. The same knot
/// conventions apply as for [`BSpline`].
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
    /// Former maximum number of axes, retained for source compatibility.
    /// [`Self::new`] accepts more axes within available memory.
    pub const MAX_DIMENSIONS: usize = 16;

    /// Former blend budget, retained for source compatibility.
    /// [`Self::new`] no longer caps the active blend count.
    pub const MAX_BLENDS: usize = BSpline::MAX_DEGREE * (BSpline::MAX_DEGREE + 1) / 2;

    /// Construct one axis per degree and knot vector. Each control count
    /// equals the knot count minus the degree minus one. The supplied
    /// coefficients must fill the resulting tensor exactly.
    ///
    /// # Errors
    ///
    /// Empty or mismatched dimensions, malformed knots or a wrong number
    /// of controls give [`ConversionError::Invalid`]. Shape overflow or
    /// failure to reserve axis metadata gives [`ConversionError::Range`].
    pub fn new(
        degrees: &[usize],
        knots: &[&'a [Q]],
        coefficients: &'a [Q],
    ) -> Result<Self, ConversionError> {
        if degrees.is_empty() || degrees.len() != knots.len() {
            return Err(ConversionError::Invalid);
        }
        let mut axes = reserve(degrees.len())?;
        let mut count = 1usize;
        for (&degree, &ts) in degrees.iter().zip(knots) {
            let width = degree.checked_add(1).ok_or(ConversionError::Range)?;
            let size = ts
                .len()
                .checked_sub(width)
                .ok_or(ConversionError::Invalid)?;
            let axis = Axis::new(degree, ts, size)?;
            count = count.checked_mul(size).ok_or(ConversionError::Range)?;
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
    /// out-of-domain coordinate or failure to reserve local scratch gives
    /// [`ConversionError::Range`].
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
    /// Same as [`Self::at`].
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
            let row_len = axis.degree.checked_add(1).ok_or(ConversionError::Range)?;
            slices.push(Slice {
                dimension,
                x,
                span: axis.span(x)?,
                row: reserve(row_len)?,
            });
        }
        Ok(slices)
    }
}

/// One active axis frame during iterative tensor contraction.
struct Frame {
    /// Starting index in the flat coefficient slice for this axis's sub-tensor.
    base: usize,
    /// Next control index along this axis, in `span - degree ..= span + 1`.
    next: usize,
}

/// Contract the active rows of all axes iteratively using a pre-reserved
/// heap frame stack. `Some(i)` differentiates axis `i`; all other axes
/// evaluate their ordinary spline values.
fn contract(
    slices: &mut [Slice<'_>],
    coefficients: &[Q],
    derivative: Option<usize>,
) -> Result<Q, ConversionError> {
    let len = slices.len();
    let Some(first) = slices.first_mut() else {
        return coefficients
            .first()
            .cloned()
            .ok_or(ConversionError::Invalid);
    };
    let mut stack = reserve::<Frame>(len)?;
    first.row.clear();
    stack.push(Frame {
        base: 0,
        next: first.span - first.dimension.axis.degree,
    });
    while !stack.is_empty() {
        let depth = stack.len() - 1;
        let frame = stack.last_mut().ok_or(ConversionError::Invalid)?;
        let s = slices.get_mut(depth).ok_or(ConversionError::Invalid)?;
        let axis = s.dimension.axis;
        if frame.next <= s.span {
            let i = frame.next;
            frame.next += 1;
            // i is less than the full control count on this axis. The
            // checked total shape bounds each successive offset.
            let step = i
                .checked_mul(s.dimension.stride)
                .ok_or(ConversionError::Range)?;
            let child_base = frame.base.checked_add(step).ok_or(ConversionError::Range)?;
            if depth + 1 == len {
                let value = coefficients
                    .get(child_base)
                    .cloned()
                    .ok_or(ConversionError::Invalid)?;
                s.row.push(value);
            } else {
                let child = slices.get_mut(depth + 1).ok_or(ConversionError::Invalid)?;
                child.row.clear();
                let start = child.span - child.dimension.axis.degree;
                stack.push(Frame {
                    base: child_base,
                    next: start,
                });
            }
        } else {
            let differentiate = derivative == Some(depth);
            let (value, slope) = axis.blend(s.x, s.span, &mut s.row, differentiate)?;
            let result = if differentiate { slope } else { value };
            stack.pop();
            if stack.is_empty() {
                return Ok(result);
            }
            let parent = slices.get_mut(depth - 1).ok_or(ConversionError::Invalid)?;
            parent.row.push(result);
        }
    }
    Err(ConversionError::Invalid)
}

/// Reserve scratch space without growing the vector during contraction.
fn reserve<T>(len: usize) -> Result<Vec<T>, ConversionError> {
    let mut values = Vec::new();
    values
        .try_reserve_exact(len)
        .map_err(|_| ConversionError::Range)?;
    Ok(values)
}

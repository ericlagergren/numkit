//! Exact multilinear interpolation on a rectilinear grid.
use alloc::{vec, vec::Vec};

use crate::{Context, ConversionError, Decimal, Rational as Q};

/// A borrowed rectilinear grid with exact rational knots and values.
///
/// Each axis has at least two coordinates in strictly increasing or
/// decreasing order. Axes can use different directions and spacings.
/// Store the values in row-major order, with the last coordinate varying
/// fastest. A two-dimensional table performs bilinear interpolation.
///
/// ```
/// use numkit::{MultilinearTable, Rational as Q};
/// let x = [0,2].map(Q::from_integer);
/// let y = [1,4,8].map(Q::from_integer);
/// let axes = [x.as_slice(), y.as_slice()];
/// // f(x,y) = (x+1)y
/// let values = [1,4,8, 3,12,24].map(Q::from_integer);
/// let table = MultilinearTable::new(&axes,&values)?;
/// let point = [Q::new(1,2)?,Q::from_integer(3)];
/// let (value,gradient) = table.at_with_gradient(&point)?;
/// assert_eq!(value,Q::new(9,2)?);
/// assert_eq!(gradient,[Q::from_integer(3),Q::new(3,2)?]);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
///
/// A query locates one cell by binary search along each axis. It visits
/// at most 2ᵈ corners in d dimensions, using O(d) temporary rationals
/// whose bit sizes depend on the samples and query. An in-domain value
/// lies between the minimum and maximum of that cell's corner samples.
#[derive(Clone, Copy, Debug)]
pub struct MultilinearTable<'a> {
    /// Coordinates in dimension order.
    axes: &'a [&'a [Q]],
    /// Flattened samples, with the last axis contiguous.
    values: &'a [Q],
}

/// One edge of the selected cell, in storage order.
struct Edge {
    /// Linear offset of the second endpoint from the first.
    stride: usize,
    /// Signed difference between the second knot and the first.
    width: Q,
    /// Weight of the second endpoint.
    t: Q,
}

impl<'a> MultilinearTable<'a> {
    /// Check axis order and the total number of samples. Borrows all inputs.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for an empty grid, a short or
    /// nonmonotone axis or a sample count different from the product of the
    /// axis lengths. Returns [`ConversionError::Range`] on shape overflow.
    pub fn new(axes: &'a [&'a [Q]], values: &'a [Q]) -> Result<Self, ConversionError> {
        if axes.is_empty() {
            return Err(ConversionError::Invalid);
        }
        let mut count = 1usize;
        for &axis in axes {
            let [a, b, ..] = axis else {
                return Err(ConversionError::Invalid);
            };
            let order = a.cmp(b);
            if order.is_eq()
                || axis
                    .iter()
                    .zip(axis.iter().skip(1))
                    .any(|(a, b)| a.cmp(b) != order)
            {
                return Err(ConversionError::Invalid);
            }
            count = count
                .checked_mul(axis.len())
                .ok_or(ConversionError::Range)?;
        }
        if count != values.len() {
            return Err(ConversionError::Invalid);
        }
        Ok(Self { axes, values })
    }

    /// Interpolate exactly on the closed grid.
    ///
    /// # Errors
    ///
    /// Rejects a dimension mismatch with [`ConversionError::Invalid`] and
    /// a point outside the grid with [`ConversionError::Range`].
    pub fn at(&self, point: &[Q]) -> Result<Q, ConversionError> {
        self.evaluate(point, false, &mut [])
    }

    /// Interpolate inside the grid and extend the nearest boundary cell
    /// along each out-of-range axis. Extrapolation can exceed the sample
    /// range, even for a monotone data set.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for a dimension mismatch.
    pub fn extrapolate(&self, point: &[Q]) -> Result<Q, ConversionError> {
        self.evaluate(point, true, &mut [])
    }

    /// Return the exact value and partial derivatives in axis order. At
    /// an interior knot use the cell toward increasing coordinate values,
    /// regardless of storage order. At the maximum take the left derivative.
    /// Gradients need not agree between adjacent cells.
    ///
    /// # Errors
    ///
    /// Same domain and dimension checks as [`Self::at`].
    pub fn at_with_gradient(&self, point: &[Q]) -> Result<(Q, Vec<Q>), ConversionError> {
        let mut gradient = vec![Q::ZERO; self.axes.len()];
        let value = self.evaluate(point, false, &mut gradient)?;
        Ok((value, gradient))
    }

    /// Interpolate exactly, then round once in the supplied context.
    ///
    /// # Errors
    ///
    /// Propagates errors from [`Self::at`] and final decimal conversion,
    /// including an inexact result when exact conversion is requested.
    pub fn at_decimal(&self, point: &[Q], cx: &mut Context) -> Result<Decimal, ConversionError> {
        let (n, d) = self.at(point)?.into_parts();
        super::big::ratio(cx, Decimal::from(n), Decimal::from(d))
    }

    /// Locate the first stored corner and compute the coordinate weights.
    fn evaluate(
        &self,
        point: &[Q],
        outside: bool,
        gradient: &mut [Q],
    ) -> Result<Q, ConversionError> {
        if point.len() != self.axes.len() {
            return Err(ConversionError::Invalid);
        }
        let mut edges = Vec::with_capacity(point.len());
        let mut origin = 0;
        let mut stride = self.values.len();
        for (&axis, x) in self.axes.iter().zip(point) {
            let [first, .., last] = axis else {
                return Err(ConversionError::Invalid);
            };
            let ascending = first < last;
            if !outside && (x < first.min(last) || x > first.max(last)) {
                return Err(ConversionError::Range);
            }
            // Choose the right-hand cell on the number line, including
            // when the right-hand cell comes first in memory.
            let split = axis.partition_point(|k| if ascending { k <= x } else { k > x });
            let j = split.saturating_sub(1).min(axis.len() - 2);
            let Some([a, b, ..]) = axis.get(j..) else {
                return Err(ConversionError::Invalid);
            };
            stride /= axis.len();
            // Shape validation bounds every partial flat index by len - 1.
            origin += j * stride;
            let width = b - a;
            let t = (x - a) / &width;
            edges.push(Edge { stride, width, t });
        }
        let cell = self.values.get(origin..).ok_or(ConversionError::Invalid)?;
        blend(cell, &edges, gradient, &Q::ONE)
    }
}

/// Blend the two faces perpendicular to each axis. With gradients, pass
/// the product of the preceding weights down the recursion, accumulating
/// each face difference divided by its signed edge width. Since every axis
/// has at least two knots, the validated shape bounds depth by usize::BITS.
fn blend(
    values: &[Q],
    edges: &[Edge],
    gradient: &mut [Q],
    weight: &Q,
) -> Result<Q, ConversionError> {
    let Some((edge, rest)) = edges.split_first() else {
        return values.first().cloned().ok_or(ConversionError::Invalid);
    };
    let right = values.get(edge.stride..).ok_or(ConversionError::Invalid)?;
    let t = &edge.t;
    if let Some((partial, tail)) = gradient.split_first_mut()
        && weight != &Q::ZERO
    {
        let w = weight * t;
        let a = blend(values, rest, tail, &(weight - &w))?;
        let b = blend(right, rest, tail, &w)?;
        let diff = b - &a;
        *partial += weight * &diff / &edge.width;
        return Ok(a + t * diff);
    }
    // Evaluating just a value on a face needs no samples from the other face.
    if t == &Q::ZERO {
        return blend(values, rest, &mut [], weight);
    }
    if t == &Q::ONE {
        return blend(right, rest, &mut [], weight);
    }
    let a = blend(values, rest, &mut [], weight)?;
    let b = blend(right, rest, &mut [], weight)?;
    Ok(&a + t * (b - &a))
}

//! Andrew's monotone chain algorithm using exact orientation.
use alloc::vec::Vec;
use core::cmp::Ordering;

use crate::{ConversionError, Point, orient2d};

/// Which distinct points to keep on straight edges of the convex hull.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HullPolicy {
    /// Only extreme vertices. For collinear inputs, keep the endpoints.
    Vertices,
    /// Include all distinct points on each hull edge, in traversal order.
    Boundary,
}

/// Compute the planar convex hull as indices into `points`.
///
/// The nondegenerate hull starts at the lexicographically smallest
/// coordinate (x then y), goes counterclockwise and omits the repeated
/// closing vertex. For equal coordinates the first input index wins.
/// Signed zeros compare equal on both axes.
///
/// Empty or singleton inputs return zero or one index. Collinear points
/// give the two endpoints or all distinct points, in increasing
/// lexicographic order, according to `policy`.
///
/// Uses O(n log n) comparisons, O(n) calls to [`orient2d`] and O(n)
/// auxiliary indices. The input slice is unchanged.
///
/// # Errors
///
/// Returns [`ConversionError::NonFinite`] if any coordinate is infinite or NaN.
pub fn convex_hull(points: &[Point], policy: HullPolicy) -> Result<Vec<usize>, ConversionError> {
    let order = sorted_unique(points)?;
    if order.len() <= 2 {
        return Ok(order);
    }
    let mut lower = chain(points, order.iter().copied(), policy)?;
    let mut upper = chain(points, order.iter().rev().copied(), policy)?;
    // Both scans retain every point only if all consecutive triples
    // are collinear and the caller requested the full boundary.
    if lower.len() == order.len() && upper.len() == order.len() {
        return Ok(lower);
    }
    // Each scan ends at the other one's starting point.
    lower.pop();
    upper.pop();
    lower.append(&mut upper);
    Ok(lower)
}

pub(super) fn sorted_unique(points: &[Point]) -> Result<Vec<usize>, ConversionError> {
    if points.iter().flatten().any(|x| !x.is_finite()) {
        return Err(ConversionError::NonFinite);
    }
    let mut order: Vec<_> = (0..points.len()).collect();
    // Numeric lexicographic order identifies both zero signs. Break ties
    // by original position so unstable sorting keeps the first occurrence.
    order.sort_unstable_by(|&i, &j| {
        if points[i] < points[j] {
            Ordering::Less
        } else if points[i] > points[j] {
            Ordering::Greater
        } else {
            i.cmp(&j)
        }
    });
    order.dedup_by(|i, j| points[*i] == points[*j]);
    Ok(order)
}

fn chain(
    points: &[Point],
    order: impl ExactSizeIterator<Item = usize>,
    policy: HullPolicy,
) -> Result<Vec<usize>, ConversionError> {
    let mut path = Vec::with_capacity(order.len());
    for next in order {
        while let [.., a, b] = path.as_slice() {
            match orient2d(points[*a], points[*b], points[next])? {
                Ordering::Greater => break,
                Ordering::Equal if policy == HullPolicy::Boundary => break,
                _ => {
                    path.pop();
                }
            }
        }
        path.push(next);
    }
    Ok(path)
}

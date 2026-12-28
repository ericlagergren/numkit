//! Sorted insertion followed by exact Lawson flips.
use alloc::{
    collections::{BTreeMap, BTreeSet},
    vec::Vec,
};
use core::{cmp::Ordering, fmt};

use crate::{ConversionError, Point, hull::sorted_unique, incircle, orient2d};

/// A planar Delaunay triangulation with open circumdisks free of input sites.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Delaunay {
    /// Counterclockwise triangles of original input indices. The smallest
    /// coordinate (x then y) in each triangle comes first, and the list
    /// is lexicographically sorted by those coordinate triples.
    pub triangles: Vec<[usize; 3]>,
    /// Strict diagonal changes made after the initial triangulation.
    pub flips: usize,
}

/// Failure to construct a complete triangulation.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DelaunayError {
    /// More than 128 input points or a budget above 8192 flips.
    Limit,
    /// At least one coordinate is infinite or NaN.
    NonFinite,
    /// Another strict diagonal change is required.
    FlipLimit {
        /// Completed changes.
        flips: usize,
    },
    /// An internal orientation or adjacency invariant failed.
    VerificationFailed,
}

impl fmt::Display for DelaunayError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Limit => f.write_str("Delaunay input or flip budget exceeds the supported limit"),
            Self::NonFinite => f.write_str("Delaunay coordinates must be finite"),
            Self::FlipLimit { flips } => {
                write!(f, "further Delaunay work required after {flips} flips")
            }
            Self::VerificationFailed => f.write_str("could not verify the triangulation"),
        }
    }
}

impl core::error::Error for DelaunayError {}

impl From<ConversionError> for DelaunayError {
    fn from(error: ConversionError) -> Self {
        if error == ConversionError::NonFinite {
            Self::NonFinite
        } else {
            Self::VerificationFailed
        }
    }
}

/// Triangulate a small set of planar sites using exact binary64 predicates.
///
/// Every distinct site participates, including points on straight hull
/// edges. Equal coordinates use the first input index, with signed zeros
/// equal. Collinear inputs and fewer than three distinct sites give an
/// empty triangulation. Exact cocircular ties keep the current diagonal.
/// Sorting and edge selection use coordinates, so permutations preserve
/// the geometric triangles.
///
/// # Errors
///
/// Rejects more than 128 inputs (including repeats) or budgets above
/// 8192 before checking for nonfinite coordinates. Reports exhausted
/// flip budgets and failed invariants without returning a partial mesh.
pub fn delaunay(points: &[Point], max_flips: usize) -> Result<Delaunay, DelaunayError> {
    if points.len() > 128 || max_flips > 8192 {
        return Err(DelaunayError::Limit);
    }
    let order = sorted_unique(points)?;
    let mut mesh = Mesh {
        points,
        order: &order,
        opposite: BTreeMap::new(),
        pending: BTreeSet::new(),
    };
    mesh.fans(Ordering::Less)?;
    mesh.fans(Ordering::Greater)?;
    let flips = mesh.legalize(max_flips)?;
    let triangles = mesh.finish()?;
    Ok(Delaunay { triangles, flips })
}

type Edge = (usize, usize);

// Vertices inside the mesh are coordinate ranks. Each directed edge
// maps to the opposite vertex of the triangle on its left, if present.
struct Mesh<'a> {
    points: &'a [Point],
    order: &'a [usize],
    opposite: BTreeMap<Edge, usize>,
    pending: BTreeSet<Edge>,
}

fn edges([a, b, c]: [usize; 3]) -> [(usize, usize, usize); 3] {
    [(a, b, c), (b, c, a), (c, a, b)]
}

impl Mesh<'_> {
    fn point(&self, i: usize) -> Point {
        self.points[self.order[i]]
    }

    // Each new maximum is outside the preceding hull. The popped edges
    // on its lower and upper chains are precisely the visible edges.
    // Keep collinear chains until a point strictly off their line arrives.
    fn fans(&mut self, pop: Ordering) -> Result<(), DelaunayError> {
        let mut chain = Vec::with_capacity(self.order.len());
        for c in 0..self.order.len() {
            while let [.., a, b] = chain.as_slice() {
                let (a, b) = (*a, *b);
                if orient2d(self.point(a), self.point(b), self.point(c))? != pop {
                    break;
                }
                chain.pop();
                let triangle = if pop == Ordering::Greater {
                    [a, b, c]
                } else {
                    [b, a, c]
                };
                self.insert(triangle)?;
            }
            chain.push(c);
        }
        Ok(())
    }

    fn insert(&mut self, triangle: [usize; 3]) -> Result<(), DelaunayError> {
        for (a, b, c) in edges(triangle) {
            if self.opposite.insert((a, b), c).is_some() {
                return Err(DelaunayError::VerificationFailed);
            }
            if self.opposite.contains_key(&(b, a)) {
                self.pending.insert((a.min(b), a.max(b)));
            }
        }
        Ok(())
    }

    fn remove(&mut self, triangle: [usize; 3]) -> Result<(), DelaunayError> {
        for (a, b, c) in edges(triangle) {
            if self.opposite.remove(&(a, b)) != Some(c) {
                return Err(DelaunayError::VerificationFailed);
            }
        }
        Ok(())
    }

    fn neighbor(&self, a: usize, b: usize) -> Result<usize, DelaunayError> {
        self.opposite
            .get(&(a, b))
            .copied()
            .ok_or(DelaunayError::VerificationFailed)
    }

    fn legalize(&mut self, max_flips: usize) -> Result<usize, DelaunayError> {
        let mut flips = 0;
        while let Some((a, b)) = self.pending.pop_first() {
            let u = self.neighbor(a, b)?;
            let v = self.neighbor(b, a)?;
            let [pa, pb, pu, pv] = [a, b, u, v].map(|i| self.point(i));
            if incircle(pa, pb, pu, pv)? != Ordering::Greater {
                continue;
            }
            if flips == max_flips {
                return Err(DelaunayError::FlipLimit { flips });
            }
            // Strict illegality implies a convex quadrilateral. Verify
            // both new triangles are positive before changing adjacency.
            if orient2d(pu, pv, pb)? != Ordering::Greater
                || orient2d(pv, pu, pa)? != Ordering::Greater
            {
                return Err(DelaunayError::VerificationFailed);
            }
            self.remove([a, b, u])?;
            self.remove([b, a, v])?;
            // Requeue the new diagonal and all adjacent internal edges.
            self.insert([u, v, b])?;
            self.insert([v, u, a])?;
            flips += 1;
        }
        Ok(flips)
    }

    fn finish(&self) -> Result<Vec<[usize; 3]>, DelaunayError> {
        let mut triangles = Vec::new();
        let mut used = BTreeSet::new();
        let mut boundary = 0;
        for (&(a, b), &c) in &self.opposite {
            if !self.opposite.contains_key(&(b, a)) {
                boundary += 1;
            }
            if a < b && a < c {
                // This is the unique rotation with smallest rank first.
                if self.neighbor(b, c)? != a || self.neighbor(c, a)? != b {
                    return Err(DelaunayError::VerificationFailed);
                }
                used.extend([a, b, c]);
                triangles.push([a, b, c].map(|i| self.order[i]));
            }
        }
        if self.opposite.len() != 3 * triangles.len()
            || !triangles.is_empty()
                && (used.len() != self.order.len()
                    || triangles.len() + boundary + 2 != 2 * self.order.len())
        {
            return Err(DelaunayError::VerificationFailed);
        }
        Ok(triangles)
    }
}

//! Natural root clusters certified by two concentric disk counts.

use alloc::vec::Vec;

use super::DiskCover;
use crate::{
    Complex, Decimal,
    real::{Bounds, ComplexBallPolynomial, RealError, complex_polynomial::context},
};

/// Per-disk isolation certificates in the original input order.
///
/// Retain the input disks with the report. Every successful count is
/// uniform over all choices of the complex coefficient boxes.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct RootClusters {
    /// Counts and completeness for the original disks.
    cover: DiskCover,
    /// Outer radii and certified counts, if available, in the same order.
    expanded: Vec<(Decimal, Option<usize>)>,
}

impl RootClusters {
    /// Individual counts and coverage for the original disks.
    pub const fn cover(&self) -> &DiskCover {
        &self.cover
    }

    /// Actual outer radii and counts in input order. Each outer radius
    /// is three times the original radius rounded toward positive infinity.
    /// A count applies to this reported radius, which can be larger than
    /// the exact triple. A missing count leaves the outer boundary unknown.
    pub fn expanded_disks(&self) -> &[(Decimal, Option<usize>)] {
        &self.expanded
    }

    /// If both counts agree and are positive, return the number of
    /// interior roots counting multiplicity. For each such cluster,
    /// the closed annulus between the original and expanded circles
    /// contains no root, including on either boundary.
    ///
    /// Returns `None` for an empty disk, an out-of-bounds index, unequal
    /// counts or a missing count. See [`Self::cover`] for empty disks.
    pub fn cluster_size(&self, index: usize) -> Option<usize> {
        let inner = self.cover.counts.get(index).copied().flatten()?;
        let outer = self.expanded.get(index)?.1?;
        (inner > 0 && inner == outer).then_some(inner)
    }

    /// True for a complete original cover with every nonempty disk
    /// certified as an isolated cluster. Expanded disks may overlap.
    /// An original zero count still participates in the disjointness
    /// check, but its expanded count need not be known or zero.
    pub fn is_complete(&self) -> bool {
        self.cover.complete
            && self
                .cover
                .counts
                .iter()
                .enumerate()
                .all(|(i, k)| *k == Some(0) || self.cluster_size(i).is_some())
    }
}

impl ComplexBallPolynomial {
    /// Check up to 64 candidate disks for natural root clusters.
    ///
    /// Certify the [original cover](Self::certify_root_cover_at), then
    /// repeat the count at each center with the radius tripled outward.
    /// Matching positive counts prove that the disk and its exact triple
    /// contain the same roots with multiplicity, and both circles are
    /// free of roots. A cluster can contain repeated or distinct roots.
    /// Individual certificates remain valid for incomplete covers.
    ///
    /// ```
    /// use numkit::{Ball, Complex, Decimal as D};
    /// use numkit::real::ComplexBallPolynomial;
    ///
    /// let zero = Ball::new(D::ZERO, D::ZERO)?;
    /// let one = Complex::new(Ball::new(D::ONE, D::ZERO)?, zero.clone());
    /// let z = Complex::new(zero.clone(), zero);
    /// let p = ComplexBallPolynomial::new(&[one, z.clone(), z])?;
    /// let disks = [(Complex::new(D::ZERO, D::ZERO), D::ONE)];
    /// let report = p.certify_root_clusters_at(&disks, 16)?;
    /// assert_eq!(report.cluster_size(0), Some(2));
    /// assert!(report.is_complete());
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// As for [`Self::certify_root_cover_at`]. Arithmetic errors may
    /// also occur while expanding radii or counting in the larger disks.
    pub fn certify_root_clusters_at(
        &self,
        disks: &[(Complex<Decimal>, Decimal)],
        precision: usize,
    ) -> Result<RootClusters, RealError> {
        let cover = self.certify_root_cover_at(disks, precision)?;
        let mut cx = context(precision, 0)?;
        let three = Bounds::singleton(Decimal::from(3))?;
        let mut expanded = Vec::with_capacity(disks.len());
        for (center, radius) in disks {
            // Rounding down could miss a root just inside the true triple.
            let r = Bounds::singleton(radius.clone())?;
            let outer = r.mul_with(&three, &mut cx)?.into_bounds().1;
            let count = self.count_roots_in_disk_at(center, &outer, precision)?;
            expanded.push((outer, count));
        }
        Ok(RootClusters { cover, expanded })
    }
}

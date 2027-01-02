//! Disjoint real root isolation by exact rank differences.

use alloc::{collections::VecDeque, vec::Vec};
use core::ops::{
    Bound::{self, Excluded, Included, Unbounded},
    RangeInclusive,
};

use crate::{ConversionError, Rational, RationalPolynomial, RealRootCount, RealRootCounter};

/// One nonempty region of a [`RealRootIsolation`]. A point includes
/// its root. All nonsingleton regions exclude both endpoints.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum RealRootRegion {
    /// An input endpoint or split point that is exactly a root.
    Exact {
        /// Rational root.
        root: Rational,
        /// Multiplicity of the root.
        multiplicity: usize,
    },
    /// One distinct root inside an open interval of the requested width.
    Isolated {
        /// Excluded lower endpoint.
        lower: Rational,
        /// Excluded upper endpoint.
        upper: Rational,
        /// Multiplicity of the unique root, including even multiplicities.
        multiplicity: usize,
    },
    /// An open interval needing more splits. It either contains multiple
    /// distinct roots or has yet to meet the width target, or both.
    Unresolved {
        /// Excluded lower endpoint.
        lower: Rational,
        /// Excluded upper endpoint.
        upper: Rational,
        /// Exact root counts, even when the budget was exhausted.
        count: RealRootCount,
    },
}

impl RealRootRegion {
    /// Endpoints with their inclusion flags, suitable for
    /// [`RealRootCounter::count`].
    pub const fn bounds(&self) -> (Bound<&Rational>, Bound<&Rational>) {
        match self {
            Self::Exact { root, .. } => (Included(root), Included(root)),
            Self::Isolated { lower, upper, .. } | Self::Unresolved { lower, upper, .. } => {
                (Excluded(lower), Excluded(upper))
            }
        }
    }

    /// Exact number of roots in this region.
    pub const fn count(&self) -> RealRootCount {
        match self {
            Self::Exact { multiplicity, .. } | Self::Isolated { multiplicity, .. } => {
                RealRootCount {
                    distinct: 1,
                    with_multiplicity: *multiplicity,
                }
            }
            Self::Unresolved { count, .. } => *count,
        }
    }

    /// Sort a point before any open interval with the same lower endpoint.
    const fn endpoints(&self) -> (&Rational, &Rational) {
        match self {
            Self::Exact { root, .. } => (root, root),
            Self::Isolated { lower, upper, .. } | Self::Unresolved { lower, upper, .. } => {
                (lower, upper)
            }
        }
    }
}

/// A disjoint cover of all real roots in a closed rational interval.
/// The total count is exact regardless of the subdivision budget.
#[must_use]
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RealRootIsolation {
    /// Nonempty regions in increasing order, each with its own exact count.
    pub regions: Vec<RealRootRegion>,
    /// Total distinct and multiplicity-weighted counts on the input interval.
    pub count: RealRootCount,
    /// Number of midpoint splits used across the entire search.
    pub splits: u32,
}

impl RealRootIsolation {
    /// Whether every distinct root has its own point or an open interval
    /// no wider than the requested target.
    pub fn is_complete(&self) -> bool {
        !self
            .regions
            .iter()
            .any(|r| matches!(r, RealRootRegion::Unresolved { .. }))
    }
}

impl RationalPolynomial {
    /// Isolate all real roots using an exact Cauchy bound. For leading
    /// coefficient a and maximum magnitude M of the remaining coefficients,
    /// every root lies within radius 1 + M/|a|. The returned total therefore
    /// covers the entire real line, including when the split budget runs out.
    /// A large coefficient ratio may require many bisections.
    ///
    /// ```
    /// use numkit::{Rational as Q, RationalPolynomial as P};
    /// let p = P::new([Q::ONE, Q::ZERO, -Q::ONE]);
    /// let report = p.isolate_all_real_roots(&Q::ZERO, 3)?;
    /// assert!(report.is_complete());
    /// assert_eq!(report.count.distinct, 2);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for the zero polynomial
    /// or a negative width target.
    pub fn isolate_all_real_roots(
        &self,
        max_width: &Rational,
        limit: u32,
    ) -> Result<RealRootIsolation, ConversionError> {
        let radius = self.cauchy_radius()?;
        self.isolate_real_roots(-&radius..=radius, max_width, limit)
    }

    /// Bound every real root by one plus the largest magnitude ratio
    /// of a lower coefficient to the leading coefficient.
    pub(crate) fn cauchy_radius(&self) -> Result<Rational, ConversionError> {
        let Some((lead, rest)) = self.coefficients().split_first() else {
            return Err(ConversionError::Invalid);
        };
        let largest = rest
            .iter()
            .map(|c| if *c < Rational::ZERO { -c } else { c.clone() })
            .max()
            .unwrap_or(Rational::ZERO);
        let ratio = largest.checked_div(lead)?;
        Ok(if ratio < Rational::ZERO {
            Rational::ONE - ratio
        } else {
            Rational::ONE + ratio
        })
    }

    /// Isolate real roots on a closed interval using exact rational
    /// subdivision. See [`RealRootCounter::isolate`] to reuse the Sturm
    /// chains for multiple queries.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for the zero polynomial,
    /// a reversed interval or a negative width target.
    pub fn isolate_real_roots(
        &self,
        domain: RangeInclusive<Rational>,
        max_width: &Rational,
        limit: u32,
    ) -> Result<RealRootIsolation, ConversionError> {
        validate(&domain, max_width)?;
        self.real_root_counter()
            .ok_or(ConversionError::Invalid)?
            .isolate(domain, max_width, limit)
    }
}

/// Reject invalid searches before constructing the Sturm chains.
fn validate(domain: &RangeInclusive<Rational>, width: &Rational) -> Result<(), ConversionError> {
    if domain.start() > domain.end() || *width < Rational::ZERO {
        return Err(ConversionError::Invalid);
    }
    Ok(())
}

/// Subtract nested exact root ranks in both counting conventions.
const fn difference(high: RealRootCount, low: RealRootCount) -> RealRootCount {
    RealRootCount {
        distinct: high.distinct - low.distinct,
        with_multiplicity: high.with_multiplicity - low.with_multiplicity,
    }
}

/// Reuse these ranks in both adjacent regions.
#[derive(Clone)]
struct Cut {
    /// Rational endpoint of a subinterval.
    x: Rational,
    /// Number of roots strictly below x.
    below: RealRootCount,
    /// Number of roots at or below x.
    through: RealRootCount,
}

impl RealRootCounter {
    /// Record a root at this endpoint separately from the adjacent open intervals.
    fn cut(&self, x: Rational, regions: &mut Vec<RealRootRegion>) -> Cut {
        let below = self.count((Unbounded, Excluded(&x)));
        let through = self.count((Unbounded, Included(&x)));
        if through.distinct > below.distinct {
            regions.push(RealRootRegion::Exact {
                root: x.clone(),
                multiplicity: through.with_multiplicity - below.with_multiplicity,
            });
        }
        Cut { x, below, through }
    }

    /// Isolate every real root on a finite closed domain. Each open
    /// interval with one distinct root and width ≤ `max_width` is
    /// isolated, even when the root has even multiplicity. Zero width
    /// requests exact points and leaves other regions unresolved.
    ///
    /// Endpoint checks cost no splits. Subdivide breadth first with at
    /// most `limit` midpoint splits. Each endpoint or midpoint needs
    /// two exact rank queries. A zero budget still gives the exact count
    /// and separates any endpoint roots. See [`RealRootIsolation::is_complete`].
    /// Bound the degree, coefficient sizes and split budget for untrusted
    /// inputs. The bit lengths of rational endpoints can grow with depth.
    ///
    /// ```
    /// use numkit::{Rational as Q, RationalPolynomial as P, RealRootRegion};
    /// let f = P::new([Q::ONE, Q::ZERO, Q::from_integer(-2)]);
    /// let counter = (&f * &f).real_root_counter().unwrap();
    /// let report = counter.isolate(-Q::from_integer(2)..=Q::from_integer(2), &Q::new(1,8)?, 10)?;
    /// assert!(report.is_complete());
    /// assert_eq!(report.count.distinct, 2);
    /// for region in report.regions {
    ///     assert_eq!(counter.count(region.bounds()), region.count());
    ///     assert!(matches!(region, RealRootRegion::Isolated { multiplicity: 2, .. }));
    /// }
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] on a reversed domain or
    /// a negative width target.
    pub fn isolate(
        &self,
        domain: RangeInclusive<Rational>,
        max_width: &Rational,
        limit: u32,
    ) -> Result<RealRootIsolation, ConversionError> {
        validate(&domain, max_width)?;
        let (a, b) = domain.into_inner();
        let mut regions = Vec::new();
        let left = self.cut(a, &mut regions);
        if left.x == b {
            return Ok(RealRootIsolation {
                regions,
                count: difference(left.through, left.below),
                splits: 0,
            });
        }
        let right = self.cut(b, &mut regions);
        let count = difference(right.through, left.below);
        let mut queue = VecDeque::from([(left, right)]);
        let mut splits = 0;
        let half = Rational::new(1, 2)?;
        while let Some((left, right)) = queue.pop_front() {
            let interior = difference(right.below, left.through);
            if interior.distinct == 0 {
                continue;
            }
            if interior.distinct == 1 && &right.x - &left.x <= *max_width {
                regions.push(RealRootRegion::Isolated {
                    lower: left.x,
                    upper: right.x,
                    multiplicity: interior.with_multiplicity,
                });
            } else if splits == limit {
                regions.push(RealRootRegion::Unresolved {
                    lower: left.x,
                    upper: right.x,
                    count: interior,
                });
            } else {
                let mid = (&left.x + &right.x) * &half;
                let center = self.cut(mid, &mut regions);
                if left.through.distinct < center.below.distinct {
                    queue.push_back((left, center.clone()));
                }
                if center.through.distinct < right.below.distinct {
                    queue.push_back((center, right));
                }
                splits += 1;
            }
        }
        regions.sort_unstable_by(|a, b| a.endpoints().cmp(&b.endpoints()));
        Ok(RealRootIsolation {
            regions,
            count,
            splits,
        })
    }
}

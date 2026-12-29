//! Simultaneous interval inequalities for the box minimizer.

use alloc::vec::Vec;

use crate::{
    Context, Decimal,
    real::{
        Bounds, RealError,
        workspace::{max_elements, try_as_array, try_into_array, try_vec, try_vec_from_slice},
    },
};

/// Maximum number of simultaneous inequalities.
pub const MAX_CONSTRAINTS: usize =
    max_elements::<Bounds>(isize::MAX as usize).saturating_sub(1);

/// Enclosures of f and each gᵢ in the restrictions gᵢ ≤ 0.
#[derive(Clone, Debug, PartialEq)]
pub struct Values<const M: usize> {
    /// Objective enclosure.
    pub objective: Bounds,
    /// Constraint enclosures, in the same order throughout the search.
    pub constraints: [Bounds; M],
}

/// Dynamic objective and constraint enclosures used inside the partition search.
#[derive(Clone, Debug)]
pub(super) struct RawValues {
    /// Objective enclosure.
    pub(super) objective: Bounds,
    /// Constraint enclosures in callback order.
    pub(super) constraints: Vec<Bounds>,
}

impl RawValues {
    /// Convert fixed-array callback values into dynamic storage.
    pub(super) fn from_values<const M: usize>(values: Values<M>) -> Result<Self, RealError> {
        let mut constraints = try_vec(M)?;
        constraints.extend(values.constraints);
        Ok(Self {
            objective: values.objective,
            constraints,
        })
    }

    /// Convert dynamic storage back into the public fixed-array report type.
    pub(super) fn into_values<const M: usize>(self) -> Result<Values<M>, RealError> {
        Ok(Values {
            objective: self.objective,
            constraints: try_into_array(self.constraints)?,
        })
    }

    /// Clone using fallible constraint storage.
    pub(super) fn try_clone(&self) -> Result<Self, RealError> {
        Ok(Self {
            objective: self.objective.clone(),
            constraints: try_vec_from_slice(&self.constraints)?,
        })
    }

    /// Check constraint count and endpoint precision for the objective and all constraints.
    pub(super) fn check(&self, expected: usize) -> Result<(), RealError> {
        if self.constraints.len() != expected {
            return Err(RealError::Domain);
        }
        super::check(&self.objective)?;
        self.constraints.iter().try_for_each(super::check)
    }

    /// Test whether corresponding ranges overlap.
    pub(super) fn compatible(&self, other: &Self) -> bool {
        self.constraints.len() == other.constraints.len()
            && super::overlap(&self.objective, &other.objective)
            && self
                .constraints
                .iter()
                .zip(&other.constraints)
                .all(|(a, b)| super::overlap(a, b))
    }

    /// Intersect each enclosure with the corresponding range.
    pub(super) fn restrict(mut self, bound: &Self) -> Result<Self, RealError> {
        if self.constraints.len() != bound.constraints.len() {
            return Err(RealError::Domain);
        }
        self.objective = self
            .objective
            .intersection(bound.objective.clone())
            .ok_or(RealError::Domain)?;
        for (a, b) in self.constraints.iter_mut().zip(&bound.constraints) {
            *a = a.clone().intersection(b.clone()).ok_or(RealError::Domain)?;
        }
        Ok(self)
    }

    /// Whether at least one inequality is provably violated.
    pub(super) fn excludes(&self) -> bool {
        self.constraints
            .iter()
            .any(|g| *g.as_bounds().0 > Decimal::ZERO)
    }

    /// Whether all inequalities hold throughout their enclosures.
    pub(super) fn certified(&self) -> bool {
        self.constraints
            .iter()
            .all(|g| *g.as_bounds().1 <= Decimal::ZERO)
    }
}

/// Evidence obtained when minimizing under simultaneous inequalities.
#[derive(Clone, Debug, PartialEq)]
pub enum ConstrainedOutcome<const N: usize, const M: usize> {
    /// Each leaf has a constraint that is strictly positive throughout.
    Infeasible,
    /// Feasibility remains undecided. No upper bound has been established.
    Unresolved {
        /// Lower bound on the constrained infimum **if** a feasible point exists.
        lower_bound: Decimal,
    },
    /// A point satisfies all inequalities, with a certified objective gap.
    Feasible {
        /// Certified feasible point with least upper value, first on ties.
        point: [Decimal; N],
        /// Enclosures at this point. Each constraint upper endpoint is ≤ 0.
        values: Values<M>,
        /// Bounds on the constrained infimum, up to the point's upper objective.
        minimum: Bounds,
        /// Upper bound on f(point) minus the constrained infimum.
        gap: Decimal,
    },
}

/// Dynamic counterpart of [`ConstrainedOutcome`] for internal workspace storage.
#[expect(
    clippy::large_enum_variant,
    reason = "transient internal report unpacked immediately at the public return boundary"
)]
pub(super) enum RawOutcome {
    /// Each leaf has a constraint that is strictly positive throughout.
    Infeasible,
    /// Feasibility remains undecided. No upper bound has been established.
    Unresolved {
        /// Lower bound on the constrained infimum **if** a feasible point exists.
        lower_bound: Decimal,
    },
    /// A point satisfies all inequalities, with a certified objective gap.
    Feasible {
        /// Certified feasible point with least upper value, first on ties.
        point: Vec<Decimal>,
        /// Enclosures at this point. Each constraint upper endpoint is ≤ 0.
        values: RawValues,
        /// Bounds on the constrained infimum, up to the point's upper objective.
        minimum: Bounds,
        /// Upper bound on f(point) minus the constrained infimum.
        gap: Decimal,
    },
}

/// Reason for terminating a constrained search.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ConstrainedStop {
    /// The feasible set is provably empty.
    Infeasible,
    /// Feasibility is certified and the absolute gap meets the target.
    Target,
    /// No more splits were allowed.
    Budget,
    /// No candidate box had a representable interior midpoint.
    Stalled,
}

/// Outcome and costs of a constrained minimization.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct ConstrainedReport<const N: usize, const M: usize> {
    /// Bounds or proof of infeasibility.
    pub outcome: ConstrainedOutcome<N, M>,
    /// Number of completed binary subdivisions.
    pub splits: usize,
    /// Final boxes excluded by strict inequality violation.
    pub infeasible_boxes: usize,
    /// Other final boxes strictly worse than the chosen feasible point.
    pub pruned: usize,
    /// Calls returning all function ranges on a box.
    pub box_evaluations: usize,
    /// Calls returning all values at a point, skipping duplicates.
    pub point_evaluations: usize,
    /// Why the search ended.
    pub stop: ConstrainedStop,
}

/// Dynamic counterpart of [`ConstrainedReport`] for internal workspace storage.
pub(super) struct RawConstrainedReport {
    /// Bounds or proof of infeasibility.
    pub(super) outcome: RawOutcome,
    /// Number of completed binary subdivisions.
    pub(super) splits: usize,
    /// Final boxes excluded by strict inequality violation.
    pub(super) infeasible_boxes: usize,
    /// Other final boxes strictly worse than the chosen feasible point.
    pub(super) pruned: usize,
    /// Calls returning all function ranges on a box.
    pub(super) box_evaluations: usize,
    /// Calls returning all values at a point, skipping duplicates.
    pub(super) point_evaluations: usize,
    /// Why the search ended.
    pub(super) stop: ConstrainedStop,
}

/// Bound the infimum of f under 1–[`MAX_CONSTRAINTS`] simultaneous inequalities gᵢ ≤ 0.
///
/// Each callback must enclose the same f and gᵢ on **all** supplied inputs,
/// including infeasible points. The box callback must include every point
/// of each closed box. Use rigorous bounds that account for rounding.
/// Each gets a fresh context at the specified precision.
///
/// A box is excluded only when a constraint lower endpoint is strictly
/// positive. A point sets an upper bound only when every constraint upper
/// endpoint is nonpositive. Both checks use intersections with all known
/// containing box ranges. Before the first such point, split shallower
/// boxes first, breaking ties by the objective lower bound. Afterwards use
/// the search order of [`super::minimize`].
///
/// If no feasible point is certified, the lower bound is conditional on
/// feasibility unless all leaves were excluded. Even a nonempty feasible
/// set may remain unresolved, for example at a nondecimal equality.
///
/// ```
/// use numkit::{Context, Decimal as D};
/// use numkit::real::{Bounds, RealError, global::{ConstrainedOutcome, Values, minimize_constrained}};
///
/// // Minimize x on [0,2] subject to 1−x ≤ 0.
/// let values = |x: &Bounds, mut cx: Context| -> Result<_, RealError> {
///     let g = Bounds::singleton(D::ONE)?.sub_with(x, &mut cx)?;
///     Ok(Values { objective: x.clone(), constraints: [g] })
/// };
/// let target = D::new(125, 3);
/// let r = minimize_constrained(&[Bounds::new(D::ZERO, D::from(2))?], 16, &target, 4,
///     |[x], cx| values(x, cx),
///     |[x], cx| values(&Bounds::singleton(x.clone())?, cx),
/// )?;
/// let ConstrainedOutcome::Feasible {point, gap, ..} = r.outcome else { panic!() };
/// assert_eq!(point, [D::ONE]);
/// assert_eq!(gap, target);
/// # Ok::<(), RealError>(())
/// ```
///
/// # Errors
///
/// Returns [`RealError::Limit`] outside 1–[`MAX_CONSTRAINTS`] constraints or the work limits
/// of [`super::minimize`]. Invalid targets and detected contradictions give
/// [`RealError::Domain`]. Arithmetic and callback failures propagate.
pub fn minimize_constrained<const N: usize, const M: usize>(
    domain: &[Bounds; N],
    precision: usize,
    target: &Decimal,
    max_splits: usize,
    mut range: impl FnMut(&[Bounds; N], Context) -> Result<Values<M>, RealError>,
    mut evaluate: impl FnMut(&[Decimal; N], Context) -> Result<Values<M>, RealError>,
) -> Result<ConstrainedReport<N, M>, RealError> {
    if !(1..=MAX_CONSTRAINTS).contains(&M) {
        return Err(RealError::Limit);
    }
    let result = super::search_slices(
        domain,
        M,
        precision,
        target,
        max_splits,
        &mut |box_domain, cx| RawValues::from_values(range(try_as_array(box_domain)?, cx)?),
        &mut |point, cx| RawValues::from_values(evaluate(try_as_array(point)?, cx)?),
    )?;
    let outcome = match result.outcome {
        RawOutcome::Infeasible => ConstrainedOutcome::Infeasible,
        RawOutcome::Unresolved { lower_bound } => ConstrainedOutcome::Unresolved { lower_bound },
        RawOutcome::Feasible {
            point,
            values,
            minimum,
            gap,
        } => ConstrainedOutcome::Feasible {
            point: try_into_array(point)?,
            values: values.into_values()?,
            minimum,
            gap,
        },
    };
    Ok(ConstrainedReport {
        outcome,
        splits: result.splits,
        infeasible_boxes: result.infeasible_boxes,
        pruned: result.pruned,
        box_evaluations: result.box_evaluations,
        point_evaluations: result.point_evaluations,
        stop: result.stop,
    })
}

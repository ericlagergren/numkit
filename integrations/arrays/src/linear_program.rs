//! Two-phase simplex with exact primal, dual and alternative certificates.
use core::fmt;

use numkit::Rational;

/// Failure to certify a linear program.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum LpError {
    /// The lengths of b or c do not match the matrix.
    Shape {
        /// Rows of A.
        rows: usize,
        /// Columns of A.
        columns: usize,
        /// Entries of b.
        rhs: usize,
        /// Entries of c.
        objective: usize,
    },
    /// Dimension, coefficient or requested pivot budget outside the limits.
    Limit,
    /// A further pivot is needed, including during phase-one cleanup.
    PivotLimit {
        /// Total number of completed pivots.
        pivots: usize,
    },
    /// An internal invariant or independent witness check failed.
    VerificationFailed,
}

impl fmt::Display for LpError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Shape {
                rows,
                columns,
                rhs,
                objective,
            } => write!(
                f,
                "expected {rows} bounds and {columns} objective coefficients, got {rhs} and {objective}"
            ),
            Self::Limit => f.write_str("linear program size, coefficient or pivot limit exceeded"),
            Self::PivotLimit { pivots } => {
                write!(f, "linear program needs further work after {pivots} pivots")
            }
            Self::VerificationFailed => {
                f.write_str("could not verify the linear program certificate")
            }
        }
    }
}

impl core::error::Error for LpError {}

/// Exact witness for maximizing cᵀx subject to Ax ≤ b and x ≥ 0.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum LpCertificate {
    /// Optimal primal and dual points with matching objective values.
    Optimal {
        /// Nonnegative vector x in input column order.
        solution: Vec<Rational>,
        /// Exact optimum cᵀx = bᵀy.
        objective: Rational,
        /// Nonnegative b − Ax in input row order.
        slack: Vec<Rational>,
        /// Nonnegative inequality multipliers y in input row order.
        dual: Vec<Rational>,
        /// Nonnegative Aᵀy − c in input column order.
        dual_slack: Vec<Rational>,
    },
    /// No feasible point exists.
    Infeasible {
        /// Farkas multipliers y ≥ 0, Aᵀy ≥ 0, bᵀy = −1.
        multipliers: Vec<Rational>,
    },
    /// The objective is unbounded above.
    Unbounded {
        /// Feasible initial point x.
        point: Vec<Rational>,
        /// Nonnegative direction d with Ad ≤ 0 and cᵀd = 1.
        ray: Vec<Rational>,
    },
}

/// Certified outcome of an exact simplex solve.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LinearProgram {
    /// Pivots across both phases, including artificial-variable cleanup.
    pub pivots: usize,
    /// Witness checked against the original constraints and objective.
    pub certificate: LpCertificate,
}

/// Small dense linear programs over exact rationals.
pub trait ExactLinearProgram {
    /// Maximize cᵀx for Ax ≤ b and x ≥ 0, taking this matrix as A.
    /// Signed right-hand sides are allowed. Both phases use Bland's
    /// pivot rules and share the `max_pivots` budget. Infeasibility and
    /// unboundedness are certified outcomes.
    ///
    /// # Errors
    ///
    /// Rejects inconsistent lengths, dimensions above 32, budgets above
    /// 4096, reduced input components above 512 bits or arithmetic results
    /// above 8192 bits per reduced component. Also reports exhaustion of
    /// the pivot budget and unsuccessful certificate checks.
    fn exact_maximize(
        &self,
        b: &[Rational],
        c: &[Rational],
        max_pivots: usize,
    ) -> Result<LinearProgram, LpError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod tableau;

#[cfg(feature = "ndarray")]
impl<S: ndarray::Data<Elem = Rational>> ExactLinearProgram for ndarray::ArrayBase<S, ndarray::Ix2> {
    fn exact_maximize(
        &self,
        b: &[Rational],
        c: &[Rational],
        max_pivots: usize,
    ) -> Result<LinearProgram, LpError> {
        tableau::solve(self.dim(), self, b, c, max_pivots)
    }
}

#[cfg(feature = "nalgebra")]
impl<R: nalgebra::Dim, C: nalgebra::Dim, S: nalgebra::Storage<Rational, R, C>> ExactLinearProgram
    for nalgebra::Matrix<Rational, R, C, S>
{
    fn exact_maximize(
        &self,
        b: &[Rational],
        c: &[Rational],
        max_pivots: usize,
    ) -> Result<LinearProgram, LpError> {
        tableau::solve(self.shape(), self, b, c, max_pivots)
    }
}

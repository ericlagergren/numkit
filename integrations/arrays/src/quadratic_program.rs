//! Small strictly convex quadratic programs with exact KKT certificates.
use core::fmt;

use numkit::Rational;

use crate::LpError;

/// Failure to certify a strictly convex quadratic program.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum QpError {
    /// A is m by n, requiring an n by n Hessian, n costs and m bounds.
    Shape {
        /// Shape of A.
        constraints: (usize, usize),
        /// Shape of H.
        hessian: (usize, usize),
        /// Length of c.
        linear: usize,
        /// Length of b.
        bounds: usize,
    },
    /// Dimension, budget or rational component limit exceeded.
    Limit,
    /// The Hessian is asymmetric.
    Asymmetric,
    /// The symmetric Hessian has a nonpositive elimination pivot.
    NotPositiveDefinite,
    /// Linear feasibility checking failed or exhausted its pivot budget.
    Feasibility(LpError),
    /// Another subset of active constraints is needed.
    ActiveSetLimit {
        /// Completed feasibility pivots.
        pivots: usize,
        /// Subsets already tested, including singular subsets.
        active_sets: usize,
    },
    /// An internal invariant or independent witness check failed.
    VerificationFailed,
}

impl fmt::Display for QpError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Shape {
                constraints,
                hessian,
                linear,
                bounds,
            } => write!(
                f,
                "incompatible shapes A={constraints:?}, H={hessian:?}, c={linear}, b={bounds}"
            ),
            Self::Limit => {
                f.write_str("quadratic program size, coefficient or budget limit exceeded")
            }
            Self::Asymmetric => f.write_str("Hessian must be symmetric"),
            Self::NotPositiveDefinite => f.write_str("Hessian must be positive definite"),
            Self::Feasibility(error) => write!(f, "linear feasibility check failed ({error})"),
            Self::ActiveSetLimit {
                pivots,
                active_sets,
            } => write!(
                f,
                "quadratic program needs further work after {pivots} pivots and {active_sets} active sets"
            ),
            Self::VerificationFailed => {
                f.write_str("could not verify the quadratic program certificate")
            }
        }
    }
}

impl core::error::Error for QpError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        if let Self::Feasibility(error) = self {
            Some(error)
        } else {
            None
        }
    }
}

/// Witness for minimizing ½xᵀHx + cᵀx subject to Ax ≤ b and x ≥ 0.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum QpCertificate {
    /// Unique minimizer and a set of complementary nonnegative multipliers.
    Optimal {
        /// Nonnegative solution x in input column order.
        solution: Vec<Rational>,
        /// Common primal and dual value ½xᵀHx + cᵀx = −½xᵀHx − bᵀy.
        objective: Rational,
        /// Nonnegative slacks b − Ax, with yᵀ(b − Ax) = 0.
        slack: Vec<Rational>,
        /// Nonnegative inequality multipliers y in input row order.
        dual: Vec<Rational>,
        /// Nonnegative bound multipliers z = Hx + c + Aᵀy, with zᵀx = 0.
        dual_slack: Vec<Rational>,
    },
    /// No feasible point exists.
    Infeasible {
        /// Farkas multipliers y ≥ 0 with Aᵀy ≥ 0 and bᵀy = −1.
        multipliers: Vec<Rational>,
    },
}

/// Certified outcome of a strictly convex quadratic program.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct QuadraticProgram {
    /// Pivots used to establish feasibility or infeasibility.
    pub pivots: usize,
    /// Subsets tested, including the empty set and any singular subsets.
    /// Zero for an infeasibility certificate.
    pub active_sets: usize,
    /// Witness checked against the original problem.
    pub certificate: QpCertificate,
}

/// Strictly convex quadratic programs with rational data.
pub trait ExactQuadraticProgram<Hessian> {
    /// Minimize ½xᵀHx + cᵀx for Ax ≤ b and x ≥ 0, taking this matrix as A.
    /// H must be symmetric positive definite. Both b and c may be signed.
    ///
    /// The linear feasibility phase uses at most `max_pivots` pivots.
    /// For feasible problems, try at most `max_active_sets` subsets of the
    /// rows of A followed by −I, by increasing size then lexicographic order.
    /// A full search requires at most 14,893 subsets.
    ///
    /// # Errors
    ///
    /// Rejects incompatible lengths, invalid Hessians, more than 10 rows
    /// or 6 columns of A, budgets above 4096 pivots or 16,384 subsets,
    /// input components above 512 bits or reduced arithmetic components
    /// above 8192 bits. Also reports exhausted budgets and failed checks.
    fn exact_minimize(
        &self,
        hessian: &Hessian,
        c: &[Rational],
        b: &[Rational],
        max_pivots: usize,
        max_active_sets: usize,
    ) -> Result<QuadraticProgram, QpError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod solver;

#[cfg(feature = "ndarray")]
impl<S: ndarray::Data<Elem = Rational>, T: ndarray::Data<Elem = Rational>>
    ExactQuadraticProgram<ndarray::ArrayBase<T, ndarray::Ix2>>
    for ndarray::ArrayBase<S, ndarray::Ix2>
{
    fn exact_minimize(
        &self,
        hessian: &ndarray::ArrayBase<T, ndarray::Ix2>,
        c: &[Rational],
        b: &[Rational],
        max_pivots: usize,
        max_active_sets: usize,
    ) -> Result<QuadraticProgram, QpError> {
        solver::Problem {
            a: self,
            hessian,
            c,
            b,
        }
        .solve(self.dim(), hessian.dim(), max_pivots, max_active_sets)
    }
}

#[cfg(feature = "nalgebra")]
impl<
    R: nalgebra::Dim,
    C: nalgebra::Dim,
    S: nalgebra::Storage<Rational, R, C>,
    U: nalgebra::Dim,
    V: nalgebra::Dim,
    T: nalgebra::Storage<Rational, U, V>,
> ExactQuadraticProgram<nalgebra::Matrix<Rational, U, V, T>>
    for nalgebra::Matrix<Rational, R, C, S>
{
    fn exact_minimize(
        &self,
        hessian: &nalgebra::Matrix<Rational, U, V, T>,
        c: &[Rational],
        b: &[Rational],
        max_pivots: usize,
        max_active_sets: usize,
    ) -> Result<QuadraticProgram, QpError> {
        solver::Problem {
            a: self,
            hessian,
            c,
            b,
        }
        .solve(self.shape(), hessian.shape(), max_pivots, max_active_sets)
    }
}

//! Sparse conjugate gradients in exact rational arithmetic.

use numkit::Rational as Q;

use super::{
    CscMatrix, CsrMatrix, DEFAULT_SPARSE_BYTES, SparseError, Storage, budget, buffer, bytes,
    iterative::{SparseSolveError, apply, dot, validate},
};

/// Why the exact conjugate-gradient iteration stopped.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CgStop {
    /// The Euclidean residual norm is at most the absolute tolerance.
    Converged,
    /// The residual remains above tolerance at the step limit.
    StepLimit,
    /// The current search direction contradicts positive definiteness.
    /// The failed step did not change the solution.
    NonPositiveCurvature {
        /// Exact pᵀAp for the nonzero search direction p.
        curvature: Q,
    },
}

/// Last completed iterate of the exact conjugate-gradient method.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CgReport {
    /// Coefficients in input-column order, initially zero.
    pub solution: Vec<Q>,
    /// Squared Euclidean norm of b − A x, including on early exit.
    pub residual_squared: Q,
    /// Number of completed updates.
    pub steps: usize,
    /// Convergence, budget exhaustion or a detected breakdown.
    pub stop: CgStop,
}

// After the symmetry check, either storage order gives the rows of A.
// The transpose may omit an explicitly stored zero. Every nonzero must
// have an equal stored counterpart, including when the reverse is zero.
fn symmetric<T: PartialEq>(a: &Storage<T>, csc: bool, zero: &T) -> Result<(), SparseSolveError> {
    for (i, pair) in a.offsets.windows(2).enumerate() {
        for k in pair[0]..pair[1] {
            let j = a.indices[k];
            if i == j || &a.values[k] == zero {
                continue;
            }
            let range = a.offsets[j]..a.offsets[j + 1];
            let equal = a.indices[range.clone()]
                .binary_search(&i)
                .is_ok_and(|index| a.values[range.start + index] == a.values[k]);
            if !equal {
                let (row, column) = if csc { (j, i) } else { (i, j) };
                return Err(SparseSolveError::Asymmetric { row, column });
            }
        }
    }
    Ok(())
}

fn solve(
    a: &Storage<Q>,
    csc: bool,
    b: &[Q],
    tolerance: &Q,
    max_steps: usize,
    limit: usize,
) -> Result<CgReport, SparseSolveError> {
    validate(a, csc, b.len(), tolerance)?;
    let n = a.segments;
    let required = bytes::<Q>(n)?.checked_mul(4).ok_or(SparseError::Capacity)?;
    budget(required, limit)?;
    symmetric(a, csc, &Q::ZERO)?;

    let mut solution = buffer(n)?;
    let mut residual = buffer(n)?;
    let mut direction = buffer(n)?;
    let mut image = buffer(n)?;
    solution.resize(n, Q::ZERO);
    residual.extend_from_slice(b);
    direction.extend_from_slice(b);
    image.resize(n, Q::ZERO);

    let target = tolerance * tolerance;
    let mut residual_squared = dot(b, b);
    let mut steps = 0;
    let stop = loop {
        if residual_squared <= target {
            break CgStop::Converged;
        }
        if steps == max_steps.min(n) {
            break CgStop::StepLimit;
        }
        // Apply A to p without allocating a new vector for each step.
        apply(a, csc, &direction, &mut image);
        let curvature = dot(&direction, &image);
        if curvature <= Q::ZERO {
            break CgStop::NonPositiveCurvature { curvature };
        }
        let alpha = &residual_squared / &curvature;
        for (((x, r), p), q) in solution
            .iter_mut()
            .zip(&mut residual)
            .zip(&direction)
            .zip(&image)
        {
            *x += &alpha * p;
            *r -= &alpha * q;
        }
        steps += 1;
        let next = dot(&residual, &residual);
        // The old squared norm was strictly above a nonnegative target.
        if next > target && steps < max_steps.min(n) {
            let beta = &next / &residual_squared;
            for (p, r) in direction.iter_mut().zip(&residual) {
                *p = r + &beta * &*p;
            }
        }
        residual_squared = next;
    };
    Ok(CgReport {
        solution,
        residual_squared,
        steps,
        stop,
    })
}

macro_rules! cg {
    ($name:ident, $csc:expr) => {
        impl $name<Q> {
            /// Solve A x = b from x = 0 by exact conjugate gradients.
            /// The caller must supply a symmetric positive-definite matrix.
            /// Symmetry is checked. Positive definiteness is assumed.
            /// A nonpositive curvature encountered during iteration returns
            /// the last completed iterate and [`CgStop::NonPositiveCurvature`].
            ///
            /// Stop at ‖b − A x‖₂ ≤ `tolerance` or after at most the smaller
            /// of `max_steps` and the order of the matrix. Test convergence
            /// first, including on the initial vector and on the final step.
            /// Check [`CgReport::stop`] before treating the output as solved.
            ///
            /// # Errors
            ///
            /// Rejects rectangular or asymmetric matrices, response length
            /// mismatches, negative tolerance, and failure to reserve the
            /// four working vectors within [`DEFAULT_SPARSE_BYTES`].
            pub fn conjugate_gradient(
                &self,
                b: &[Q],
                tolerance: &Q,
                max_steps: usize,
            ) -> Result<CgReport, SparseSolveError> {
                self.conjugate_gradient_with_limit(b, tolerance, max_steps, DEFAULT_SPARSE_BYTES)
            }

            /// As [`Self::conjugate_gradient`] with an explicit byte budget
            /// for the four vectors of rationals, including the solution.
            /// This excludes internal coefficient allocations. Exact
            /// numerator and denominator bit lengths can grow considerably.
            ///
            /// # Errors
            ///
            /// As for [`Self::conjugate_gradient`], using `limit` bytes.
            pub fn conjugate_gradient_with_limit(
                &self,
                b: &[Q],
                tolerance: &Q,
                max_steps: usize,
                limit: usize,
            ) -> Result<CgReport, SparseSolveError> {
                solve(&self.0, $csc, b, tolerance, max_steps, limit)
            }
        }
    };
}
cg!(CsrMatrix, false);
cg!(CscMatrix, true);

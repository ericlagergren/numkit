//! Restarted GMRES by orthogonalizing exact rational images.
use numkit::Rational as Q;

use super::{
    CscMatrix, CsrMatrix, DEFAULT_SPARSE_BYTES, SparseError, SparseSolveError, Storage, budget,
    buffer, bytes,
    iterative::{apply, dot, validate},
};

/// Why restarted GMRES stopped.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum GmresStop {
    /// The Euclidean residual norm is at most the absolute tolerance.
    Converged,
    /// The step budget was exhausted above tolerance.
    StepLimit,
    /// The next image belongs to the span of earlier images. The
    /// residual is above tolerance and no further Krylov directions
    /// in this cycle can improve it.
    InvariantSubspace,
    /// A complete cycle left the residual unchanged. Restarting from
    /// that residual would repeat exactly the same cycle.
    Stagnation,
}

/// Last completed minimum-residual iterate.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GmresReport {
    /// Coefficients in input-column order, initially zero.
    pub solution: Vec<Q>,
    /// Exact squared Euclidean norm of b − A x.
    pub residual_squared: Q,
    /// Completed projections, including any with zero coefficient.
    pub steps: usize,
    /// Number of new cycles started after the initial cycle.
    pub restarts: usize,
    /// Stopping condition.
    pub stop: GmresStop,
}

// Orthogonalize A p against the stored images, updating p with the
// same coefficients. The resulting pair still satisfies w = A p.
fn project(prior: &[Q], p: &mut [Q], w: &mut [Q]) {
    for pair in prior.chunks_exact(2 * p.len()) {
        let (direction, image) = pair.split_at(p.len());
        let numerator = dot(w, image);
        if numerator == Q::ZERO {
            continue;
        }
        // Only previously accepted nonzero images enter the basis.
        let beta = numerator / dot(image, image);
        for ((u, v), (x, y)) in p
            .iter_mut()
            .zip(w.iter_mut())
            .zip(direction.iter().zip(image))
        {
            *u -= &beta * x;
            *v -= &beta * y;
        }
    }
}

fn solve(
    a: &Storage<Q>,
    csc: bool,
    b: &[Q],
    tolerance: &Q,
    restart: usize,
    max_steps: usize,
    limit: usize,
) -> Result<GmresReport, SparseSolveError> {
    validate(a, csc, b.len(), tolerance)?;
    if restart == 0 {
        return Err(SparseSolveError::ZeroRestart);
    }
    let n = b.len();
    let width = restart.min(n).min(max_steps);
    let slots = n
        .checked_mul(width)
        .and_then(|v| v.checked_mul(2))
        .ok_or(SparseError::Capacity)?;
    let basis_bytes = bytes::<Q>(slots)?;
    let required = bytes::<Q>(n)?
        .checked_mul(2)
        .and_then(|v| v.checked_add(basis_bytes))
        .ok_or(SparseError::Capacity)?;
    budget(required, limit)?;
    let mut basis = buffer(slots)?;
    let mut solution = buffer(n)?;
    let mut residual = buffer(n)?;
    basis.resize(slots, Q::ZERO);
    solution.resize(n, Q::ZERO);
    residual.extend_from_slice(b);

    let target = tolerance * tolerance;
    let mut residual_squared = dot(b, b);
    let mut steps = 0;
    let mut restarts = 0;
    let stop = 'cycles: loop {
        if residual_squared <= target {
            break GmresStop::Converged;
        }
        if steps == max_steps {
            break GmresStop::StepLimit;
        }
        let initial = residual_squared.clone();
        for j in 0..width {
            // Each new direction starts from the previous image, even
            // if the previous projection did not reduce the residual.
            let (prior, current) = basis.split_at_mut(2 * n * j);
            let (p, w) = current[..2 * n].split_at_mut(n);
            if j == 0 {
                p.clone_from_slice(&residual);
            } else {
                p.clone_from_slice(&prior[prior.len() - n..]);
            }
            apply(a, csc, p, w);
            project(prior, p, w);
            let norm = dot(w, w);
            if norm == Q::ZERO {
                break 'cycles GmresStop::InvariantSubspace;
            }
            let alpha = dot(&residual, w) / norm;
            for ((x, r), (u, v)) in solution
                .iter_mut()
                .zip(&mut residual)
                .zip(p.iter().zip(w.iter()))
            {
                *x += &alpha * u;
                *r -= &alpha * v;
            }
            steps += 1;
            residual_squared = dot(&residual, &residual);
            if residual_squared <= target {
                break 'cycles GmresStop::Converged;
            }
            if steps == max_steps {
                break 'cycles GmresStop::StepLimit;
            }
        }
        if residual_squared == initial {
            break GmresStop::Stagnation;
        }
        restarts += 1;
    };
    Ok(GmresReport {
        solution,
        residual_squared,
        steps,
        restarts,
        stop,
    })
}

macro_rules! gmres {
    ($name:ident, $csc:expr) => {
        impl $name<Q> {
            /// Solve a square system A x = b from x = 0 by restarted
            /// GMRES. Each completed step minimizes the Euclidean
            /// residual norm over the current affine Krylov space.
            /// No symmetry or positive definiteness is required.
            ///
            /// Stop at ‖b − A x‖₂ ≤ `tolerance` or after `max_steps`
            /// projections. Convergence takes priority over exhaustion.
            /// Check [`GmresReport::stop`] for an invariant subspace or
            /// a stalled full restart cycle. A single step with no
            /// improvement can still be followed by convergence.
            ///
            /// # Errors
            ///
            /// Rejects rectangular matrices, incompatible response
            /// lengths, negative tolerance, zero restart length and
            /// workspace failures. Uses [`DEFAULT_SPARSE_BYTES`].
            pub fn gmres(
                &self,
                b: &[Q],
                tolerance: &Q,
                restart: usize,
                max_steps: usize,
            ) -> Result<GmresReport, SparseSolveError> {
                self.gmres_with_limit(b, tolerance, restart, max_steps, DEFAULT_SPARSE_BYTES)
            }

            /// As [`Self::gmres`] with a byte limit for the solution,
            /// residual and paired Krylov basis. At order n, the storage
            /// is 2 n (1 + min(n, restart, max_steps)) rationals.
            /// Internal coefficient allocations are outside this budget.
            ///
            /// # Errors
            ///
            /// As for [`Self::gmres`], using `limit` bytes.
            pub fn gmres_with_limit(
                &self,
                b: &[Q],
                tolerance: &Q,
                restart: usize,
                max_steps: usize,
                limit: usize,
            ) -> Result<GmresReport, SparseSolveError> {
                solve(&self.0, $csc, b, tolerance, restart, max_steps, limit)
            }
        }
    };
}
gmres!(CsrMatrix, false);
gmres!(CscMatrix, true);

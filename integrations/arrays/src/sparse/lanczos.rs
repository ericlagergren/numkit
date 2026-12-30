//! Exact symmetric Lanczos projection, Ritz brackets and residual bounds.
use numkit::Rational as Q;

use super::{
    CscMatrix, CsrMatrix, SparseError, SparseSolveError, Storage, budget, buffer, bytes,
    iterative::{apply, dot, square, symmetric},
};

/// Reason the exact Lanczos projection stopped.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LanczosStop {
    /// The next vector vanished. The generated subspace is invariant.
    /// The seed can miss eigenspaces and multiplicities.
    InvariantSubspace,
    /// The step limit was reached with nonzero coupling to the complement.
    StepLimit,
}

/// An ordered eigenvalue of the projected matrix, enclosed exactly.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RitzEstimate {
    /// Inclusive lower bound on this Ritz value.
    pub lower: Q,
    /// Inclusive upper bound on this Ritz value.
    pub upper: Q,
    /// Upper bound on ‖A u − μ u‖₂², where μ is the bracket midpoint
    /// and u is the exact unit Ritz vector at the enclosed Ritz value.
    /// Some eigenvalue of A is within this squared distance of μ.
    /// Different estimates may witness the same eigenvalue of A.
    pub residual_squared_upper: Q,
}

impl RitzEstimate {
    /// Exact midpoint estimate. It need not be an eigenvalue of either
    /// the projection or the original matrix.
    pub fn midpoint(&self) -> Q {
        (&self.lower + &self.upper) / Q::from_integer(2)
    }
}

/// Tridiagonal projection and ordered Ritz estimates for one seed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LanczosReport {
    /// Diagonal of the symmetric projection in its orthonormal basis.
    pub diagonal: Vec<Q>,
    /// Positive squared subdiagonal entries, one fewer than the diagonal.
    pub off_diagonal_squared: Vec<Q>,
    /// Squared coupling to the next Lanczos direction, zero on invariance.
    pub coupling_squared: Q,
    /// One bracket per Ritz value in increasing order. Coarse brackets
    /// can overlap. These do not in general enclose the full spectrum.
    pub estimates: Vec<RitzEstimate>,
    /// Invariant subspace or step exhaustion.
    pub stop: LanczosStop,
}

impl LanczosReport {
    /// Number of sparse matrix applications used to form the projection.
    pub fn steps(&self) -> usize {
        self.diagonal.len()
    }

    // Sign variations of det(x I − Tⱼ), starting at the empty
    // determinant 1, count eigenvalues strictly greater than x.
    // An interior zero has neighbors of opposite signs. Skipping a
    // terminal zero gives the count on the right side of the root.
    fn count(&self, x: &Q) -> (usize, bool) {
        let mut prev = Q::ZERO;
        let mut d = Q::ONE;
        let mut negative = false;
        let mut changes = 0;
        for (i, a) in self.diagonal.iter().enumerate() {
            let mut next = (x - a) * &d;
            if i != 0 {
                next -= &self.off_diagonal_squared[i - 1] * &prev;
            }
            if next != Q::ZERO {
                let sign = next < Q::ZERO;
                changes += usize::from(sign != negative);
                negative = sign;
            }
            prev = d;
            d = next;
        }
        (self.steps() - changes, d == Q::ZERO)
    }

    // Every off-diagonal is nonzero, so the projected spectrum is
    // simple. The target index is zero-based.
    fn bracket(&self, index: usize, mut lo: Q, mut hi: Q, iterations: usize) -> (Q, Q) {
        if self.steps() == 1 {
            return (self.diagonal[0].clone(), self.diagonal[0].clone());
        }
        if index == 0 && self.count(&lo).1 {
            return (lo.clone(), lo);
        }
        if index + 1 == self.steps() && self.count(&hi).1 {
            return (hi.clone(), hi);
        }
        for _ in 0..iterations {
            let mid = (&lo + &hi) / Q::from_integer(2);
            let (at_most, root) = self.count(&mid);
            if root && at_most == index + 1 {
                return (mid.clone(), mid);
            }
            if at_most <= index {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        (lo, hi)
    }

    // For a projected unit eigenvector y, divide its entries by
    // y_last and clear the off-diagonals using trailing determinants.
    // A lower bound on the sum of squared ratios bounds 1/y_last²
    // from below. The final coordinate alone contributes one.
    fn residual(&self, lo: &Q, hi: &Q) -> Q {
        let half_width = (hi - lo) / Q::from_integer(2);
        let rounding = &half_width * &half_width;
        if self.coupling_squared == Q::ZERO {
            return rounding;
        }
        let mut norm = Q::ONE;
        let mut product = Q::ONE;
        let mut next = (Q::ONE, Q::ONE);
        let mut after = (Q::ZERO, Q::ZERO);
        for i in (1..self.steps()).rev() {
            let (l, h) = (lo - &self.diagonal[i], hi - &self.diagonal[i]);
            let mut block = multiply((&l, &h), (&next.0, &next.1));
            if let Some(beta) = self.off_diagonal_squared.get(i) {
                block.0 -= beta * &after.1;
                block.1 -= beta * &after.0;
            }
            product *= &self.off_diagonal_squared[i - 1];
            let min_abs = block.0.clone().max(-&block.1).max(Q::ZERO);
            norm += (&min_abs * &min_abs) / &product;
            after = next;
            next = block;
        }
        &self.coupling_squared / norm + rounding
    }
}

fn multiply((a, b): (&Q, &Q), (c, d): (&Q, &Q)) -> (Q, Q) {
    let first = a * c;
    let mut lo = first.clone();
    let mut hi = first;
    for value in [a * d, b * c, b * d] {
        if value < lo {
            lo = value;
        } else if value > hi {
            hi = value;
        }
    }
    (lo, hi)
}

// All Ritz values are Rayleigh quotients of A. By symmetry either
// storage order gives the same Gershgorin hull for these quotients.
fn hull(a: &Storage<Q>) -> (Q, Q) {
    let mut lo = Q::ZERO;
    let mut hi = Q::ZERO;
    for (i, pair) in a.offsets.windows(2).enumerate() {
        let mut center = Q::ZERO;
        let mut radius = Q::ZERO;
        for j in pair[0]..pair[1] {
            let v = &a.values[j];
            if a.indices[j] == i {
                center = v.clone();
            } else if v < &Q::ZERO {
                radius -= v;
            } else {
                radius += v;
            }
        }
        let left = &center - &radius;
        let right = center + radius;
        if i == 0 || left < lo {
            lo = left;
        }
        if i == 0 || right > hi {
            hi = right;
        }
    }
    (lo, hi)
}

fn solve(
    a: &Storage<Q>,
    csc: bool,
    seed: &[Q],
    max_steps: usize,
    bisections: usize,
    limit: usize,
) -> Result<LanczosReport, SparseSolveError> {
    square(a, csc, seed.len())?;
    if max_steps == 0 {
        return Err(SparseSolveError::LanczosLimit);
    }
    if seed.iter().all(|x| x == &Q::ZERO) {
        return Err(SparseSolveError::ZeroSeed);
    }
    symmetric(a, csc, &Q::ZERO)?;
    let n = seed.len();
    let steps = n.min(max_steps);
    let off_count = steps
        .checked_mul(2)
        .and_then(|v| v.checked_sub(1))
        .ok_or(SparseError::Capacity)?;
    let small = bytes::<Q>(off_count)?
        .checked_add(bytes::<RitzEstimate>(steps)?)
        .ok_or(SparseError::Capacity)?;
    let total = bytes::<Q>(n)?
        .checked_mul(3)
        .and_then(|x| x.checked_add(small))
        .ok_or(SparseError::Capacity)?;
    budget(total, limit)?;

    let mut prev = buffer(n)?;
    let mut current = buffer(n)?;
    let mut image = buffer(n)?;
    let mut report = LanczosReport {
        diagonal: buffer(steps)?,
        off_diagonal_squared: buffer(steps - 1)?,
        coupling_squared: Q::ZERO,
        estimates: buffer(steps)?,
        stop: LanczosStop::InvariantSubspace,
    };
    prev.resize(n, Q::ZERO);
    current.extend_from_slice(seed);
    image.resize(n, Q::ZERO);

    // Keep orthogonal vectors unnormalized. The squared subdiagonal
    // of the normalized projection is the ratio of squared norms.
    let mut norm = dot(seed, seed);
    for j in 0..steps {
        apply(a, csc, &current, &mut image);
        let alpha = dot(&current, &image) / &norm;
        for ((v, q), prior) in image.iter_mut().zip(&current).zip(&prev) {
            *v -= &alpha * q;
            if let Some(beta) = report.off_diagonal_squared.last() {
                *v -= beta * prior;
            }
        }
        report.diagonal.push(alpha);
        let next = dot(&image, &image);
        if next == Q::ZERO {
            break;
        }
        let beta = &next / &norm;
        if j + 1 == steps {
            report.coupling_squared = beta;
            report.stop = LanczosStop::StepLimit;
            break;
        }
        report.off_diagonal_squared.push(beta);
        core::mem::swap(&mut prev, &mut current);
        core::mem::swap(&mut current, &mut image);
        norm = next;
    }
    let (lo, hi) = hull(a);
    for i in 0..report.steps() {
        let (lower, upper) = report.bracket(i, lo.clone(), hi.clone(), bisections);
        let residual_squared_upper = report.residual(&lower, &upper);
        report.estimates.push(RitzEstimate {
            lower,
            upper,
            residual_squared_upper,
        });
    }
    Ok(report)
}

macro_rules! lanczos {
    ($name:ident, $csc:expr) => {
        impl $name<Q> {
            /// Form the symmetric Lanczos projection from a nonzero
            /// seed with exact rational arithmetic. Return ordered
            /// Ritz brackets after at most `bisections` halvings each,
            /// starting from the Gershgorin hull. A zero bisection
            /// budget still returns valid bounds.
            ///
            /// Invariance guarantees the Ritz values are eigenvalues
            /// of the original matrix. The seed may miss eigenspaces.
            /// See [`RitzEstimate`] for the midpoint guarantee.
            ///
            /// # Errors
            ///
            /// Rejects nonsquare or asymmetric matrices, wrong seed
            /// length, zero seeds, zero `max_steps`, and workspace failures.
            pub fn lanczos(
                &self,
                seed: &[Q],
                max_steps: usize,
                bisections: usize,
            ) -> Result<LanczosReport, SparseSolveError> {
                self.lanczos_with_limit(seed, max_steps, bisections, usize::MAX)
            }

            /// As [`Self::lanczos`] with an explicit byte limit on three
            /// work vectors, the recurrence coefficients and the Ritz
            /// estimates. Excludes internal coefficient allocations.
            ///
            /// # Errors
            ///
            /// As for [`Self::lanczos`], using `limit` bytes.
            pub fn lanczos_with_limit(
                &self,
                seed: &[Q],
                max_steps: usize,
                bisections: usize,
                limit: usize,
            ) -> Result<LanczosReport, SparseSolveError> {
                solve(&self.0, $csc, seed, max_steps, bisections, limit)
            }
        }
    };
}
lanczos!(CsrMatrix, false);
lanczos!(CscMatrix, true);

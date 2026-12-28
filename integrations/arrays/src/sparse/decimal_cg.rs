//! Decimal conjugate gradients with exact line search and residuals.

use numkit::{Context, Decimal, Rational as Q};

use super::{
    CscMatrix, CsrMatrix, DEFAULT_SPARSE_BYTES, SparseError, SparseSolveError as Error, Storage,
    budget, buffer, bytes,
    iterative::{dot, square, symmetric},
};

/// Why the rounded conjugate-gradient iteration stopped.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DecimalCgStop {
    /// The true residual norm is at most the absolute tolerance.
    Converged,
    /// The residual remains above tolerance at the step limit.
    StepLimit,
    /// A rounded update left the iterate unchanged or no nonzero
    /// direction remained above tolerance.
    Stagnation,
    /// The current nonzero direction contradicts positive definiteness.
    NonPositiveCurvature {
        /// Exact pᵀAp. This failed step does not count as an update.
        curvature: Q,
    },
}

/// Last rounded iterate of decimal conjugate gradients.
#[derive(Debug, Clone, PartialEq)]
pub struct DecimalCgReport {
    /// Rounded solution in input-column order, initially zero.
    pub solution: Vec<Decimal>,
    /// Exact squared Euclidean norm of b − A x for this rounded x.
    pub residual_squared: Q,
    /// Completed updates, including an unchanged rounded iterate.
    pub steps: usize,
    /// Convergence, budget exhaustion, stagnation or detected breakdown.
    pub stop: DecimalCgStop,
}

fn input(x: &Decimal) -> Result<Q, Error> {
    if !x.is_finite() {
        return Err(Error::NonFinite);
    }
    if x.is_zero() {
        return Ok(Q::ZERO);
    }
    if x.precision() > 1024 || x.exponent().unsigned_abs() > 1024 {
        return Err(Error::DecimalLimit);
    }
    x.to_rational().map_err(|_| Error::DecimalLimit)
}

fn inputs(xs: &[Decimal]) -> Result<Vec<Q>, Error> {
    let mut values = buffer(xs.len())?;
    for x in xs {
        values.push(input(x)?);
    }
    Ok(values)
}

// Retain both representations of the rounded value. In particular,
// the next residual uses exactly the solution returned to the caller.
fn rounded(x: &Q, cx: &mut Context) -> Result<(Decimal, Q), Error> {
    let y = x.to_decimal(cx);
    if !y.is_finite()
        || (y.is_zero() && x != &Q::ZERO)
        || (!y.is_zero() && y.adjusted().unsigned_abs() > 4096)
    {
        return Err(Error::DecimalLimit);
    }
    let q = y.to_rational().map_err(|_| Error::DecimalLimit)?;
    Ok((y, q))
}

fn workspace(n: usize, stored: usize, limit: usize) -> Result<(), Error> {
    let entries = n
        .checked_mul(5)
        .and_then(|v| v.checked_add(stored))
        .ok_or(SparseError::Capacity)?;
    let required = bytes::<Q>(entries)?
        .checked_add(bytes::<Decimal>(n)?)
        .ok_or(SparseError::Capacity)?;
    budget(required, limit).map_err(Error::from)
}

fn solve(
    a: &Storage<Decimal>,
    csc: bool,
    b: &[Decimal],
    tolerance: &Decimal,
    max_steps: usize,
    precision: usize,
    limit: usize,
) -> Result<DecimalCgReport, Error> {
    let n = b.len();
    square(a, csc, n)?;
    if !(1..=4096).contains(&precision) {
        return Err(Error::DecimalLimit);
    }
    let mut cx = Context::new(precision).map_err(|_| Error::DecimalLimit)?;
    let tolerance = input(tolerance)?;
    if tolerance < Q::ZERO {
        return Err(Error::NegativeTolerance);
    }
    let target = &tolerance * &tolerance;
    workspace(n, a.values.len(), limit)?;
    let values = inputs(&a.values)?;
    let b = inputs(b)?;
    symmetric(a, csc, &Decimal::ZERO)?;
    // Symmetry lets either compressed axis serve as rows. Borrow
    // the original index buffers and cache only the exact values.
    let row = |i: usize, v: &[Q]| -> Q {
        (a.offsets[i]..a.offsets[i + 1])
            .map(|k| &values[k] * &v[a.indices[k]])
            .sum()
    };

    let mut solution = buffer(n)?;
    let mut x = buffer(n)?;
    let mut r = buffer(n)?;
    let mut p = buffer(n)?;
    let mut image = buffer(n)?;
    solution.resize(n, Decimal::ZERO);
    x.resize(n, Q::ZERO);
    r.extend_from_slice(&b);
    for y in &b {
        p.push(rounded(y, &mut cx)?.1);
    }
    image.resize(n, Q::ZERO);

    let mut residual_squared = dot(&r, &r);
    let mut steps = 0;
    let mut changed = true;
    let stop = loop {
        if residual_squared <= target {
            break DecimalCgStop::Converged;
        }
        if !changed {
            break DecimalCgStop::Stagnation;
        }
        if steps == max_steps {
            break DecimalCgStop::StepLimit;
        }
        if p.iter().all(|v| v == &Q::ZERO) {
            break DecimalCgStop::Stagnation;
        }
        for (i, y) in image.iter_mut().enumerate() {
            *y = row(i, &p);
        }
        let curvature = dot(&p, &image);
        if curvature <= Q::ZERO {
            break DecimalCgStop::NonPositiveCurvature { curvature };
        }
        // Minimize the quadratic along the actual rounded direction.
        let alpha = dot(&r, &p) / &curvature;
        changed = false;
        for i in 0..n {
            let (y, next) = rounded(&(&x[i] + &alpha * &p[i]), &mut cx)?;
            changed |= next != x[i];
            solution[i] = y;
            x[i] = next;
        }
        steps += 1;
        for i in 0..n {
            r[i] = &b[i] - row(i, &x);
        }
        residual_squared = dot(&r, &r);
        if changed && residual_squared > target && steps < max_steps {
            // Make the next direction A-conjugate to p before rounding.
            let beta = -dot(&r, &image) / curvature;
            for (v, residual) in p.iter_mut().zip(&r) {
                *v = rounded(&(residual + &beta * &*v), &mut cx)?.1;
            }
        }
    };
    Ok(DecimalCgReport {
        solution,
        residual_squared,
        steps,
        stop,
    })
}

macro_rules! decimal_cg {
    ($name:ident, $csc:expr) => {
        impl $name<Decimal> {
            /// Conjugate gradients for a symmetric positive-definite matrix,
            /// starting at zero. Symmetry is checked, definiteness assumed.
            /// Round coordinates of each solution and direction with
            /// ties to even at `precision` significant digits. Use exact
            /// line searches and recompute b − A x from the rounded x.
            ///
            /// Stop when the true norm is at most `tolerance`, progress
            /// stalls, nonpositive curvature is detected or `max_steps`
            /// updates have completed. Rounding can cause cycles or
            /// require more steps than the matrix order.
            ///
            /// # Errors
            ///
            /// Rejects nonsquare or asymmetric matrices, wrong response
            /// length, nonfinite inputs, negative tolerance, precision
            /// outside 1..=4096, and workspace errors. Nonzero inputs have
            /// at most 1024 digits and absolute stored exponent 1024.
            /// Rounded nonzero iterates and directions must have absolute
            /// adjusted exponent at most 4096.
            pub fn conjugate_gradient_at(
                &self,
                b: &[Decimal],
                tolerance: &Decimal,
                max_steps: usize,
                precision: usize,
            ) -> Result<DecimalCgReport, Error> {
                self.conjugate_gradient_at_with_limit(
                    b,
                    tolerance,
                    max_steps,
                    precision,
                    DEFAULT_SPARSE_BYTES,
                )
            }

            /// As [`Self::conjugate_gradient_at`] with an explicit byte
            /// limit for the decimal solution, five rational vectors
            /// and one rational per stored entry. The default is
            /// [`DEFAULT_SPARSE_BYTES`]. Internal coefficient allocations
            /// are excluded.
            ///
            /// # Errors
            ///
            /// As for [`Self::conjugate_gradient_at`], using `limit` bytes.
            pub fn conjugate_gradient_at_with_limit(
                &self,
                b: &[Decimal],
                tolerance: &Decimal,
                max_steps: usize,
                precision: usize,
                limit: usize,
            ) -> Result<DecimalCgReport, Error> {
                solve(&self.0, $csc, b, tolerance, max_steps, precision, limit)
            }
        }
    };
}
decimal_cg!(CsrMatrix, false);
decimal_cg!(CscMatrix, true);

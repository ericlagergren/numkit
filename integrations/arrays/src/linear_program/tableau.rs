//! Checked exact simplex tableau. Columns are x, slacks, artificials,
//! then the transformed right-hand side.
use core::ops::Index;

use super::{LinearProgram, LpCertificate, LpError as Error, Rational as Q};

type Result<T> = core::result::Result<T, Error>;

fn fits(x: &Q, bits: usize) -> bool {
    x.numerator_limbs().len() <= bits / 64 && x.denominator_limbs().len() <= bits / 64
}

fn bounded(x: Q) -> Result<Q> {
    if fits(&x, 8192) {
        Ok(x)
    } else {
        Err(Error::Limit)
    }
}

fn add_product(sum: &Q, a: &Q, b: &Q) -> Result<Q> {
    bounded(sum + bounded(a * b)?)
}

fn dot<'a>(left: impl Iterator<Item = &'a Q>, right: &[Q]) -> Result<Q> {
    left.zip(right)
        .try_fold(Q::ZERO, |s, (a, b)| add_product(&s, a, b))
}

fn require(test: bool) -> Result<()> {
    if test {
        Ok(())
    } else {
        Err(Error::VerificationFailed)
    }
}

fn nonnegative(xs: &[Q]) -> Result<()> {
    require(xs.iter().all(|x| x >= &Q::ZERO))
}

fn normalize(xs: &mut [Q], scale: &Q) -> Result<()> {
    require(scale > &Q::ZERO)?;
    for x in xs {
        *x = bounded(&*x / scale)?;
    }
    Ok(())
}

struct Tableau {
    rows: Vec<Vec<Q>>,
    basis: Vec<usize>,
    rhs: usize,
    pivots: usize,
    limit: usize,
}

enum Exit {
    Optimal { dual: Vec<Q>, value: Q },
    Unbounded(usize),
}

impl Tableau {
    fn new(a: &impl Index<(usize, usize), Output = Q>, b: &[Q], n: usize, limit: usize) -> Self {
        let mut next = n + b.len();
        let rhs = next + b.iter().filter(|x| *x < &Q::ZERO).count();
        let mut rows = Vec::with_capacity(b.len());
        let mut basis = Vec::with_capacity(b.len());
        for (i, bound) in b.iter().enumerate() {
            let mut row = vec![Q::ZERO; rhs + 1];
            let reverse = bound < &Q::ZERO;
            for j in 0..n {
                row[j] = if reverse {
                    -&a[(i, j)]
                } else {
                    a[(i, j)].clone()
                };
            }
            if reverse {
                // −Aᵢx − sᵢ + aᵢ = −bᵢ starts with basic artificial aᵢ.
                row[n + i] = -Q::ONE;
                row[next] = Q::ONE;
                row[rhs] = -bound;
                basis.push(next);
                next += 1;
            } else {
                row[n + i] = Q::ONE;
                row[rhs] = bound.clone();
                basis.push(n + i);
            }
            rows.push(row);
        }
        Self {
            rows,
            basis,
            rhs,
            pivots: 0,
            limit,
        }
    }

    fn pivot(&mut self, i: usize, j: usize) -> Result<()> {
        if self.pivots == self.limit {
            return Err(Error::PivotLimit {
                pivots: self.pivots,
            });
        }
        let pivot = self.rows[i][j].clone();
        require(pivot != Q::ZERO)?;
        let mut row = self.rows[i].clone();
        for x in &mut row {
            *x = bounded(&*x / &pivot)?;
        }
        for (k, other) in self.rows.iter_mut().enumerate() {
            if k == i || other[j] == Q::ZERO {
                continue;
            }
            let factor = -&other[j];
            for (x, y) in other.iter_mut().zip(&row) {
                *x = add_product(x, &factor, y)?;
            }
        }
        self.rows[i] = row;
        self.basis[i] = j;
        self.pivots += 1;
        Ok(())
    }

    // The prices are c_Bᵀ B⁻¹ times the signed original columns minus
    // their costs. In particular, the original slack prices include
    // the row signs, giving multipliers for the unmodified inequalities.
    fn prices(&self, cost: &[Q]) -> Result<(Vec<Q>, Q)> {
        let mut prices: Vec<_> = cost.iter().map(|x| -x).collect();
        let mut value = Q::ZERO;
        for (row, &basic) in self.rows.iter().zip(&self.basis) {
            let weight = &cost[basic];
            if weight == &Q::ZERO {
                continue;
            }
            for (price, x) in prices.iter_mut().zip(row) {
                *price = add_product(price, weight, x)?;
            }
            value = add_product(&value, weight, &row[self.rhs])?;
        }
        Ok((prices, value))
    }

    // Bland's leaving rule minimizes the ratio, breaking ties by the
    // current basic variable index (which need not follow row order).
    fn leaving(&self, j: usize) -> Result<Option<usize>> {
        let mut best: Option<(Q, usize, usize)> = None;
        for (i, row) in self.rows.iter().enumerate() {
            if row[j] > Q::ZERO {
                let choice = (bounded(&row[self.rhs] / &row[j])?, self.basis[i], i);
                if best.as_ref().is_none_or(|old| &choice < old) {
                    best = Some(choice);
                }
            }
        }
        Ok(best.map(|(_, _, i)| i))
    }

    fn optimize(&mut self, n: usize, cost: &[Q]) -> Result<Exit> {
        loop {
            let (prices, value) = self.prices(cost)?;
            let Some(j) = prices.iter().position(|x| x < &Q::ZERO) else {
                let dual = prices[n..n + self.rows.len()].to_vec();
                return Ok(Exit::Optimal { dual, value });
            };
            let Some(i) = self.leaving(j)? else {
                return Ok(Exit::Unbounded(j));
            };
            self.pivot(i, j)?;
        }
    }

    fn feasible_basis(&mut self, n: usize) -> Result<Option<Vec<Q>>> {
        let original = n + self.rows.len();
        if original == self.rhs {
            return Ok(None);
        }
        // Maximize minus the sum of artificials, bounded above by zero.
        let mut phase_one = vec![Q::ZERO; original];
        phase_one.resize(self.rhs, -Q::ONE);
        let Exit::Optimal { mut dual, value } = self.optimize(n, &phase_one)? else {
            return Err(Error::VerificationFailed);
        };
        if value < Q::ZERO {
            normalize(&mut dual, &-value)?;
            return Ok(Some(dual));
        }
        require(value == Q::ZERO)?;

        // Every remaining basic artificial is zero. The original slack
        // columns give full row rank, even for redundant inequalities,
        // so a nonzero original column is available. Its pivot can have
        // either sign because the transformed right-hand side is zero.
        for i in 0..self.basis.len() {
            if self.basis[i] >= original {
                require(self.rows[i][self.rhs] == Q::ZERO)?;
                let j = self.rows[i][..original]
                    .iter()
                    .position(|x| x != &Q::ZERO)
                    .ok_or(Error::VerificationFailed)?;
                self.pivot(i, j)?;
            }
        }
        Ok(None)
    }

    fn vector(&self, n: usize, column: Option<usize>) -> Vec<Q> {
        let mut x = vec![Q::ZERO; n];
        if let Some(j) = column.filter(|&j| j < n) {
            x[j] = Q::ONE;
        }
        for (row, &basic) in self.rows.iter().zip(&self.basis) {
            if basic < n {
                x[basic] = match column {
                    None => row[self.rhs].clone(),
                    Some(j) => -&row[j],
                };
            }
        }
        x
    }
}

// All checks below use the input matrix and signs independently of
// row operations. The same bit budget applies to the certificate.
struct Original<'a, M> {
    a: &'a M,
    b: &'a [Q],
    c: &'a [Q],
}

impl<M: Index<(usize, usize), Output = Q>> Original<'_, M> {
    fn row(&self, i: usize, x: &[Q]) -> Result<Q> {
        dot((0..self.c.len()).map(|j| &self.a[(i, j)]), x)
    }

    fn column(&self, j: usize, y: &[Q]) -> Result<Q> {
        dot((0..self.b.len()).map(|i| &self.a[(i, j)]), y)
    }

    fn slacks(&self, x: &[Q]) -> Result<Vec<Q>> {
        nonnegative(x)?;
        let mut slack = Vec::with_capacity(self.b.len());
        for (i, b) in self.b.iter().enumerate() {
            slack.push(bounded(b - self.row(i, x)?)?);
        }
        nonnegative(&slack)?;
        Ok(slack)
    }

    fn certify(&self, t: &mut Tableau) -> Result<LpCertificate> {
        let n = self.c.len();
        if let Some(multipliers) = t.feasible_basis(n)? {
            nonnegative(&multipliers)?;
            require(dot(self.b.iter(), &multipliers)? == -Q::ONE)?;
            for j in 0..n {
                require(self.column(j, &multipliers)? >= Q::ZERO)?;
            }
            return Ok(LpCertificate::Infeasible { multipliers });
        }

        // Exclude every artificial from the phase-two entering columns.
        let mut cost = self.c.to_vec();
        cost.resize(n + self.b.len(), Q::ZERO);
        let outcome = t.optimize(n, &cost)?;
        let solution = t.vector(n, None);
        let slack = self.slacks(&solution)?;
        match outcome {
            Exit::Optimal { dual, value } => {
                nonnegative(&dual)?;
                let mut dual_slack = Vec::with_capacity(n);
                for (j, c) in self.c.iter().enumerate() {
                    dual_slack.push(bounded(self.column(j, &dual)? - c)?);
                }
                nonnegative(&dual_slack)?;
                require(
                    dot(self.c.iter(), &solution)? == value && dot(self.b.iter(), &dual)? == value,
                )?;
                Ok(LpCertificate::Optimal {
                    solution,
                    objective: value,
                    slack,
                    dual,
                    dual_slack,
                })
            }
            Exit::Unbounded(j) => {
                let mut ray = t.vector(n, Some(j));
                let growth = dot(self.c.iter(), &ray)?;
                normalize(&mut ray, &growth)?;
                nonnegative(&ray)?;
                require(dot(self.c.iter(), &ray)? == Q::ONE)?;
                for i in 0..self.b.len() {
                    require(self.row(i, &ray)? <= Q::ZERO)?;
                }
                Ok(LpCertificate::Unbounded {
                    point: solution,
                    ray,
                })
            }
        }
    }
}

pub(super) fn solve(
    (rows, columns): (usize, usize),
    a: &impl Index<(usize, usize), Output = Q>,
    b: &[Q],
    c: &[Q],
    max_pivots: usize,
) -> Result<LinearProgram> {
    if rows != b.len() || columns != c.len() {
        return Err(Error::Shape {
            rows,
            columns,
            rhs: b.len(),
            objective: c.len(),
        });
    }
    if rows > 32
        || columns > 32
        || max_pivots > 4096
        || b.iter().chain(c).any(|x| !fits(x, 512))
        || (0..rows).any(|i| (0..columns).any(|j| !fits(&a[(i, j)], 512)))
    {
        return Err(Error::Limit);
    }
    let mut table = Tableau::new(a, b, columns, max_pivots);
    let certificate = Original { a, b, c }.certify(&mut table)?;
    Ok(LinearProgram {
        pivots: table.pivots,
        certificate,
    })
}

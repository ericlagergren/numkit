//! Active-set enumeration for strictly convex costs.
use core::ops::Index;

use numkit::Rational as Q;

use super::{QpCertificate, QpError as Error, QuadraticProgram};
use crate::{
    ExactLinearProgram, LpCertificate,
    optimization::{Limit, add_product, bounded, dot},
};

type Result<T> = core::result::Result<T, Error>;

impl From<Limit> for Error {
    fn from(_: Limit) -> Self {
        Self::Limit
    }
}

// Unit lower triangular L and positive diagonal D, sharing one triangle.
// All leading pivots are positive iff the symmetric matrix is positive definite.
struct Ldl(Vec<Vec<Q>>);

impl Ldl {
    fn factor(n: usize, entry: impl Fn(usize, usize) -> Q) -> Result<Option<Self>> {
        let mut rows = Vec::new();
        rows.try_reserve_exact(n).map_err(|_| Error::Limit)?;
        for i in 0..n {
            let mut row = Vec::new();
            row.try_reserve_exact(i + 1).map_err(|_| Error::Limit)?;
            for j in 0..=i {
                row.push(entry(i, j));
            }
            rows.push(row);
        }
        for k in 0..n {
            if rows[k][k] <= Q::ZERO {
                return Ok(None);
            }
            // Descending i preserves the original column at j ≤ i until
            // the whole update of row i is complete.
            for i in (k + 1..n).rev() {
                let multiplier = bounded(&rows[i][k] / &rows[k][k])?;
                let negative = -&multiplier;
                for j in k + 1..=i {
                    rows[i][j] = add_product(&rows[i][j], &negative, &rows[j][k])?;
                }
                rows[i][k] = multiplier;
            }
        }
        Ok(Some(Self(rows)))
    }

    fn solve(&self, mut rhs: Vec<Q>) -> Result<Vec<Q>> {
        let rows = &self.0;
        for (i, row) in rows.iter().enumerate() {
            rhs[i] = bounded(&rhs[i] - dot(row[..i].iter(), &rhs[..i])?)?;
        }
        for i in (0..rhs.len()).rev() {
            let tail = dot(rows[i + 1..].iter().map(|row| &row[i]), &rhs[i + 1..])?;
            rhs[i] = bounded(bounded(&rhs[i] / &rows[i][i])? - tail)?;
        }
        Ok(rhs)
    }
}

// Let G = [A; −I] and h = [b; 0]. A candidate with support I satisfies
// x = x₀ − V_I λ where H x₀ = −c and H V = Gᵀ. Enforce G_I x = h_I by
// solving (G V)_{II} λ = (G x₀ − h)_I. Store the columns of V as rows.
struct Search {
    response: Vec<Vec<Q>>,
    gram: Vec<Vec<Q>>,
    rhs: Vec<Q>,
}

struct Candidate {
    solution: Vec<Q>,
    dual: Vec<Q>,
}

impl Search {
    fn new(factor: &Ldl, mut normals: Vec<Vec<Q>>, b: &[Q], x0: &[Q]) -> Result<Self> {
        let total = normals.len().checked_add(x0.len()).ok_or(Error::Limit)?;
        normals
            .try_reserve_exact(x0.len())
            .map_err(|_| Error::Limit)?;
        for i in 0..x0.len() {
            let mut bound = Vec::new();
            bound
                .try_reserve_exact(x0.len())
                .map_err(|_| Error::Limit)?;
            bound.resize(x0.len(), Q::ZERO);
            bound[i] = -Q::ONE;
            normals.push(bound);
        }
        let mut rhs = Vec::new();
        rhs.try_reserve_exact(total).map_err(|_| Error::Limit)?;
        let mut response = Vec::new();
        response
            .try_reserve_exact(total)
            .map_err(|_| Error::Limit)?;
        let mut gram = Vec::new();
        gram.try_reserve_exact(total).map_err(|_| Error::Limit)?;
        let zero = Q::ZERO;
        for (i, normal) in normals.iter().enumerate() {
            let h = b.get(i).unwrap_or(&zero);
            rhs.push(bounded(dot(normal.iter(), x0)? - h)?);
            response.push(factor.solve(normal.clone())?);
            let mut row = Vec::new();
            row.try_reserve_exact(i + 1).map_err(|_| Error::Limit)?;
            for column in &response {
                row.push(dot(normal.iter(), column)?);
            }
            gram.push(row);
        }
        Ok(Self {
            response,
            gram,
            rhs,
        })
    }

    fn candidate(&self, x0: &[Q], active: &[usize]) -> Result<Option<Candidate>> {
        // G_I H⁻¹ G_Iᵀ is positive definite exactly for independent rows.
        // The indices are increasing, so only the stored triangle is needed.
        let Some(factor) =
            Ldl::factor(active.len(), |i, j| self.gram[active[i]][active[j]].clone())?
        else {
            return Ok(None);
        };
        let weights = factor.solve(active.iter().map(|&i| self.rhs[i].clone()).collect())?;
        if weights.iter().any(|x| x < &Q::ZERO) {
            return Ok(None);
        }
        let mut solution = x0.to_vec();
        let mut dual = vec![Q::ZERO; self.rhs.len()];
        for (&i, weight) in active.iter().zip(weights) {
            let negative = -&weight;
            for (x, v) in solution.iter_mut().zip(&self.response[i]) {
                *x = add_product(x, v, &negative)?;
            }
            dual[i] = weight;
        }
        Ok(Some(Candidate { solution, dual }))
    }
}

fn advance(active: &mut [usize], total: usize) -> bool {
    for i in (0..active.len()).rev() {
        if active[i] < total - (active.len() - i) {
            let start = active[i] + 1;
            for (j, index) in active[i..].iter_mut().enumerate() {
                *index = start + j;
            }
            return true;
        }
    }
    false
}

pub(super) struct Problem<'a, A, H> {
    pub(super) a: &'a A,
    pub(super) hessian: &'a H,
    pub(super) c: &'a [Q],
    pub(super) b: &'a [Q],
}

impl<A, H> Problem<'_, A, H>
where
    A: Index<(usize, usize), Output = Q> + ExactLinearProgram,
    H: Index<(usize, usize), Output = Q>,
{
    fn validate(
        &self,
        constraints: (usize, usize),
        hessian: (usize, usize),
        _max_pivots: usize,
        _max_active_sets: usize,
    ) -> Result<Ldl> {
        let (m, n) = constraints;
        if m != self.b.len() || n != self.c.len() || hessian != (n, n) {
            return Err(Error::Shape {
                constraints,
                hessian,
                linear: self.c.len(),
                bounds: self.b.len(),
            });
        }
        if (0..n).any(|i| (0..i).any(|j| self.hessian[(i, j)] != self.hessian[(j, i)])) {
            return Err(Error::Asymmetric);
        }
        Ldl::factor(n, |i, j| self.hessian[(i, j)].clone())?.ok_or(Error::NotPositiveDefinite)
    }

    // Recompute all conditions from H, c, A and b. An otherwise valid
    // equality-constrained candidate may violate an omitted inequality.
    fn check(&self, solution: Vec<Q>, mut dual: Vec<Q>) -> Result<Option<QpCertificate>> {
        if solution.iter().chain(&dual).any(|x| x < &Q::ZERO) {
            return Ok(None);
        }
        let (m, n) = (self.b.len(), self.c.len());
        let dual_slack = dual.split_off(m);
        let mut slack = Vec::with_capacity(m);
        for (i, b) in self.b.iter().enumerate() {
            let ax = dot((0..n).map(|j| &self.a[(i, j)]), &solution)?;
            if &ax > b {
                return Ok(None);
            }
            slack.push(bounded(b - ax)?);
        }
        let mut hx = Vec::with_capacity(n);
        for (j, c) in self.c.iter().enumerate() {
            let h = dot((0..n).map(|k| &self.hessian[(j, k)]), &solution)?;
            let y = dot((0..m).map(|i| &self.a[(i, j)]), &dual)?;
            if bounded(bounded(&h + c)? + y)? != dual_slack[j] {
                return Err(Error::VerificationFailed);
            }
            hx.push(h);
        }
        let half = bounded(dot(hx.iter(), &solution)? / Q::from_integer(2))?;
        let objective = bounded(&half + dot(self.c.iter(), &solution)?)?;
        if dot(slack.iter(), &dual)? != Q::ZERO
            || dot(solution.iter(), &dual_slack)? != Q::ZERO
            || objective != bounded(-half - dot(self.b.iter(), &dual)?)?
        {
            return Err(Error::VerificationFailed);
        }
        Ok(Some(QpCertificate::Optimal {
            solution,
            objective,
            slack,
            dual,
            dual_slack,
        }))
    }

    pub(super) fn solve(
        &self,
        constraints: (usize, usize),
        hessian: (usize, usize),
        max_pivots: usize,
        max_active_sets: usize,
    ) -> Result<QuadraticProgram> {
        let factor = self.validate(constraints, hessian, max_pivots, max_active_sets)?;
        let (m, n) = constraints;
        let feasibility = self
            .a
            .exact_maximize(self.b, &vec![Q::ZERO; n], max_pivots)
            .map_err(Error::Feasibility)?;
        let pivots = feasibility.pivots;
        let report = |active_sets, certificate| QuadraticProgram {
            pivots,
            active_sets,
            certificate,
        };
        match feasibility.certificate {
            LpCertificate::Infeasible { multipliers } => {
                return Ok(report(0, QpCertificate::Infeasible { multipliers }));
            }
            LpCertificate::Unbounded { .. } => return Err(Error::VerificationFailed),
            LpCertificate::Optimal { .. } => {}
        }

        let limit = |active_sets| Error::ActiveSetLimit {
            pivots,
            active_sets,
        };
        if max_active_sets == 0 {
            return Err(limit(0));
        }
        let x0 = factor.solve(self.c.iter().map(|c| -c).collect())?;
        if let Some(result) = self.check(x0.clone(), vec![Q::ZERO; m + n])? {
            return Ok(report(1, result));
        }
        if max_active_sets == 1 {
            return Err(limit(1));
        }

        let mut normals = Vec::new();
        normals.try_reserve_exact(m).map_err(|_| Error::Limit)?;
        for i in 0..m {
            let mut row = Vec::new();
            row.try_reserve_exact(n).map_err(|_| Error::Limit)?;
            for j in 0..n {
                row.push(self.a[(i, j)].clone());
            }
            normals.push(row);
        }
        let search = Search::new(&factor, normals, self.b, &x0)?;
        let mut tried = 1;
        for size in 1..=n {
            let mut active: Vec<_> = (0..size).collect();
            loop {
                if tried == max_active_sets {
                    return Err(limit(tried));
                }
                tried += 1;
                if let Some(Candidate { solution, dual }) = search.candidate(&x0, &active)?
                    && let Some(result) = self.check(solution, dual)?
                {
                    return Ok(report(tried, result));
                }
                if !advance(&mut active, m + n) {
                    break;
                }
            }
        }
        // At a minimum, −∇f belongs to the cone of active normals.
        // Some independent subset of ≤ n normals therefore suffices.
        Err(Error::VerificationFailed)
    }
}

//! One-sided Jacobi rotations on a tall matrix or the transpose of a wide one.

use core::ops::Index;

use numkit::DecimalDot;

use super::{Context, Decimal, Status, Svd, SvdError as Error};

mod diagnostics;

const SIDE: usize = 16;
const SPAN: usize = 32768;

pub(super) fn input(x: &Decimal) -> Result<Decimal, Error> {
    if !x.is_finite() {
        return Err(Error::NonFinite);
    }
    if x.is_zero() {
        return Ok(Decimal::ZERO);
    }
    if x.precision() > 512 || x.adjusted().unsigned_abs() > 512 {
        return Err(Error::Limit);
    }
    Ok(x.clone())
}

fn check(x: Decimal, cx: &Context) -> Result<Decimal, Error> {
    if !x.is_finite() || cx.status().intersects(Status::OVERFLOW | Status::UNDERFLOW) {
        return Err(Error::Arithmetic(cx.status()));
    }
    if x.is_zero() {
        return Ok(Decimal::ZERO);
    }
    if x.adjusted().unsigned_abs() > 4096 {
        return Err(Error::Limit);
    }
    Ok(x)
}

fn dot() -> Result<DecimalDot, Error> {
    DecimalDot::with_limits(SPAN, 2 * SIDE).map_err(|_| Error::Limit)
}

fn add(sum: &mut DecimalDot, x: &Decimal, y: &Decimal) -> Result<(), Error> {
    sum.add_product(x, y).map_err(|_| Error::Limit)
}

fn product(x: &[Decimal], y: &[Decimal], cx: &mut Context) -> Result<Decimal, Error> {
    let mut sum = dot()?;
    for (a, b) in x.iter().zip(y) {
        add(&mut sum, a, b)?;
    }
    check(sum.finish_round(cx), cx)
}

fn norm(x: &[Decimal], cx: &mut Context) -> Result<Decimal, Error> {
    let square = product(x, x, cx)?;
    check(cx.sqrt(&square), cx)
}

pub(super) mod completion;

// At each step x approximates A v. Only columns above the absolute
// cutoff participate. A discarded column never re-enters the iteration.
struct Column {
    x: Vec<Decimal>,
    v: Vec<Decimal>,
    norm: Decimal,
}

impl Column {
    fn correlation(&self, other: &Self, cx: &mut Context) -> Result<(Decimal, Decimal), Error> {
        let xy = product(&self.x, &other.x, cx)?;
        let denominator = check(cx.mul(&self.norm, &other.norm), cx)?;
        let value = check(cx.div(&xy.abs(), &denominator), cx)?;
        // A last-bit overshoot is possible when the norms round down.
        Ok((
            xy,
            if value > Decimal::ONE {
                Decimal::ONE
            } else {
                value
            },
        ))
    }

    fn rotate(&mut self, other: &mut Self, xy: &Decimal, cx: &mut Context) -> Result<(), Error> {
        // Accumulate the difference of squared norms directly to preserve
        // small differences between columns of nearly equal length.
        let mut delta = dot()?;
        for (x, y) in self.x.iter().zip(&other.x) {
            add(&mut delta, y, y)?;
            add(&mut delta, &-x, x)?;
        }
        let d = check(delta.finish_round(cx), cx)?;
        let b = check(cx.add(xy, xy), cx)?;
        let h = check(cx.hypot(&d, &b), cx)?.with_sign(d.is_sign_negative());
        let denominator = check(cx.add(&d, &h), cx)?;
        let tangent = check(cx.div(&b, &denominator), cx)?;
        let length = check(cx.hypot(&Decimal::ONE, &tangent), cx)?;
        let c = check(cx.div(&Decimal::ONE, &length), cx)?;
        let s = check(cx.mul(&tangent, &c), cx)?;
        // Apply the same rotation on the right to X and V. Work with
        // the original entries of both columns through both updates.
        let left = self.x.iter_mut().chain(&mut self.v);
        let right = other.x.iter_mut().chain(&mut other.v);
        for (x, y) in left.zip(right) {
            let mut a = dot()?;
            let mut b = dot()?;
            add(&mut a, &c, x)?;
            add(&mut a, &-&s, y)?;
            add(&mut b, &s, x)?;
            add(&mut b, &c, y)?;
            *x = check(a.finish_round(cx), cx)?;
            *y = check(b.finish_round(cx), cx)?;
        }
        self.norm = norm(&self.x, cx)?;
        other.norm = norm(&other.x, cx)?;
        Ok(())
    }
}

struct Jacobi {
    columns: Vec<Column>,
    sweeps: usize,
    rotations: usize,
    max_correlation: Decimal,
}

impl Jacobi {
    fn new((m, n): (usize, usize), a: &[Decimal], cx: &mut Context) -> Result<Self, Error> {
        let k = m.min(n);
        let mut columns = Vec::with_capacity(k);
        for j in 0..k {
            let x: Vec<_> = (0..m.max(n))
                .map(|i| a[if m < n { j * n + i } else { i * n + j }].clone())
                .collect();
            let mut v = vec![Decimal::ZERO; k];
            v[j] = Decimal::ONE;
            columns.push(Column {
                norm: norm(&x, cx)?,
                x,
                v,
            });
        }
        Ok(Self {
            columns,
            sweeps: 0,
            rotations: 0,
            max_correlation: Decimal::ZERO,
        })
    }

    fn iterate(
        &mut self,
        tolerance: &Decimal,
        cutoff: &Decimal,
        max_sweeps: usize,
        cx: &mut Context,
    ) -> Result<(), Error> {
        loop {
            self.columns.retain(|x| x.norm > *cutoff);
            self.max_correlation = Decimal::ZERO;
            for (j, y) in self.columns.iter().enumerate() {
                for x in &self.columns[..j] {
                    let (_, r) = x.correlation(y, cx)?;
                    if r > self.max_correlation {
                        self.max_correlation = r;
                    }
                }
            }
            if self.max_correlation <= *tolerance {
                return Ok(());
            }
            if self.sweeps == max_sweeps {
                return Err(Error::NoConvergence {
                    sweeps: self.sweeps,
                    max_correlation: self.max_correlation.clone(),
                });
            }
            for j in 1..self.columns.len() {
                let (head, tail) = self.columns.split_at_mut(j);
                let y = &mut tail[0];
                for x in head {
                    if x.norm <= *cutoff || y.norm <= *cutoff {
                        continue;
                    }
                    let (xy, r) = x.correlation(y, cx)?;
                    if r > *tolerance {
                        x.rotate(y, &xy, cx)?;
                        self.rotations += 1;
                    }
                }
            }
            self.sweeps += 1;
        }
    }

    fn normalize(&mut self, cx: &mut Context) -> Result<(), Error> {
        self.columns.sort_by(|x, y| y.norm.total_cmp(&x.norm));
        for column in &mut self.columns {
            for x in &mut column.x {
                *x = check(cx.div(x, &column.norm), cx)?;
            }
        }
        Ok(())
    }

    fn finish(&self, (m, n): (usize, usize), cx: &mut Context) -> Result<Factors, Error> {
        let r = self.columns.len();
        let mut u = vec![Decimal::ZERO; m * r];
        let mut v = vec![Decimal::ZERO; n * r];
        let mut values = Vec::with_capacity(r);
        for (j, column) in self.columns.iter().enumerate() {
            let (left, right) = if m < n {
                (&column.v, &column.x)
            } else {
                (&column.x, &column.v)
            };
            values.push(check(cx.round(&column.norm), cx)?);
            for (i, x) in left.iter().enumerate() {
                u[i * r + j] = check(cx.round(x), cx)?;
            }
            for (i, x) in right.iter().enumerate() {
                v[i * r + j] = check(cx.round(x), cx)?;
            }
        }
        Ok(Factors { u, v, values })
    }
}

// Row-major returned factors for the original orientation.
struct Factors {
    u: Vec<Decimal>,
    v: Vec<Decimal>,
    values: Vec<Decimal>,
}

pub(super) fn parameters(
    (m, n): (usize, usize),
    tolerance: &Decimal,
    cutoff: &Decimal,
    max_sweeps: usize,
    cx: &Context,
) -> Result<(Decimal, Decimal), Error> {
    if m.max(n) > SIDE || max_sweeps > 64 || cx.precision() > 512 {
        return Err(Error::Limit);
    }
    if !tolerance.is_finite() || tolerance < &Decimal::ZERO || tolerance >= &Decimal::ONE {
        return Err(Error::InvalidTolerance);
    }
    if !cutoff.is_finite() || cutoff < &Decimal::ZERO {
        return Err(Error::InvalidCutoff);
    }
    Ok((input(tolerance)?, input(cutoff)?))
}

pub(super) fn compute<M>(
    (m, n): (usize, usize),
    matrix: &impl Index<(usize, usize), Output = Decimal>,
    tolerance: &Decimal,
    cutoff: &Decimal,
    max_sweeps: usize,
    cx: &mut Context,
    wrap: impl Fn(usize, usize, Vec<Decimal>) -> Result<M, Error>,
) -> Result<Svd<M>, Error> {
    let thresholds = parameters((m, n), tolerance, cutoff, max_sweeps, cx)?;
    let mut a = Vec::with_capacity(m * n);
    for i in 0..m {
        for j in 0..n {
            a.push(input(&matrix[(i, j)])?);
        }
    }
    solve((m, n), &a, thresholds, max_sweeps, cx, wrap)
}

// Both callers supply a validated row-major matrix.
pub(super) fn solve<M>(
    (m, n): (usize, usize),
    a: &[Decimal],
    (tolerance, cutoff): (Decimal, Decimal),
    max_sweeps: usize,
    cx: &mut Context,
    wrap: impl Fn(usize, usize, Vec<Decimal>) -> Result<M, Error>,
) -> Result<Svd<M>, Error> {
    let mut guard = Context::new(cx.precision() + 16).map_err(|_| Error::Limit)?;
    let result = Jacobi::new((m, n), a, &mut guard).and_then(|mut state| {
        state.iterate(&tolerance, &cutoff, max_sweeps, &mut guard)?;
        state.normalize(&mut guard)?;
        Ok(state)
    });
    cx.raise(guard.status());
    let state = result?;
    let mut finalizer = *cx;
    finalizer.clear_status();
    finalizer.raise(guard.status());
    let result = state.finish((m, n), &mut finalizer);
    cx.raise(finalizer.status());
    let factors = result?;
    let r = factors.values.len();
    let max_residual = diagnostics::residual((m, n), a, &factors)?;
    let max_u_orthogonality_error = diagnostics::orthogonality(m, r, &factors.u)?;
    let max_v_orthogonality_error = diagnostics::orthogonality(n, r, &factors.v)?;
    Ok(Svd {
        u: wrap(m, r, factors.u)?,
        v: wrap(n, r, factors.v)?,
        singular_values: factors.values,
        sweeps: state.sweeps,
        rotations: state.rotations,
        max_correlation: state.max_correlation,
        max_residual,
        max_u_orthogonality_error,
        max_v_orthogonality_error,
    })
}

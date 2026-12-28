//! Shared row-major Householder workspace.

use core::ops::Index;

use numkit::{Decimal, DecimalDot};

use super::{Context, Qr, QrError as Error, Status};

const SIDE: usize = 64;

pub(crate) mod similarity;

fn input(x: &Decimal) -> Result<Decimal, Error> {
    if !x.is_finite() {
        return Err(Error::NonFinite);
    }
    if x.is_zero() {
        return Ok(Decimal::ZERO);
    }
    if x.precision() > 1024 || x.adjusted().unsigned_abs() > 1024 {
        return Err(Error::Limit);
    }
    Ok(x.clone())
}

// Preserve earlier sticky flags without treating them as new errors.
fn operation<T>(
    cx: &mut Context,
    f: impl FnOnce(&mut Context) -> Result<T, Error>,
) -> Result<T, Error> {
    let mut work = *cx;
    work.clear_status();
    let result = f(&mut work);
    cx.raise(work.status());
    result
}

fn check(x: Decimal, cx: &Context) -> Result<Decimal, Error> {
    if !x.is_finite() || cx.status().intersects(Status::UNDERFLOW | Status::OVERFLOW) {
        return Err(Error::Arithmetic(cx.status()));
    }
    if x.is_zero() {
        return Ok(Decimal::ZERO);
    }
    if x.adjusted().unsigned_abs() > 8192 {
        return Err(Error::Limit);
    }
    Ok(x)
}

fn accumulator() -> Result<DecimalDot, Error> {
    DecimalDot::with_limits(32768, 2 * SIDE).map_err(|_| Error::Limit)
}

fn dot<'a>(
    v: &[Decimal],
    column: impl Iterator<Item = &'a Decimal>,
    cx: &mut Context,
) -> Result<Decimal, Error> {
    let mut sum = accumulator()?;
    for (x, y) in v.iter().zip(column) {
        sum.add_product(x, y).map_err(|_| Error::Limit)?;
    }
    check(sum.finish_round(cx), cx)
}

// H = I + scale v vᵀ, restricted to the rows starting at "start".
struct Reflection {
    start: usize,
    v: Vec<Decimal>,
    scale: Decimal,
}

impl Reflection {
    fn new(start: usize, mut v: Vec<Decimal>, cx: &mut Context) -> Result<(Self, Decimal), Error> {
        // Choose the sign of the new diagonal opposite to x₀ so that
        // v = x - diagonal e₁ adds magnitudes instead of cancelling.
        let square = dot(&v, v.iter(), cx)?;
        let diagonal = check(cx.sqrt(&square), cx)?.with_sign(!v[0].is_sign_negative());
        v[0] = check(cx.sub(&v[0], &diagonal), cx)?;
        let denominator = dot(&v, v.iter(), cx)?;
        let scale = check(cx.div(&Decimal::from(-2), &denominator), cx)?;
        Ok((Self { start, v, scale }, diagonal))
    }

    // Left-multiply the selected columns. Each projection sums products
    // exactly and each entry update uses a single fused operation.
    fn apply(
        &self,
        a: &mut [Decimal],
        width: usize,
        first: usize,
        cx: &mut Context,
    ) -> Result<(), Error> {
        let tail = &mut a[self.start * width..];
        for j in first..width {
            let product = dot(&self.v, tail.chunks_exact(width).map(|row| &row[j]), cx)?;
            if product.is_zero() {
                continue;
            }
            let multiple = check(cx.mul(&self.scale, &product), cx)?;
            for (vi, row) in self.v.iter().zip(tail.chunks_exact_mut(width)) {
                row[j] = check(cx.fma(&multiple, vi, &row[j]), cx)?;
            }
        }
        Ok(())
    }
}

fn householder(
    (m, n): (usize, usize),
    r: &mut Vec<Decimal>,
    cx: &mut Context,
) -> Result<Vec<Decimal>, Error> {
    let k = m.min(n);
    let mut reflections = Vec::with_capacity(k);
    for i in 0..k {
        if (i + 1..m).all(|row| r[row * n + i].is_zero()) {
            continue;
        }
        let column = (i..m)
            .map(|row| core::mem::replace(&mut r[row * n + i], Decimal::ZERO))
            .collect();
        let (h, diagonal) = Reflection::new(i, column, cx)?;
        r[i * n + i] = diagonal;
        h.apply(r, n, i + 1, cx)?;
        reflections.push(h);
    }
    r.truncate(k * n);
    // R = H_last ... H_first A. Form only the first k columns of
    // Q = H_first ... H_last by applying the reflectors in reverse.
    let mut q = vec![Decimal::ZERO; m * k];
    for i in 0..k {
        q[i * k + i] = Decimal::ONE;
    }
    for h in reflections.iter().rev() {
        h.apply(&mut q, k, h.start, cx)?;
    }
    Ok(q)
}

pub(super) fn factor(
    (m, n): (usize, usize),
    matrix: &impl Index<(usize, usize), Output = Decimal>,
    cx: &mut Context,
) -> Result<(Vec<Decimal>, Vec<Decimal>), Error> {
    if m.max(n) > SIDE || cx.precision() > 1024 {
        return Err(Error::Limit);
    }
    let mut r = Vec::with_capacity(m * n);
    for i in 0..m {
        for j in 0..n {
            r.push(input(&matrix[(i, j)])?);
        }
    }
    operation(cx, |work| {
        let mut guard = Context::new(work.precision() + 12).map_err(|_| Error::Limit)?;
        let result = householder((m, n), &mut r, &mut guard);
        work.raise(guard.status());
        let mut q = result?;
        for entry in q.iter_mut().chain(&mut r) {
            *entry = check(work.round(entry), work)?;
        }
        Ok((q, r))
    })
}

pub(super) fn solve<'a>(
    factors: &Qr<impl Index<(usize, usize), Output = Decimal>>,
    (m, n): (usize, usize),
    rhs: impl ExactSizeIterator<Item = &'a Decimal>,
    cutoff: &Decimal,
    cx: &mut Context,
) -> Result<Vec<Decimal>, Error> {
    if m < n {
        return Err(Error::Wide);
    }
    if rhs.len() != m {
        return Err(Error::Length {
            expected: m,
            actual: rhs.len(),
        });
    }
    if !cutoff.is_finite() || cutoff < &Decimal::ZERO {
        return Err(Error::InvalidCutoff);
    }
    if cx.precision() > 1024 {
        return Err(Error::Limit);
    }
    let cutoff = input(cutoff)?;
    let b = rhs.map(input).collect::<Result<Vec<_>, _>>()?;
    for i in 0..n {
        if factors.r[(i, i)].abs() <= cutoff {
            return Err(Error::SmallDiagonal { column: i });
        }
    }
    operation(cx, |work| {
        let mut x = vec![Decimal::ZERO; n];
        for i in (0..n).rev() {
            // Round the projection minus the known terms only once.
            let mut sum = accumulator()?;
            for (row, bi) in b.iter().enumerate() {
                sum.add_product(&factors.q[(row, i)], bi)
                    .map_err(|_| Error::Limit)?;
            }
            for (j, xj) in x.iter().enumerate().skip(i + 1) {
                sum.add_product(&-&factors.r[(i, j)], xj)
                    .map_err(|_| Error::Limit)?;
            }
            let residual = check(sum.finish_round(work), work)?;
            x[i] = check(work.div(&residual, &factors.r[(i, i)]), work)?;
        }
        Ok(x)
    })
}

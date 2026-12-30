//! Two-sided Householder reduction to upper Hessenberg form.
use core::ops::Index;

use numkit::{DecimalDot, Rational};

use super::{
    Context, Decimal, Error as QrError, Reflection, Status, accumulator, check, dot, input,
};
use crate::{Hessenberg, HessenbergError as Error};

fn failure(error: QrError) -> Error {
    match error {
        QrError::Arithmetic(status) => Error::Arithmetic(status),
        QrError::NonFinite => Error::NonFinite,
        // QR-specific solve errors never arise in a reflection.
        _ => Error::Limit,
    }
}

impl Reflection {
    // Apply the same reflector on the right to the corresponding
    // columns. A short reflector leaves a trailing split intact.
    fn apply_right(&self, a: &mut [Decimal], n: usize, cx: &mut Context) -> Result<(), QrError> {
        for row in a.chunks_exact_mut(n) {
            let tail = &mut row[self.start..self.start + self.v.len()];
            let product = dot(&self.v, tail.iter(), cx)?;
            if product.is_zero() {
                continue;
            }
            let multiple = check(cx.mul(&self.scale, &product), cx)?;
            for (value, vi) in tail.iter_mut().zip(&self.v) {
                *value = check(cx.fma(&multiple, vi, &*value), cx)?;
            }
        }
        Ok(())
    }
}

// Applying F on each side and multiplying Q by F on the right
// preserves A Q = Q H in exact arithmetic since F² = I.
fn reduce(
    n: usize,
    h: &mut [Decimal],
    q: &mut [Decimal],
    cx: &mut Context,
) -> Result<usize, QrError> {
    let mut reflections = 0;
    for j in 0..n.saturating_sub(2) {
        let start = j + 1;
        let Some(last) = (start + 1..n).rfind(|&i| !h[i * n + j].is_zero()) else {
            continue;
        };
        let tail = (start..=last)
            .map(|i| core::mem::replace(&mut h[i * n + j], Decimal::ZERO))
            .collect();
        let (f, diagonal) = Reflection::new(start, tail, cx)?;
        h[start * n + j] = diagonal;
        f.apply(h, n, start, cx)?;
        f.apply_right(h, n, cx)?;
        f.apply_right(q, n, cx)?;
        reflections += 1;
    }
    Ok(reflections)
}

fn add(sum: &mut DecimalDot, x: &Decimal, y: &Decimal) -> Result<(), Error> {
    sum.add_product(x, y).map_err(|_| Error::Limit)
}

// At most 64 terms per sum. Two carry digits above the 32768-place
// accumulator span suffice. Also check that no digit was lost.
fn diagnostics(
    n: usize,
    a: &[Decimal],
    q: &[Decimal],
    h: &[Decimal],
) -> Result<(Decimal, Decimal), Error> {
    let mut exact = Context::new(32768 + 2).map_err(|_| Error::Limit)?;
    let mut residual = Decimal::ZERO;
    let mut orthogonality = Decimal::ZERO;
    for i in 0..n {
        for j in 0..n {
            let mut r = accumulator().map_err(failure)?;
            let mut o = accumulator().map_err(failure)?;
            for k in 0..n {
                add(&mut r, &a[i * n + k], &q[k * n + j])?;
                add(&mut r, &-&q[i * n + k], &h[k * n + j])?;
                add(&mut o, &q[k * n + i], &q[k * n + j])?;
            }
            if i == j {
                add(&mut o, &-Decimal::ONE, &Decimal::ONE)?;
            }
            let r = r.finish_round(&mut exact).abs();
            let o = o.finish_round(&mut exact).abs();
            if !r.is_finite() || !o.is_finite() || exact.status().contains(Status::INEXACT) {
                return Err(Error::Limit);
            }
            if r > residual {
                residual = r;
            }
            if o > orthogonality {
                orthogonality = o;
            }
        }
    }
    let e = orthogonality.to_rational().map_err(|_| Error::Limit)?;
    if Rational::from_integer(n as i128) * e >= Rational::ONE {
        return Err(Error::UnresolvedBasis);
    }
    Ok((residual, orthogonality))
}

pub(crate) mod schur;

struct Reduction {
    n: usize,
    a: Vec<Decimal>,
    h: Vec<Decimal>,
    q: Vec<Decimal>,
    reflections: usize,
}

fn prepare(
    (rows, columns): (usize, usize),
    matrix: &impl Index<(usize, usize), Output = Decimal>,
    cx: &mut Context,
) -> Result<Reduction, Error> {
    if rows != columns {
        return Err(Error::NonSquare { rows, columns });
    }
    let n = rows;
    if n > 32 || cx.precision() > 512 {
        return Err(Error::Limit);
    }
    let mut a = Vec::with_capacity(n * n);
    for i in 0..n {
        for j in 0..n {
            let x = input(&matrix[(i, j)]).map_err(failure)?;
            if x.precision() > 512 || x.adjusted().unsigned_abs() > 512 {
                return Err(Error::Limit);
            }
            a.push(x);
        }
    }
    let mut h = a.clone();
    let mut q = vec![Decimal::ZERO; n * n];
    for i in 0..n {
        q[i * n + i] = Decimal::ONE;
    }
    let mut work = Context::new(cx.precision() + 16).map_err(|_| Error::Limit)?;
    let result = reduce(n, &mut h, &mut q, &mut work);
    cx.raise(work.status());
    let reflections = result.map_err(failure)?;
    Ok(Reduction {
        n,
        a,
        h,
        q,
        reflections,
    })
}

fn finish(
    n: usize,
    a: &[Decimal],
    q: &mut [Decimal],
    h: &mut [Decimal],
    cx: &mut Context,
) -> Result<(Decimal, Decimal), Error> {
    super::operation(cx, |output| {
        for value in h.iter_mut().chain(q.iter_mut()) {
            *value = check(output.round(value), output)?;
        }
        Ok(())
    })
    .map_err(failure)?;
    diagnostics(n, a, q, h)
}

pub(crate) fn compute<M>(
    shape: (usize, usize),
    matrix: &impl Index<(usize, usize), Output = Decimal>,
    cx: &mut Context,
    wrap: impl Fn(usize, Vec<Decimal>) -> Result<M, Error>,
) -> Result<Hessenberg<M>, Error> {
    let Reduction {
        n,
        a,
        mut h,
        mut q,
        reflections,
    } = prepare(shape, matrix, cx)?;
    let (max_residual, max_orthogonality_error) = finish(n, &a, &mut q, &mut h, cx)?;
    Ok(Hessenberg {
        h: wrap(n, h)?,
        q: wrap(n, q)?,
        reflections,
        max_residual,
        max_orthogonality_error,
    })
}

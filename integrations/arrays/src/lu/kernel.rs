//! Partial pivoting in a dense row-major workspace.
use core::ops::Index;

use numkit::{Context, Decimal, DecimalDot, Status};

use super::{LuError as Error, SolveError};

fn input(x: &Decimal) -> Result<(), Error> {
    if !x.is_finite() {
        return Err(Error::NonFinite);
    }
    if !x.is_zero() && (x.precision() > 1024 || x.adjusted().unsigned_abs() > 1024) {
        return Err(Error::Limit);
    }
    Ok(())
}

// Use fresh flags to distinguish failures here from an earlier calculation.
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
    Ok(x)
}

fn panel(
    a: &mut [Decimal],
    permutation: &mut [usize],
    start: usize,
    end: usize,
    cx: &mut Context,
) -> Result<(), Error> {
    let n = permutation.len();
    for k in start..end {
        let mut pivot = k;
        for i in k + 1..n {
            if a[i * n + k].abs() > a[pivot * n + k].abs() {
                pivot = i;
            }
        }
        if a[pivot * n + k].is_zero() {
            return Err(Error::ZeroPivot { column: k });
        }
        let (head, tail) = a[k * n..].split_at_mut(n);
        if pivot != k {
            // Earlier columns already contain L multipliers. These must
            // follow the row through every later pivot.
            head.swap_with_slice(&mut tail[(pivot - k - 1) * n..(pivot - k) * n]);
            permutation.swap(k, pivot);
        }
        for row in tail.chunks_exact_mut(n) {
            if row[k].is_zero() {
                continue;
            }
            let multiplier = check(cx.div(&row[k], &head[k]), cx)?;
            let minus = -&multiplier;
            for (entry, upper) in row[k + 1..end].iter_mut().zip(&head[k + 1..end]) {
                *entry = check(cx.fma(&minus, upper, entry), cx)?;
            }
            row[k] = multiplier;
        }
    }
    Ok(())
}

/// Order of row operations within a panel and its trailing block.
#[derive(Clone, Copy)]
pub(super) enum Plan {
    Plain,
    Blocked(usize),
    #[cfg(feature = "rayon")]
    Parallel(usize),
}

impl Plan {
    fn width(self, n: usize, p: usize) -> Result<usize, Error> {
        // Same total rounded coefficient-digit budget as the original
        // 128 × 128 factorization at its maximum precision.
        if n > 512 || p > 1024 || n * n * p > 128 * 128 * 1024 {
            return Err(Error::Limit);
        }
        let block = match self {
            Self::Plain if n > 128 => return Err(Error::Limit),
            Self::Plain => n.max(1),
            Self::Blocked(w) => w,
            #[cfg(feature = "rayon")]
            Self::Parallel(w) => w,
        };
        if !(1..=128).contains(&block) {
            return Err(Error::Limit);
        }
        Ok(block)
    }
}

// Apply one sequence of rank-one corrections to the trailing part
// of a row. The pivot order within each output is always increasing.
// In the top block, upper contains only preceding rows of the panel.
fn update(
    row: &mut [Decimal],
    upper: &[Decimal],
    start: usize,
    end: usize,
    width: usize,
    cx: &mut Context,
) -> Result<(), Error> {
    let n = row.len();
    let (multipliers, trailing) = row.split_at_mut(end);
    for (tile, chunk) in trailing.chunks_mut(width).enumerate() {
        let first = end + tile * width;
        for (m, u) in multipliers[start..].iter().zip(upper.chunks_exact(n)) {
            if m.is_zero() {
                continue;
            }
            let minus = -m;
            for (value, v) in chunk.iter_mut().zip(&u[first..]) {
                *value = check(cx.fma(&minus, v, value), cx)?;
            }
        }
    }
    Ok(())
}

fn eliminate(
    a: &mut [Decimal],
    permutation: &mut [usize],
    plan: Plan,
    width: usize,
    cx: &mut Context,
) -> Result<(), Error> {
    let n = permutation.len();
    for start in (0..n).step_by(width) {
        let end = n.min(start + width);
        panel(a, permutation, start, end, cx)?;
        if end == n {
            break;
        }

        // Form U12 by forward substitution on the pivoted panel.
        let (top, bottom) = a[start * n..].split_at_mut((end - start) * n);
        for i in 1..end - start {
            let (known, rest) = top.split_at_mut(i * n);
            update(&mut rest[..n], known, start, end, width, cx)?;
        }

        // Schur complement A22 − L21 U12. No row depends on another.
        let row_update =
            |row: &mut [Decimal], work: &mut Context| update(row, top, start, end, width, work);
        match plan {
            Plan::Plain | Plan::Blocked(_) => {
                for row in bottom.chunks_exact_mut(n) {
                    row_update(row, cx)?;
                }
            }
            #[cfg(feature = "rayon")]
            Plan::Parallel(_) => {
                use rayon::{iter::ParallelIterator, slice::ParallelSliceMut};
                let outcomes: Vec<_> = bottom
                    .par_chunks_exact_mut(n)
                    .map(|row| {
                        let mut work = *cx;
                        work.clear_status();
                        let result = row_update(row, &mut work);
                        (work.status(), result)
                    })
                    .collect();
                for (flags, result) in outcomes {
                    cx.raise(flags);
                    if let Err(Error::Arithmetic(_)) = result {
                        return Err(Error::Arithmetic(cx.status()));
                    }
                    result?;
                }
            }
        }
    }
    Ok(())
}

pub(super) fn factor(
    (rows, columns): (usize, usize),
    matrix: &impl Index<(usize, usize), Output = Decimal>,
    cx: &mut Context,
    plan: Plan,
) -> Result<(Vec<Decimal>, Vec<usize>), Error> {
    if rows != columns {
        return Err(Error::Shape(SolveError::NonSquare { rows, columns }));
    }
    let width = plan.width(rows, cx.precision())?;
    for i in 0..rows {
        for j in 0..columns {
            input(&matrix[(i, j)])?;
        }
    }
    operation(cx, |work| {
        let mut a = Vec::with_capacity(rows * columns);
        for i in 0..rows {
            for j in 0..columns {
                let value = &matrix[(i, j)];
                a.push(if value.is_zero() {
                    Decimal::ZERO
                } else {
                    check(work.round(value), work)?
                });
            }
        }
        let mut permutation: Vec<_> = (0..rows).collect();
        eliminate(&mut a, &mut permutation, plan, width, work)?;
        Ok((a, permutation))
    })
}

pub(super) fn solve<'a>(
    packed: &impl Index<(usize, usize), Output = Decimal>,
    permutation: &[usize],
    rhs: impl ExactSizeIterator<Item = &'a Decimal>,
    cx: &mut Context,
) -> Result<Vec<Decimal>, Error> {
    let n = permutation.len();
    if rhs.len() != n {
        return Err(Error::Shape(SolveError::Length {
            expected: n,
            actual: rhs.len(),
        }));
    }
    if cx.precision() > 1024 {
        return Err(Error::Limit);
    }
    let b: Vec<_> = rhs.collect();
    for entry in &b {
        input(entry)?;
    }
    let mut x: Vec<_> = permutation
        .iter()
        .map(|&i| {
            if b[i].is_zero() {
                Decimal::ZERO
            } else {
                b[i].clone()
            }
        })
        .collect();
    operation(cx, |work| {
        for upper in [false, true] {
            for step in 0..n {
                let i = if upper { n - 1 - step } else { step };
                let known = if upper { i + 1..n } else { 0..i };
                let mut sum = DecimalDot::with_limits(32768, n + 1).map_err(|_| Error::Limit)?;
                sum.add_product(&Decimal::ONE, &x[i])
                    .map_err(|_| Error::Limit)?;
                for j in known {
                    sum.add_product(&-&packed[(i, j)], &x[j])
                        .map_err(|_| Error::Limit)?;
                }
                let residual = check(sum.finish_round(work), work)?;
                x[i] = if upper {
                    check(work.div(&residual, &packed[(i, i)]), work)?
                } else {
                    residual // L has a unit diagonal.
                };
            }
        }
        Ok(x)
    })
}

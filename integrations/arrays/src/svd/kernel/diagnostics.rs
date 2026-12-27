//! Exact checks on returned factors, independent of the working context.

use super::{Context, Decimal, DecimalDot, Error, Factors, SPAN, Status, add, dot};

// At most 17 terms per sum, so reserve two carry digits on top of
// the dot product span. Even a scaled entry of U takes ≤ 1024 digits.
fn exact() -> Result<Context, Error> {
    Context::new(SPAN + 2).map_err(|_| Error::Limit)
}

fn accumulate(max: &mut Decimal, sum: DecimalDot, cx: &mut Context) -> Result<(), Error> {
    let x = sum.finish_round(cx).abs();
    if !x.is_finite() || cx.status().contains(Status::INEXACT) {
        return Err(Error::Limit);
    }
    if x > *max {
        *max = x;
    }
    Ok(())
}

pub(super) fn residual(
    (m, n): (usize, usize),
    a: &[Decimal],
    f: &Factors,
) -> Result<Decimal, Error> {
    let mut cx = exact()?;
    let mut max = Decimal::ZERO;
    let r = f.values.len();
    for i in 0..m {
        let row: Vec<_> = f
            .values
            .iter()
            .enumerate()
            .map(|(k, s)| cx.mul(s, &f.u[i * r + k]))
            .collect();
        for j in 0..n {
            let mut sum = dot()?;
            for (k, x) in row.iter().enumerate() {
                add(&mut sum, x, &f.v[j * r + k])?;
            }
            add(&mut sum, &-&a[i * n + j], &Decimal::ONE)?;
            accumulate(&mut max, sum, &mut cx)?;
        }
    }
    Ok(max)
}

pub(super) fn orthogonality(rows: usize, r: usize, q: &[Decimal]) -> Result<Decimal, Error> {
    let mut cx = exact()?;
    let mut max = Decimal::ZERO;
    for i in 0..r {
        for j in 0..=i {
            let mut sum = dot()?;
            for k in 0..rows {
                add(&mut sum, &q[k * r + i], &q[k * r + j])?;
            }
            if i == j {
                add(&mut sum, &-Decimal::ONE, &Decimal::ONE)?;
            }
            accumulate(&mut max, sum, &mut cx)?;
        }
    }
    Ok(max)
}

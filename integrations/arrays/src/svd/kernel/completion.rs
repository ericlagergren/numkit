//! Deterministic completion and exact independence test of a square basis.
use core::ops::Index;

use numkit::Rational;

use super::{Context, Decimal, Error, check, diagnostics, norm, product};
use crate::FullSvdError;

// Use two passes even for the retained columns. They may no longer
// be orthonormal after rounding at the requested precision.
fn orthogonalize(
    x: &mut [Decimal],
    basis: &[Vec<Decimal>],
    cx: &mut Context,
) -> Result<(), FullSvdError> {
    for _ in 0..2 {
        for q in basis {
            let factor = -product(q, x, cx)?;
            for (value, y) in x.iter_mut().zip(q) {
                *value = check(cx.fma(&factor, y, &*value), cx)?;
            }
        }
    }
    let length = norm(x, cx)?;
    if length.is_zero() {
        return Err(FullSvdError::UnresolvedBasis);
    }
    for value in x {
        *value = check(cx.div(&*value, &length), cx)?;
    }
    Ok(())
}

// Work on a separate basis. Only the newly completed columns are
// rounded into the final matrix. In particular, the leading columns
// keep their original decimals even under directed rounding.
fn fill(
    d: usize,
    retained: usize,
    matrix: &mut [Decimal],
    work: &mut Context,
    output: &mut Context,
) -> Result<(), FullSvdError> {
    let mut basis = Vec::with_capacity(d);
    let mut score = vec![Decimal::ZERO; d];
    for j in 0..d {
        let mut x = vec![Decimal::ZERO; d];
        if j < retained {
            for (i, value) in x.iter_mut().enumerate() {
                *value = matrix[i * d + j].clone();
            }
        } else {
            // For orthonormal Q the squared length of the projection
            // of eᵢ onto the complement is 1 − sumⱼ Qᵢⱼ². Prefer the
            // smallest row sum and keep the first index on a tie.
            let mut pivot = 0;
            for i in 1..d {
                if score[i] < score[pivot] {
                    pivot = i;
                }
            }
            x[pivot] = Decimal::ONE;
        }
        orthogonalize(&mut x, &basis, work)?;
        for (i, value) in x.iter().enumerate() {
            if j >= retained {
                matrix[i * d + j] = check(output.round(value), output)?;
            }
            if j + 1 < d {
                score[i] = check(work.fma(value, value, &score[i]), work)?;
            }
        }
        basis.push(x);
    }
    Ok(())
}

pub(crate) fn extend(
    d: usize,
    retained: usize,
    compact: &impl Index<(usize, usize), Output = Decimal>,
    cx: &mut Context,
) -> Result<(Vec<Decimal>, Decimal), FullSvdError> {
    let len = d.checked_mul(d).ok_or(Error::Limit)?;
    let mut matrix = Vec::new();
    matrix.try_reserve_exact(len).map_err(|_| Error::Limit)?;
    matrix.resize(len, Decimal::ZERO);
    for j in 0..retained {
        for i in 0..d {
            matrix[i * d + j] = compact[(i, j)].clone();
        }
    }
    if retained < d {
        let work_precision = cx.precision().checked_add(16).ok_or(Error::Limit)?;
        let mut work = Context::new(work_precision).map_err(|_| Error::Limit)?;
        let mut output = *cx;
        output.clear_status();
        let result = fill(d, retained, &mut matrix, &mut work, &mut output);
        cx.raise(work.status() | output.status());
        result?;
    }

    let error = diagnostics::orthogonality(d, d, &matrix)?;
    // A strict infinity norm bound on QᵀQ − I guarantees that QᵀQ
    // is invertible. Compare exactly even at very low precision.
    let exact = error.to_rational().map_err(|_| Error::Limit)?;
    if Rational::from_integer(d as i128) * exact >= Rational::ONE {
        return Err(FullSvdError::UnresolvedBasis);
    }
    Ok((matrix, error))
}

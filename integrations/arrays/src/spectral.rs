//! Shared directed arithmetic for the two spectral certificates.

use numkit::{Context, Decimal, Status};

use crate::{EigenError, SvdError};

pub(super) enum Error {
    Limit,
    Arithmetic(Status),
}

impl From<Error> for EigenError {
    fn from(error: Error) -> Self {
        match error {
            Error::Limit => Self::Limit,
            Error::Arithmetic(s) => Self::Arithmetic(s),
        }
    }
}

impl From<Error> for SvdError {
    fn from(error: Error) -> Self {
        match error {
            Error::Limit => Self::Limit,
            Error::Arithmetic(s) => Self::Arithmetic(s),
        }
    }
}

pub(super) fn finite(x: Decimal, cx: &Context) -> Result<Decimal, Error> {
    if !x.is_finite() || cx.status().intersects(Status::UNDERFLOW | Status::OVERFLOW) {
        return Err(Error::Arithmetic(cx.status()));
    }
    Ok(x)
}

// Both solvers have validated each endpoint and the precision. Clamp to
// the actual interval even when the rounded mean falls outside it. If
// cancellation gives a center too small for Jacobi, zero is admissible.
pub(super) fn entry(
    lo: &Decimal,
    hi: &Decimal,
    cx: &mut Context,
    up: &mut Context,
) -> Result<(Decimal, Decimal), Error> {
    if lo == hi {
        return Ok((lo.clone(), Decimal::ZERO));
    }
    let m = cx
        .mean(&[lo.clone(), hi.clone()])
        .map_err(|_| Error::Limit)?;
    let m = finite(m, cx)?;
    let center = if &m < lo {
        lo.clone()
    } else if &m > hi {
        hi.clone()
    } else if m.is_zero() || m.adjusted() < -512 {
        Decimal::ZERO
    } else {
        m
    };
    // Include any center rounding. Half the width can be too small.
    let left = finite(up.sub(&center, lo), up)?;
    let right = finite(up.sub(hi, &center), up)?;
    Ok((center, if left > right { left } else { right }))
}

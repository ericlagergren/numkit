//! Checked sizes and fallible dynamic storage for validated solvers.

use alloc::vec::Vec;
use core::mem::size_of;

use super::RealError;

/// Largest number of `T` elements whose byte size fits in `byte_limit`.
pub(super) const fn max_elements<T>(byte_limit: usize) -> usize {
    match byte_limit.checked_div(size_of::<T>()) {
        Some(n) => n,
        None => usize::MAX,
    }
}

/// Largest `n` such that `n²` elements of `T` fit in `byte_limit`.
pub(super) const fn max_square_dimension<T>(byte_limit: usize) -> usize {
    max_elements::<T>(byte_limit).isqrt()
}

/// Largest `n` such that `n² + 2n` elements of `T` fit in `byte_limit`.
pub(super) const fn max_field_dimension<T>(byte_limit: usize) -> usize {
    max_elements::<T>(byte_limit)
        .saturating_add(1)
        .isqrt()
        .saturating_sub(1)
}

/// Verify that `count` elements of `T` fit within `byte_limit` without overflow.
pub(super) fn checked_elements<T>(count: usize, byte_limit: usize) -> Result<usize, RealError> {
    count
        .checked_mul(size_of::<T>())
        .filter(|&bytes| bytes <= byte_limit)
        .ok_or(RealError::Limit)?;
    Ok(count)
}

/// Verify that an `n × n` matrix of `T` fits within `byte_limit` without overflow.
pub(super) fn checked_square_elements<T>(n: usize, byte_limit: usize) -> Result<usize, RealError> {
    let count = n.checked_mul(n).ok_or(RealError::Limit)?;
    checked_elements::<T>(count, byte_limit)
}

/// Verify that `n² + 2n` elements of `T` (a `Field` value, time, and Jacobian) fit in `byte_limit`.
pub(super) fn checked_field_elements<T>(n: usize, byte_limit: usize) -> Result<usize, RealError> {
    let cells = n.checked_mul(n).ok_or(RealError::Limit)?;
    let vectors = n.checked_mul(2).ok_or(RealError::Limit)?;
    let total = cells.checked_add(vectors).ok_or(RealError::Limit)?;
    checked_elements::<T>(total, byte_limit)?;
    Ok(cells)
}

/// Fallibly reserve an exact `Vec<T>` capacity after checking its byte size.
pub(super) fn try_vec<T>(len: usize) -> Result<Vec<T>, RealError> {
    checked_elements::<T>(len, isize::MAX as usize)?;
    let mut vec = Vec::new();
    vec.try_reserve_exact(len).map_err(|_| RealError::Limit)?;
    Ok(vec)
}

/// Fallibly allocate a `Vec<T>` containing `len` clones of `value`.
pub(super) fn try_vec_filled<T: Clone>(value: &T, len: usize) -> Result<Vec<T>, RealError> {
    if len == 0 {
        return Ok(Vec::new());
    }
    let mut vec = try_vec(len)?;
    vec.resize(len, value.clone());
    Ok(vec)
}

/// Fallibly clone a slice into a new `Vec<T>`.
pub(super) fn try_vec_from_slice<T: Clone>(slice: &[T]) -> Result<Vec<T>, RealError> {
    let mut vec = try_vec(slice.len())?;
    vec.extend_from_slice(slice);
    Ok(vec)
}

/// Fallibly push one item onto `vec`.
pub(super) fn try_push<T>(vec: &mut Vec<T>, value: T) -> Result<(), RealError> {
    vec.try_reserve(1).map_err(|_| RealError::Limit)?;
    vec.push(value);
    Ok(())
}

/// Fallibly insert one item into `vec` at `index`.
pub(super) fn try_insert<T>(vec: &mut Vec<T>, index: usize, value: T) -> Result<(), RealError> {
    vec.try_reserve(1).map_err(|_| RealError::Limit)?;
    vec.insert(index, value);
    Ok(())
}

/// View a slice as a fixed-size array reference without copying.
pub(super) fn try_as_array<T, const N: usize>(slice: &[T]) -> Result<&[T; N], RealError> {
    <&[T; N]>::try_from(slice).map_err(|_| RealError::Domain)
}

/// Convert a `Vec<T>` into a fixed-size array `[T; N]`.
pub(super) fn try_into_array<T, const N: usize>(vec: Vec<T>) -> Result<[T; N], RealError> {
    vec.try_into().map_err(|_| RealError::Domain)
}

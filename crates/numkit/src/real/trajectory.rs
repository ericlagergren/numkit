//! Uniform enclosures for constant affine differential equations.
//!
//! The time interval can include negative times and need not start at zero.

use alloc::vec::Vec;

use crate::{
    Context, Decimal,
    real::{
        Bounds, RealError,
        workspace::{
            checked_square_elements, max_square_dimension, try_into_array, try_vec_filled,
            try_vec_from_slice,
        },
    },
};

mod subdivision;
pub use subdivision::{
    Enclosure, MAX_STEPS, MAX_TERMS, Subdivided, Subdivision, enclose_subdivided,
};

/// Maximum number of state coordinates.
pub const MAX_DIMENSION: usize = max_square_dimension::<Bounds>(isize::MAX as usize);
/// Maximum Taylor degree allowing both the first omitted index and
/// the next divisor in the geometric tail estimate to fit in `usize`.
pub const MAX_ORDER: usize = usize::MAX - 2;
/// Maximum requested number of significant digits.
pub const MAX_PRECISION: usize = Context::MAX_PRECISION - 16;
/// Maximum coefficient length of each input endpoint.
pub const MAX_INPUT_DIGITS: usize = Context::MAX_PRECISION;

/// Enclosures for one elapsed-time interval.
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct Report<const N: usize> {
    /// Coordinate ranges enclosing the states at **all** requested times.
    pub state: [Bounds; N],
    /// Uniform upper bound on the magnitude of each coordinate's
    /// omitted Taylor tail. Already included in the state bounds.
    pub remainder: Decimal,
    /// Upper bound below one on the tail ratio, at working precision.
    /// Absent for zero time or an exactly zero omitted vector.
    pub ratio: Option<Decimal>,
}

/// Dynamic counterpart of [`Report`] for internal solver and subdivision storage.
pub(super) struct RawReport {
    /// Coordinate ranges enclosing the states at all requested times.
    pub(super) state: Vec<Bounds>,
    /// Uniform upper bound on the omitted Taylor tail magnitude.
    pub(super) remainder: Decimal,
    /// Upper bound below one on the tail ratio, at working precision.
    pub(super) ratio: Option<Decimal>,
}

/// Enclose y′ = A y + b with y(0) = x for every t in `elapsed`.
/// Matrix, forcing and initial entries are independent closed bounds.
/// Each realization of A and b is **constant in time**. Use a time
/// interval containing zero to cover the entire path from the initial
/// point. A singleton time bounds only the state at that time.
///
/// Keep Taylor terms through `order`, using `precision + 16` digits for
/// outward interval arithmetic. For d = max |t| and S = d A the scaled
/// coefficients are v₁ = S x + d b and vⱼ₊₁ = S vⱼ / (j+1). A geometric
/// bound from the first omitted coefficient bounds the entire tail.
/// Output states and remainder round outward to `precision` digits.
/// Repeated appearances of an uncertain parameter can widen the result.
///
/// ```
/// use numkit::Decimal as D;
/// use numkit::real::{Bounds, trajectory::enclose_affine};
///
/// // Unit acceleration from rest over −1 ≤ t ≤ 2.
/// let zero = Bounds::singleton(D::ZERO)?;
/// let one = Bounds::singleton(D::ONE)?;
/// let a = [[zero.clone(), one.clone()], [zero.clone(), zero.clone()]];
/// let time = Bounds::new(-D::ONE, D::from(2))?;
/// let r = enclose_affine(&a, &[zero.clone(), one], &[zero.clone(), zero],
///     &time, 2, 16)?;
/// assert_eq!(r.state[0], Bounds::new(D::ZERO, D::from(2))?);
/// assert_eq!(r.state[1], time);
/// assert_eq!(r.remainder, D::ZERO);
/// # Ok::<(), numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// Returns [`RealError::Limit`] for dimensions outside 1 through [`MAX_DIMENSION`],
/// degree above [`MAX_ORDER`], precision outside 1 through [`MAX_PRECISION`], or input
/// endpoints with more than [`MAX_INPUT_DIGITS`] digits. Unless the omitted vector
/// vanishes, the computed upper bound on ‖S‖∞ / (order+2) must be
/// strictly below one. Otherwise increase the degree or shorten the
/// interval. Arithmetic errors including intermediate overflow propagate.
pub fn enclose_affine<const N: usize>(
    matrix: &[[Bounds; N]; N],
    forcing: &[Bounds; N],
    initial: &[Bounds; N],
    elapsed: &Bounds,
    order: usize,
    precision: usize,
) -> Result<Report<N>, RealError> {
    if !(1..=MAX_DIMENSION).contains(&N) {
        return Err(RealError::Limit);
    }
    let report = enclose_affine_slices(
        N,
        matrix.as_flattened(),
        forcing,
        initial,
        elapsed,
        order,
        precision,
    )?;
    Ok(Report {
        state: try_into_array(report.state)?,
        remainder: report.remainder,
        ratio: report.ratio,
    })
}

/// Validate slice inputs and compute one affine enclosure step.
fn enclose_affine_slices(
    dimension: usize,
    matrix: &[Bounds],
    forcing: &[Bounds],
    initial: &[Bounds],
    elapsed: &Bounds,
    order: usize,
    precision: usize,
) -> Result<RawReport, RealError> {
    validate_slices(
        dimension, matrix, forcing, initial, elapsed, order, precision,
    )?;
    bounded_slices(
        dimension, matrix, forcing, initial, elapsed, order, precision,
    )
}

/// Check dimensions, precision, degree and input coefficient limits.
fn validate_slices(
    dimension: usize,
    matrix: &[Bounds],
    forcing: &[Bounds],
    initial: &[Bounds],
    elapsed: &Bounds,
    order: usize,
    precision: usize,
) -> Result<(), RealError> {
    if !(1..=MAX_DIMENSION).contains(&dimension)
        || order > MAX_ORDER
        || !(1..=MAX_PRECISION).contains(&precision)
    {
        return Err(RealError::Limit);
    }
    let cells = checked_square_elements::<Bounds>(dimension, isize::MAX as usize)?;
    if matrix.len() != cells || forcing.len() != dimension || initial.len() != dimension {
        return Err(RealError::Domain);
    }
    for x in matrix.iter().chain(forcing).chain(initial).chain([elapsed]) {
        let (a, b) = x.as_bounds();
        if a.precision().max(b.precision()) > MAX_INPUT_DIGITS {
            return Err(RealError::Limit);
        }
    }
    Ok(())
}

/// Maximum absolute endpoint of a bounded interval.
fn magnitude(x: &Bounds) -> Decimal {
    let (a, b) = x.as_bounds();
    if a.total_cmp_abs(b).is_gt() {
        a.abs()
    } else {
        b.abs()
    }
}

/// Bound the infinity norm over all choices of vector components.
fn norm(vector: &[Bounds]) -> Decimal {
    let mut value = Decimal::ZERO;
    for x in vector {
        let upper = magnitude(x);
        if upper > value {
            value = upper;
        }
    }
    value
}

/// Compute S v plus the supplied optional offset into `out`. Each corner update is fused.
fn apply_into(
    dimension: usize,
    matrix: &[Bounds],
    vector: &[Bounds],
    offset: Option<&[Bounds]>,
    out: &mut [Bounds],
    cx: &mut Context,
) -> Result<(), RealError> {
    let zero = Bounds::singleton(Decimal::ZERO)?;
    for (i, (row, sum)) in matrix
        .chunks_exact(dimension)
        .zip(out.iter_mut())
        .enumerate()
    {
        *sum = match offset {
            Some(bias) => bias.get(i).ok_or(RealError::Domain)?.clone(),
            None => zero.clone(),
        };
        for (a, b) in row.iter().zip(vector) {
            *sum = a.mul_add_with(b, sum, cx)?;
        }
    }
    Ok(())
}

/// The first omitted term has index order + 1. All subsequent
/// coefficients obey the same or a smaller norm ratio.
fn tail_slices(
    dimension: usize,
    matrix: &[Bounds],
    first: &[Bounds],
    order: usize,
    cx: &mut Context,
) -> Result<(Decimal, Option<Decimal>), RealError> {
    let upper = norm(first);
    if upper.is_zero() {
        return Ok((Decimal::ZERO, None));
    }
    let largest = matrix_norm_slices(dimension, matrix, cx)?;
    let divisor = Bounds::singleton(Decimal::from(order + 2))?;
    let (_, q) = Bounds::singleton(largest)?
        .div_with(&divisor, cx)?
        .into_bounds();
    if q >= Decimal::ONE {
        return Err(RealError::Limit);
    }
    let gap = Bounds::singleton(Decimal::ONE)?.sub_with(&Bounds::singleton(q.clone())?, cx)?;
    if *gap.as_bounds().0 <= Decimal::ZERO {
        return Err(RealError::Unresolved);
    }
    let (_, radius) = Bounds::singleton(upper)?.div_with(&gap, cx)?.into_bounds();
    Ok((radius, Some(q)))
}

/// Bound the maximum absolute row sum.
fn matrix_norm_slices(
    dimension: usize,
    matrix: &[Bounds],
    cx: &mut Context,
) -> Result<Decimal, RealError> {
    let mut largest = Decimal::ZERO;
    for row in matrix.chunks_exact(dimension) {
        let mut sum = Bounds::singleton(Decimal::ZERO)?;
        for x in row {
            sum = sum.add_with(&Bounds::singleton(magnitude(x))?, cx)?;
        }
        let (_, high) = sum.into_bounds();
        if high > largest {
            largest = high;
        }
    }
    Ok(largest)
}

/// Allocate the square workspace only after validating the dimensions.
#[inline(never)]
fn bounded_slices(
    dimension: usize,
    matrix: &[Bounds],
    forcing: &[Bounds],
    initial: &[Bounds],
    elapsed: &Bounds,
    order: usize,
    precision: usize,
) -> Result<RawReport, RealError> {
    let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
    let mut state = try_vec_from_slice(initial)?;
    let d = magnitude(elapsed);
    if d.is_zero() {
        for x in &mut state {
            *x = x.round_with(&mut out)?;
        }
        return Ok(RawReport {
            state,
            remainder: Decimal::ZERO,
            ratio: None,
        });
    }
    let mut cx = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
    let scale = Bounds::singleton(d)?;
    let u = elapsed.div_with(&scale, &mut cx)?;
    let square = u.square_with(&mut cx)?;
    let mut scaled = try_vec_from_slice(matrix)?;
    let mut offset = try_vec_from_slice(forcing)?;
    for entry in scaled.iter_mut().chain(&mut offset) {
        *entry = entry.mul_with(&scale, &mut cx)?;
    }
    let zero = Bounds::singleton(Decimal::ZERO)?;
    let mut v = try_vec_filled(&zero, dimension)?;
    let mut next_v = try_vec_filled(&zero, dimension)?;
    apply_into(dimension, &scaled, initial, Some(&offset), &mut v, &mut cx)?;
    let mut even = Bounds::singleton(Decimal::ONE)?;
    for j in 1..=order {
        if norm(&v).is_zero() {
            break;
        }
        // Use the square of the same time to avoid spurious negative
        // even powers when the measurement straddles zero.
        let power = if j % 2 == 0 {
            even = even.mul_with(&square, &mut cx)?;
            even.clone()
        } else {
            even.mul_with(&u, &mut cx)?
        };
        for (sum, term) in state.iter_mut().zip(&v) {
            *sum = term.mul_add_with(&power, sum, &mut cx)?;
        }
        apply_into(dimension, &scaled, &v, None, &mut next_v, &mut cx)?;
        core::mem::swap(&mut v, &mut next_v);
        let divisor = Bounds::singleton(Decimal::from(j + 1))?;
        for entry in &mut v {
            *entry = entry.div_with(&divisor, &mut cx)?;
        }
    }
    let (radius, ratio) = tail_slices(dimension, &scaled, &v, order, &mut cx)?;
    let padding = Bounds::new(-&radius, radius)?;
    for x in &mut state {
        *x = x.add_with(&padding, &mut out)?;
    }
    let (_, remainder) = padding.round_with(&mut out)?.into_bounds();
    Ok(RawReport {
        state,
        remainder,
        ratio,
    })
}

#[cfg(test)]
mod tests {
    #[cfg(target_pointer_width = "64")]
    use super::MAX_DIMENSION;
    use super::{
        Bounds, Decimal, RealError, checked_square_elements, enclose_affine_slices,
        max_square_dimension,
    };
    use crate::real::workspace::try_vec;

    #[test]
    fn dimension_matrix_overflow_and_allocation_guards() {
        let zero = Bounds::singleton(Decimal::ZERO).expect("zero interval");
        assert_eq!(
            enclose_affine_slices(0, &[], &[], &[], &zero, 1, 8).err(),
            Some(RealError::Limit)
        );
        assert_eq!(
            enclose_affine_slices(
                2,
                &[zero.clone(), zero.clone()],
                &[zero.clone(), zero.clone()],
                &[zero.clone(), zero.clone()],
                &zero,
                1,
                8,
            )
            .err(),
            Some(RealError::Domain)
        );
        // 32-bit target overflow for n * n and n * n * size_of::<Bounds>().
        let thirty_two_limit = i32::MAX as usize;
        assert_eq!(
            checked_square_elements::<Bounds>(1usize << 16, thirty_two_limit),
            Err(RealError::Limit)
        );
        let max_32 = max_square_dimension::<Bounds>(thirty_two_limit);
        assert_eq!(
            checked_square_elements::<Bounds>(max_32 + 1, thirty_two_limit),
            Err(RealError::Limit)
        );
        assert_eq!(
            try_vec::<Bounds>(
                crate::real::workspace::max_elements::<Bounds>(isize::MAX as usize)
                    .saturating_add(1)
            )
            .err(),
            Some(RealError::Limit)
        );
        assert_eq!(try_vec::<Bounds>(usize::MAX).err(), Some(RealError::Limit));
        #[cfg(target_pointer_width = "64")]
        assert_eq!(
            try_vec::<Bounds>(MAX_DIMENSION * MAX_DIMENSION).err(),
            Some(RealError::Limit)
        );
    }
}

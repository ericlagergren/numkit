//! Uniform enclosures for constant affine differential equations.
//!
//! The time interval can include negative times and need not start at zero.

use crate::{
    Context, Decimal,
    real::{Bounds, RealError},
};

mod subdivision;
pub use subdivision::{
    Enclosure, MAX_STEPS, MAX_TERMS, Subdivided, Subdivision, enclose_subdivided,
};

/// Maximum number of state coordinates.
pub const MAX_DIMENSION: usize = 8;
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
/// Returns [`RealError::Limit`] for dimensions outside 1 through 8,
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
    validate(matrix, forcing, initial, elapsed, order, precision)?;
    bounded(matrix, forcing, initial, elapsed, order, precision)
}

/// Check dimensions, precision, degree and input coefficient limits.
fn validate<const N: usize>(
    matrix: &[[Bounds; N]; N],
    forcing: &[Bounds; N],
    initial: &[Bounds; N],
    elapsed: &Bounds,
    order: usize,
    precision: usize,
) -> Result<(), RealError> {
    if !(1..=MAX_DIMENSION).contains(&N)
        || order > MAX_ORDER
        || !(1..=MAX_PRECISION).contains(&precision)
    {
        return Err(RealError::Limit);
    }
    for x in matrix
        .iter()
        .flatten()
        .chain(forcing)
        .chain(initial)
        .chain([elapsed])
    {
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

/// S v plus the supplied offset. Each corner update is fused.
fn apply<const N: usize>(
    matrix: &[[Bounds; N]; N],
    vector: &[Bounds; N],
    mut offset: [Bounds; N],
    cx: &mut Context,
) -> Result<[Bounds; N], RealError> {
    for (row, sum) in matrix.iter().zip(&mut offset) {
        for (a, b) in row.iter().zip(vector) {
            *sum = a.mul_add_with(b, sum, cx)?;
        }
    }
    Ok(offset)
}

/// The first omitted term has index order + 1. All subsequent
/// coefficients obey the same or a smaller norm ratio.
fn tail<const N: usize>(
    matrix: &[[Bounds; N]; N],
    first: &[Bounds; N],
    order: usize,
    cx: &mut Context,
) -> Result<(Decimal, Option<Decimal>), RealError> {
    let upper = norm(first);
    if upper.is_zero() {
        return Ok((Decimal::ZERO, None));
    }
    let largest = matrix_norm(matrix, cx)?;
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
fn matrix_norm<const N: usize>(
    matrix: &[[Bounds; N]; N],
    cx: &mut Context,
) -> Result<Decimal, RealError> {
    let mut largest = Decimal::ZERO;
    for row in matrix {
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
fn bounded<const N: usize>(
    matrix: &[[Bounds; N]; N],
    forcing: &[Bounds; N],
    initial: &[Bounds; N],
    elapsed: &Bounds,
    order: usize,
    precision: usize,
) -> Result<Report<N>, RealError> {
    let mut out = Context::new(precision).map_err(|_| RealError::Limit)?;
    let mut state = initial.clone();
    let d = magnitude(elapsed);
    if d.is_zero() {
        for x in &mut state {
            *x = x.round_with(&mut out)?;
        }
        return Ok(Report {
            state,
            remainder: Decimal::ZERO,
            ratio: None,
        });
    }
    let mut cx = Context::new(precision + 16).map_err(|_| RealError::Limit)?;
    let scale = Bounds::singleton(d)?;
    let u = elapsed.div_with(&scale, &mut cx)?;
    let square = u.square_with(&mut cx)?;
    let mut scaled = matrix.clone();
    let mut offset = forcing.clone();
    for entry in scaled.iter_mut().flatten().chain(&mut offset) {
        *entry = entry.mul_with(&scale, &mut cx)?;
    }
    let mut v = apply(&scaled, initial, offset, &mut cx)?;
    let mut even = Bounds::singleton(Decimal::ONE)?;
    let zero = Bounds::singleton(Decimal::ZERO)?;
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
        v = apply(&scaled, &v, core::array::from_fn(|_| zero.clone()), &mut cx)?;
        let divisor = Bounds::singleton(Decimal::from(j + 1))?;
        for entry in &mut v {
            *entry = entry.div_with(&divisor, &mut cx)?;
        }
    }
    let (radius, ratio) = tail(&scaled, &v, order, &mut cx)?;
    let padding = Bounds::new(-&radius, radius)?;
    for x in &mut state {
        *x = x.add_with(&padding, &mut out)?;
    }
    let (_, remainder) = padding.round_with(&mut out)?.into_bounds();
    Ok(Report {
        state,
        remainder,
        ratio,
    })
}

//! One-step Krawczyk certificates for square nonlinear systems.
//!
//! Supply a candidate point, a numerical preconditioner and outward
//! evaluations of the residual and Jacobian. The certificate checks a
//! contraction on the original closed box. It can succeed even at a
//! boundary root or when an individual diagonal derivative includes zero.

use alloc::vec::Vec;

use crate::{
    Context, ConversionError, Decimal,
    real::{
        Bounds, RealError,
        workspace::{
            checked_square_elements, max_square_dimension, try_as_array, try_into_array, try_vec,
            try_vec_filled, try_vec_from_slice,
        },
    },
};

/// Maximum number of coordinates in the box.
pub const MAX_DIMENSION: usize = max_square_dimension::<Bounds>(isize::MAX as usize);
/// Maximum precision in significant digits.
pub const MAX_PRECISION: usize = Context::MAX_PRECISION;

/// What a successful call established about roots in the **original** box.
/// Every conclusion depends on the enclosure contract of [`certify`].
#[derive(Clone, Debug, PartialEq)]
pub enum Outcome<const N: usize> {
    /// Exactly one root exists. It lies in these bounds.
    Certified([Bounds; N]),
    /// There are no roots in the box.
    Excluded,
    /// Every possible root remains within these bounds. Even a singleton
    /// result here does not guarantee that a root exists.
    Unresolved([Bounds; N]),
}

/// Result and diagnostic bounds for [`certify`].
#[derive(Clone, Debug, PartialEq)]
#[must_use]
pub struct Report<const N: usize> {
    /// Certificate, exclusion or remaining candidates.
    pub outcome: Outcome<N>,
    /// Upper bound on the infinity norm of I − R F′(x) throughout the box.
    pub defect_bound: Decimal,
    /// Whether the full Krawczyk image lies inside the original closed box.
    pub image_in_box: bool,
}

/// Dynamic counterpart of [`Outcome`] for internal slice-backed workspaces.
enum RawOutcome {
    /// Exactly one root exists. It lies in these bounds.
    Certified(Vec<Bounds>),
    /// There are no roots in the box.
    Excluded,
    /// Every possible root remains within these bounds.
    Unresolved(Vec<Bounds>),
}

/// Dynamic counterpart of [`Report`] for internal slice-backed workspaces.
struct RawReport {
    /// Certificate, exclusion or remaining candidates.
    outcome: RawOutcome,
    /// Upper bound on the infinity norm of I − R F′(x) throughout the box.
    defect_bound: Decimal,
    /// Whether the full Krawczyk image lies inside the original closed box.
    image_in_box: bool,
}

/// Check a candidate zero of a continuously differentiable function F
/// from N real coordinates to N real values.
///
/// Supply a finite `point` m in the closed `domain` X. The finite matrix
/// `preconditioner` R typically approximates the inverse Jacobian at m.
/// Any finite values are safe, although a poor choice can prevent a proof.
///
/// # Callback contract
///
/// F must be continuously differentiable on a neighborhood of X.
/// `function(m, cx)` must enclose every component of F(m).
/// `jacobian(X, cx)` must enclose every entry of F′(x) for **all** x
/// in X. Use row i for output i and column j for differentiation with
/// respect to coordinate j. Both callbacks get a fresh context and
/// must account for rounding errors. Incorrect enclosures or a violation
/// of differentiability can invalidate both certification and exclusion.
///
/// The image K = m − R F(m) + (I − R F′(X))(X − m) contains every root
/// in X. A disjoint coordinate excludes roots. If K lies in X and the
/// defect norm bound is strictly below one, x ↦ x − R F(x) is a contraction
/// from X to itself. Its unique fixed point is a root because the same
/// norm bound forces R to be nonsingular. Otherwise retain X ∩ K.
///
/// Each callback runs at most once. The remaining work is O(N³) interval
/// operations with O(N²) entries, including the callback output. For another
/// step, choose a point in the retained box and update R as needed.
///
/// ```
/// use numkit::Decimal;
/// use numkit::real::{Bounds, krawczyk::{certify, Outcome}};
///
/// // F(x, y) = (y − 1, x − 2). R exchanges the two coordinates.
/// let span = Bounds::new(Decimal::ZERO, Decimal::from(3))?;
/// let zero = Bounds::singleton(Decimal::ZERO)?;
/// let one = Bounds::singleton(Decimal::ONE)?;
/// let report = certify(
///     &[span.clone(), span],
///     &[Decimal::ZERO, Decimal::ZERO],
///     &[[Decimal::ZERO, Decimal::ONE], [Decimal::ONE, Decimal::ZERO]],
///     16,
///     |_, _| Ok([Bounds::singleton(-Decimal::ONE)?, Bounds::singleton(Decimal::from(-2))?]),
///     |_, _| Ok([[zero.clone(), one.clone()], [one, zero]]),
/// )?;
/// assert_eq!(report.defect_bound, Decimal::ZERO);
/// assert!(matches!(report.outcome, Outcome::Certified(_)));
/// # Ok::<(), numkit::real::RealError>(())
/// ```
///
/// # Errors
///
/// Returns [`RealError::Limit`] for dimensions outside 1 through
/// [`MAX_DIMENSION`], precisions outside 1 through [`MAX_PRECISION`], or
/// workspace allocation failure. Limits are checked before reserving the
/// Jacobian or invoking either callback. Rejects nonfinite points or
/// matrices and points outside the box. Propagates errors from callbacks
/// and outward arithmetic, including intermediate overflow.
pub fn certify<const N: usize>(
    domain: &[Bounds; N],
    point: &[Decimal; N],
    preconditioner: &[[Decimal; N]; N],
    precision: usize,
    function: impl FnOnce(&[Decimal; N], Context) -> Result<[Bounds; N], RealError>,
    jacobian: impl FnOnce(&[Bounds; N], Context) -> Result<[[Bounds; N]; N], RealError>,
) -> Result<Report<N>, RealError> {
    if !(1..=MAX_DIMENSION).contains(&N)
        || !(1..=MAX_PRECISION).contains(&precision)
        || !crate::coeff::fits(precision as u64)
    {
        return Err(RealError::Limit);
    }
    let mut function = Some(function);
    let mut jacobian = Some(jacobian);
    let report = certify_slices(
        N,
        domain,
        point,
        preconditioner.as_flattened(),
        precision,
        &mut |m, cx| {
            let callback = function.take().ok_or(RealError::Domain)?;
            let values = callback(try_as_array(m)?, cx)?;
            let mut vec = try_vec(N)?;
            vec.extend(values);
            Ok(vec)
        },
        &mut |x, cx| {
            let callback = jacobian.take().ok_or(RealError::Domain)?;
            let cells = checked_square_elements::<Bounds>(N, isize::MAX as usize)?;
            let jac = callback(try_as_array(x)?, cx)?;
            let mut flat = try_vec(cells)?;
            for row in jac {
                flat.extend(row);
            }
            Ok(flat)
        },
    )?;
    let outcome = match report.outcome {
        RawOutcome::Certified(box_bounds) => Outcome::Certified(try_into_array(box_bounds)?),
        RawOutcome::Excluded => Outcome::Excluded,
        RawOutcome::Unresolved(box_bounds) => Outcome::Unresolved(try_into_array(box_bounds)?),
    };
    Ok(Report {
        outcome,
        defect_bound: report.defect_bound,
        image_in_box: report.image_in_box,
    })
}

/// Callback returning dynamic residual enclosures.
type FunctionCallback<'a> =
    &'a mut dyn FnMut(&[Decimal], Context) -> Result<Vec<Bounds>, RealError>;

/// Callback returning flat row-major Jacobian enclosures.
type JacobianCallback<'a> = &'a mut dyn FnMut(&[Bounds], Context) -> Result<Vec<Bounds>, RealError>;

/// Validate slice inputs and run one Krawczyk certification step on heap storage.
fn certify_slices(
    dimension: usize,
    domain: &[Bounds],
    point: &[Decimal],
    preconditioner: &[Decimal],
    precision: usize,
    function: FunctionCallback<'_>,
    jacobian: JacobianCallback<'_>,
) -> Result<RawReport, RealError> {
    if !(1..=MAX_DIMENSION).contains(&dimension)
        || !(1..=MAX_PRECISION).contains(&precision)
        || !crate::coeff::fits(precision as u64)
    {
        return Err(RealError::Limit);
    }
    let cells = checked_square_elements::<Bounds>(dimension, isize::MAX as usize)?;
    if domain.len() != dimension || point.len() != dimension || preconditioner.len() != cells {
        return Err(RealError::Domain);
    }
    if point
        .iter()
        .chain(preconditioner.iter())
        .any(|x| !x.is_finite())
    {
        return Err(ConversionError::NonFinite.into());
    }
    let context = Context::new(precision).map_err(|_| RealError::Limit)?;
    bounded_slices(
        dimension,
        cells,
        domain,
        point,
        preconditioner,
        context,
        function,
        jacobian,
    )
}

/// Run the certificate on dynamic heap storage after checking dimensions.
#[allow(clippy::too_many_arguments)]
#[inline(never)]
fn bounded_slices(
    dimension: usize,
    cells: usize,
    domain: &[Bounds],
    point: &[Decimal],
    preconditioner: &[Decimal],
    context: Context,
    function: FunctionCallback<'_>,
    jacobian: JacobianCallback<'_>,
) -> Result<RawReport, RealError> {
    let mut cx = context;
    let zero = Bounds::singleton(Decimal::ZERO)?;
    let one = Bounds::singleton(Decimal::ONE)?;
    let mut offsets = try_vec_filled(&zero, dimension)?;
    for ((x, m), offset) in domain.iter().zip(point).zip(&mut offsets) {
        let (lo, hi) = x.as_bounds();
        if m < lo || m > hi {
            return Err(ConversionError::Invalid.into());
        }
        *offset = x.sub_with(&Bounds::singleton(m.clone())?, &mut cx)?;
    }

    let values = function(point, context)?;
    if values.len() != dimension {
        return Err(RealError::Domain);
    }
    let jac = jacobian(domain, context)?;
    if jac.len() != cells {
        return Err(RealError::Domain);
    }
    let mut retained = try_vec_from_slice(domain)?;
    let mut defect = try_vec_filled(&zero, dimension)?;
    let mut defect_bound = Decimal::ZERO;
    let mut image_in_box = true;
    let mut excluded = false;
    for (i, ((row, m), x)) in preconditioner
        .chunks_exact(dimension)
        .zip(point)
        .zip(&mut retained)
        .enumerate()
    {
        let mut image = Bounds::singleton(m.clone())?;
        defect.fill(zero.clone());
        if let Some(diag) = defect.get_mut(i) {
            *diag = one.clone();
        }

        // Row i of m − R F(m) and I − R F′(X). Keep R exact and use
        // the same matrix in the correction, the image and the norm test.
        for ((weight, value), derivatives) in
            row.iter().zip(&values).zip(jac.chunks_exact(dimension))
        {
            if weight.is_zero() {
                continue;
            }
            let minus = Bounds::singleton(-weight)?;
            image = minus.mul_add_with(value, &image, &mut cx)?;
            for (entry, derivative) in defect.iter_mut().zip(derivatives) {
                *entry = minus.mul_add_with(derivative, entry, &mut cx)?;
            }
        }
        let mut sum = zero.clone();
        for (entry, offset) in defect.iter().zip(&offsets) {
            image = entry.mul_add_with(offset, &image, &mut cx)?;
            let (lo, hi) = entry.as_bounds();
            let magnitude = if lo.total_cmp_abs(hi).is_gt() {
                lo.abs()
            } else {
                hi.abs()
            };
            sum = sum.add_with(&Bounds::singleton(magnitude)?, &mut cx)?;
        }
        let upper = sum.into_bounds().1;
        if upper > defect_bound {
            defect_bound = upper;
        }

        // Inclusion is a test on the original image, before intersection.
        image_in_box &= x.encloses(image.clone());
        if let Some(intersection) = image.intersection(x.clone()) {
            *x = intersection;
        } else {
            excluded = true;
        }
    }
    let outcome = if excluded {
        RawOutcome::Excluded
    } else if image_in_box && defect_bound < Decimal::ONE {
        RawOutcome::Certified(retained)
    } else {
        RawOutcome::Unresolved(retained)
    };
    Ok(RawReport {
        outcome,
        defect_bound,
        image_in_box,
    })
}

#[cfg(test)]
mod tests {
    #[cfg(target_pointer_width = "64")]
    use super::MAX_DIMENSION;
    use super::{
        Bounds, Decimal, RealError, certify_slices, checked_square_elements, max_square_dimension,
    };
    use crate::real::workspace::{max_elements, try_vec};

    #[test]
    fn dimension_matrix_overflow_and_allocation_guards() -> Result<(), RealError> {
        let zero = Bounds::singleton(Decimal::ZERO)?;
        assert_eq!(
            certify_slices(
                0,
                &[],
                &[],
                &[],
                8,
                &mut |_, _| Err(RealError::Domain),
                &mut |_, _| Err(RealError::Domain),
            )
            .err(),
            Some(RealError::Limit)
        );
        assert_eq!(
            certify_slices(
                2,
                &[zero.clone(), zero.clone()],
                &[Decimal::ZERO, Decimal::ZERO],
                &[Decimal::ZERO, Decimal::ZERO],
                8,
                &mut |_, _| Err(RealError::Unresolved),
                &mut |_, _| Err(RealError::Unresolved),
            )
            .err(),
            Some(RealError::Domain)
        );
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
            try_vec::<Bounds>(max_elements::<Bounds>(isize::MAX as usize).saturating_add(1)).err(),
            Some(RealError::Limit)
        );
        assert_eq!(try_vec::<Bounds>(usize::MAX).err(), Some(RealError::Limit));
        #[cfg(target_pointer_width = "64")]
        assert_eq!(
            try_vec::<Bounds>(MAX_DIMENSION * MAX_DIMENSION).err(),
            Some(RealError::Limit)
        );
        Ok(())
    }
}

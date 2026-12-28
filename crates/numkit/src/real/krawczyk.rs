//! One-step Krawczyk certificates for small square nonlinear systems.
//!
//! Supply a candidate point, a numerical preconditioner and outward
//! evaluations of the residual and Jacobian. The certificate checks a
//! contraction on the original closed box. It can succeed even at a
//! boundary root or when an individual diagonal derivative includes zero.

use crate::{
    Context, ConversionError, Decimal,
    real::{Bounds, RealError},
};

/// Maximum number of coordinates in the box.
pub const MAX_DIMENSION: usize = 8;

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
/// Returns [`RealError::Limit`] for dimensions outside 1 through 8 or
/// precisions outside 1 through 4096 significant digits. These limits
/// are checked before reserving the Jacobian or invoking either callback.
/// Rejects nonfinite points or matrices and points outside the box.
/// Propagates errors from callbacks and outward arithmetic, including
/// intermediate overflow.
pub fn certify<const N: usize>(
    domain: &[Bounds; N],
    point: &[Decimal; N],
    preconditioner: &[[Decimal; N]; N],
    precision: usize,
    function: impl FnOnce(&[Decimal; N], Context) -> Result<[Bounds; N], RealError>,
    jacobian: impl FnOnce(&[Bounds; N], Context) -> Result<[[Bounds; N]; N], RealError>,
) -> Result<Report<N>, RealError> {
    if !(1..=MAX_DIMENSION).contains(&N) || !(1..=4096).contains(&precision) {
        return Err(RealError::Limit);
    }
    if point
        .iter()
        .chain(preconditioner.iter().flatten())
        .any(|x| !x.is_finite())
    {
        return Err(ConversionError::NonFinite.into());
    }
    let context = Context::new(precision).map_err(|_| RealError::Limit)?;
    certify_bounded(domain, point, preconditioner, context, function, jacobian)
}

/// Run the certificate after the caller has checked the dimension.
/// Reserve the quadratic callback result only in the checked path. A guard
/// inside this function would run after its stack frame was allocated.
#[inline(never)]
fn certify_bounded<const N: usize>(
    domain: &[Bounds; N],
    point: &[Decimal; N],
    preconditioner: &[[Decimal; N]; N],
    context: Context,
    function: impl FnOnce(&[Decimal; N], Context) -> Result<[Bounds; N], RealError>,
    jacobian: impl FnOnce(&[Bounds; N], Context) -> Result<[[Bounds; N]; N], RealError>,
) -> Result<Report<N>, RealError> {
    let mut cx = context;
    let zero = Bounds::singleton(Decimal::ZERO)?;
    let one = Bounds::singleton(Decimal::ONE)?;
    let mut offsets: [Bounds; N] = core::array::from_fn(|_| zero.clone());
    for ((x, m), offset) in domain.iter().zip(point).zip(&mut offsets) {
        let (lo, hi) = x.as_bounds();
        if m < lo || m > hi {
            return Err(ConversionError::Invalid.into());
        }
        *offset = x.sub_with(&Bounds::singleton(m.clone())?, &mut cx)?;
    }

    let values = function(point, context)?;
    let jac = jacobian(domain, context)?;
    let mut retained = domain.clone();
    let mut defect_bound = Decimal::ZERO;
    let mut image_in_box = true;
    let mut excluded = false;
    for (i, ((row, m), x)) in preconditioner
        .iter()
        .zip(point)
        .zip(&mut retained)
        .enumerate()
    {
        let mut image = Bounds::singleton(m.clone())?;
        let mut defect: [Bounds; N] =
            core::array::from_fn(|j| if i == j { one.clone() } else { zero.clone() });

        // Row i of m − R F(m) and I − R F′(X). Keep R exact and use
        // the same matrix in the correction, the image and the norm test.
        for ((weight, value), derivatives) in row.iter().zip(&values).zip(&jac) {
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
        Outcome::Excluded
    } else if image_in_box && defect_bound < Decimal::ONE {
        Outcome::Certified(retained)
    } else {
        Outcome::Unresolved(retained)
    };
    Ok(Report {
        outcome,
        defect_bound,
        image_in_box,
    })
}

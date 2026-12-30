//! Reusable Gauss–Legendre quadrature on finite decimal intervals.

use alloc::vec::Vec;
use core::fmt;

#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, Global};
use crate::{Context, ConversionError, Decimal, DecimalDot, Small, Status};

/// Guard digits for recurrence, mapping and callback arithmetic.
const GUARD: usize = 24;

/// Failure to construct or apply a [`GaussLegendre`] rule.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum GaussLegendreError {
    /// Zero order or precision, or insufficient room for guard digits.
    InvalidParameters,
    /// Newton iteration or a node and weight consistency check failed.
    NoConvergence,
    /// Mapped nodes could not be separated inside the interval.
    Resolution,
    /// A nonfinite input, arithmetic limit or callback failure.
    Arithmetic(ConversionError),
}

impl From<ConversionError> for GaussLegendreError {
    fn from(error: ConversionError) -> Self {
        Self::Arithmetic(error)
    }
}

impl fmt::Display for GaussLegendreError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidParameters => f.write_str("invalid Gauss–Legendre rule parameters"),
            Self::NoConvergence => f.write_str("Gauss–Legendre node generation failed"),
            Self::Resolution => f.write_str("insufficient resolution for Gauss–Legendre nodes"),
            Self::Arithmetic(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for GaussLegendreError {}

/// Local result for both construction and evaluation.
type Result<T> = core::result::Result<T, GaussLegendreError>;

/// Construct a fresh half-even context.
fn context(precision: usize) -> Result<Context> {
    Context::new(precision).map_err(|_| GaussLegendreError::InvalidParameters)
}

/// Reject arithmetic failures including finite underflows.
fn check(cx: &Context) -> Result<()> {
    if cx.status().intersects(
        Status::INVALID_OPERATION
            | Status::DIVISION_BY_ZERO
            | Status::OVERFLOW
            | Status::UNDERFLOW
            | Status::INSUFFICIENT_STORAGE,
    ) {
        return Err(ConversionError::Range.into());
    }
    Ok(())
}

/// Evaluate Pₙ and P′ₙ using adjacent Legendre polynomials. Return
/// 1 − x² as well, since the weight depends on this same factor.
fn legendre(cx: &mut Context, n: u32, x: &Decimal) -> Result<(Decimal, Decimal, Decimal)> {
    let (mut previous, mut value) = (Decimal::ONE, x.clone());
    for k in 2..=n {
        let factor = cx.mul(&Decimal::from(2 * u64::from(k) - 1), x);
        let top = cx.mul_sub_mul(&factor, &value, &Decimal::from(k - 1), &previous);
        previous = value;
        value = cx.div(&top, &Decimal::from(k));
        check(cx)?;
    }
    let factor = cx.fma(&-x, x, &Decimal::ONE);
    let difference = cx.fma(&-x, &value, &previous);
    let derivative = cx.mul_div(&Decimal::from(n), &difference, &factor);
    check(cx)?;
    if derivative.is_zero() {
        return Err(GaussLegendreError::NoConvergence);
    }
    Ok((value, derivative, factor))
}

/// Cosine estimate of the k-th positive root in descending order.
/// Widen before scaling either index. Even at u32::MAX the first seed
/// is about 1.5e-19 below one, distinguishable at 20 digits.
fn seed(n: u32, k: u32) -> Result<Decimal> {
    let mut cx = context(20)?;
    let angle = cx.div(
        &Decimal::from(4 * u64::from(k) - 1),
        &Decimal::from(4 * u64::from(n) + 2),
    );
    let x = cx.cos_pi(&angle);
    check(&cx)?;
    Ok(x)
}

/// Newton refinement of the k-th positive root in descending order.
fn positive_root(
    cx: &mut Context,
    n: u32,
    k: u32,
    tolerance: &Decimal,
    limit: u32,
) -> Result<Decimal> {
    let mut x = seed(n, k)?;
    for _ in 0..limit {
        let (value, derivative, _) = legendre(cx, n, &x)?;
        let step = cx.div(&value, &derivative);
        let next = cx.sub(&x, &step);
        check(cx)?;
        if !(Decimal::ZERO < next && next < Decimal::ONE) {
            break;
        }
        if step.abs() <= *tolerance {
            return Ok(next);
        }
        if x == next {
            break;
        }
        x = next;
    }
    Err(GaussLegendreError::NoConvergence)
}

/// Recheck the correction at the accepted node and compute its weight.
fn weight(cx: &mut Context, n: u32, x: &Decimal, tolerance: &Decimal) -> Result<Decimal> {
    let (value, derivative, factor) = legendre(cx, n, x)?;
    let correction = cx.div(&value, &derivative);
    let square = cx.mul(&derivative, &derivative);
    let divisor = cx.mul(&factor, &square);
    let weight = cx.div(&Decimal::from(2), &divisor);
    check(cx)?;
    if correction.abs() > *tolerance || weight <= Decimal::ZERO {
        return Err(GaussLegendreError::NoConvergence);
    }
    Ok(weight)
}

/// A reusable fixed-order rule for smooth integrands on finite intervals.
///
/// An ideal n-point rule integrates polynomials through degree 2n − 1
/// exactly. This implementation uses approximate decimal nodes, weights
/// and samples. Its result is an estimate without an error certificate.
///
/// ```
/// use numkit::{Decimal, GaussLegendre};
/// let rule = GaussLegendre::new(8, 32)?;
/// let cube = |cx: &mut numkit::Context, x: &Decimal| Ok(cx.powi(x, 3));
/// let area = rule.integrate(&Decimal::ZERO, &Decimal::from(2), cube)?;
/// assert_eq!(area, Decimal::from(4));
/// # Ok::<(), numkit::GaussLegendreError>(())
/// ```
#[derive(Clone, Debug)]
#[must_use]
pub struct GaussLegendre<#[cfg(has_allocator_api)] A: Allocator = Global> {
    /// Reference abscissas in increasing order and their weights.
    #[cfg(not(has_allocator_api))]
    nodes: Vec<(Decimal, Decimal)>,
    /// Storage allocated by the caller.
    #[cfg(has_allocator_api)]
    nodes: Vec<(Decimal, Decimal), A>,
    /// Final precision in significant decimal digits.
    precision: usize,
}

impl<#[cfg(has_allocator_api)] A: Allocator, #[cfg(has_allocator_api)] B: Allocator>
    PartialEq<allocated!(B, GaussLegendre)> for allocated!(A, GaussLegendre)
{
    fn eq(&self, other: &allocated!(B, GaussLegendre)) -> bool {
        self.precision == other.precision && self.nodes == other.nodes
    }
}

impl GaussLegendre {
    /// Generate the rule on [−1, 1], allowing 32 Newton updates per positive root.
    ///
    /// # Errors
    ///
    /// Requires positive order and precision, with room for 24 guard digits
    /// in [`Context::MAX_PRECISION`]. Propagates storage, arithmetic and
    /// convergence failures. Construction takes quadratic work in the order
    /// at a fixed iteration budget and stores one pair per node.
    pub fn new(order: u32, precision: usize) -> Result<Self> {
        Self::with_iteration_limit(order, precision, 32)
    }

    /// Generate nodes with a caller-selected per-root Newton budget.
    /// An odd rule uses zero directly for its middle node. Negative roots
    /// and their weights are obtained by symmetry.
    ///
    /// # Errors
    ///
    /// Rejects out-of-range arguments as in [`Self::new`]. Returns
    /// [`GaussLegendreError::NoConvergence`] on budget exhaustion, large
    /// residual corrections, unordered nodes or inconsistent weights.
    /// Propagates arithmetic failures.
    pub fn with_iteration_limit(order: u32, precision: usize, limit: u32) -> Result<Self> {
        Self::build(
            order,
            precision,
            limit,
            #[cfg(has_allocator_api)]
            Global,
        )
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, GaussLegendre) {
    /// Use `allocator` for nodes and mapped samples (Rust 1.100+).
    ///
    /// # Errors
    ///
    /// The same parameter checks and numerical errors as [`GaussLegendre::new`] apply.
    #[cfg(has_allocator_api)]
    pub fn new_in(order: u32, precision: usize, allocator: A) -> Result<Self> {
        Self::build(order, precision, 32, allocator)
    }

    /// Use a custom allocator and limit the iterations per root (Rust 1.100+).
    ///
    /// # Errors
    ///
    /// See [`GaussLegendre::with_iteration_limit`].
    #[cfg(has_allocator_api)]
    pub fn with_iteration_limit_in(
        order: u32,
        precision: usize,
        limit: u32,
        allocator: A,
    ) -> Result<Self> {
        Self::build(order, precision, limit, allocator)
    }

    /// Construct the rule in the selected storage.
    fn build(
        order: u32,
        precision: usize,
        limit: u32,
        #[cfg(has_allocator_api)] allocator: A,
    ) -> Result<Self> {
        if order == 0 || precision == 0 || precision > Context::MAX_PRECISION - GUARD {
            return Err(GaussLegendreError::InvalidParameters);
        }
        if order > 1 && limit == 0 {
            return Err(GaussLegendreError::NoConvergence);
        }
        // Context::MAX_PRECISION also keeps both tolerance exponents in i64.
        let mut work = context(precision + GUARD)?;
        let tolerance = Decimal::raw(false, Small(1), -(precision as i64) - 12);
        let mut nodes = vec_in!(0, allocator);
        nodes
            .try_reserve_exact(usize::try_from(order).map_err(|_| ConversionError::Range)?)
            .map_err(|_| ConversionError::Range)?;
        let mut previous = Decimal::ONE;
        for k in 1..=order / 2 {
            let x = positive_root(&mut work, order, k, &tolerance, limit)?;
            if x >= previous {
                return Err(GaussLegendreError::NoConvergence);
            }
            let w = weight(&mut work, order, &x, &tolerance)?;
            nodes.push((-&x, w));
            previous = x;
        }
        let left = nodes.len();
        if !order.is_multiple_of(2) {
            nodes.push((
                Decimal::ZERO,
                weight(&mut work, order, &Decimal::ZERO, &tolerance)?,
            ));
        }
        for i in (0..left).rev() {
            let (x, w) = nodes.get(i).ok_or(GaussLegendreError::NoConvergence)?;
            nodes.push((-x, w.clone()));
        }
        let mut total = Decimal::ZERO;
        for (_, w) in &nodes {
            total = work.add(&total, w);
        }
        let discrepancy = work.sub(&total, &Decimal::from(2));
        check(&work)?;
        if discrepancy.abs() > Decimal::raw(false, Small(1), -(precision as i64) - 6) {
            return Err(GaussLegendreError::NoConvergence);
        }
        Ok(Self { nodes, precision })
    }

    /// Number of nodes and of callbacks on a successful nonempty interval.
    pub const fn order(&self) -> usize {
        self.nodes.len()
    }

    /// Requested significant digits in each integral estimate.
    pub const fn precision(&self) -> usize {
        self.precision
    }

    /// Approximate (node, weight) pairs on [−1, 1] in increasing node order.
    /// Both numbers can carry extra digits for subsequent calculations.
    pub fn nodes_weights(&self) -> &[(Decimal, Decimal)] {
        &self.nodes
    }

    /// Map and check all coordinates and positive weights before sampling.
    fn map(&self, lo: &Decimal, hi: &Decimal) -> Result<allocated!(A, Vec, (Decimal, Decimal))> {
        let mut work = context(self.precision + GUARD)?;
        // Scale before combining endpoints. The full span can overflow
        // even when the half-width and every mapped weight fit.
        let scale = Decimal::new(5, 1);
        let half = work.mul_sub_mul(hi, &scale, lo, &scale);
        check(&work)?;
        if half <= Decimal::ZERO {
            return Err(GaussLegendreError::Resolution);
        }
        // Reserve coordinate digits to preserve a short interval at a
        // large offset. The callback can subtract its origin directly.
        let extra = [lo, hi]
            .into_iter()
            .filter(|x| !x.is_zero())
            .map(|x| x.adjusted() - half.adjusted())
            .max()
            .unwrap_or(0)
            .max(0);
        let mut coord = usize::try_from(extra)
            .ok()
            .and_then(|digits| work.precision().checked_add(digits))
            .and_then(|digits| Context::new(digits).ok())
            .ok_or(GaussLegendreError::Resolution)?;
        let midpoint = coord.mul_add_mul(hi, &scale, lo, &scale);
        check(&coord)?;
        let mut samples: allocated!(A, Vec, (Decimal, Decimal)) =
            vec_in!(0, self.nodes.allocator().clone());
        samples
            .try_reserve_exact(self.order())
            .map_err(|_| ConversionError::Range)?;
        for (offset, w) in &self.nodes {
            let x = coord.fma(&half, offset, &midpoint);
            let weight = work.mul(&half, w);
            check(&coord)?;
            check(&work)?;
            let previous = samples.last().map_or(lo, |(x, _)| x);
            if !(previous < &x && &x < hi && weight > Decimal::ZERO) {
                return Err(GaussLegendreError::Resolution);
            }
            samples.push((x, weight));
        }
        Ok(samples)
    }

    /// Estimate the integral on a finite interval. Equal limits give zero
    /// without sampling. Reversal negates the result. Nodes are visited in
    /// increasing order strictly inside the two limits.
    ///
    /// Each callback gets a fresh nearest-even context with 24 guard digits
    /// beyond [`Self::precision`]. Coordinates can carry extra digits for
    /// short translated intervals. The scaled weights are rounded at working
    /// precision. [`DecimalDot`] sums their products with the finite callback
    /// values exactly before one final half-even rounding.
    ///
    /// # Errors
    ///
    /// Rejects nonfinite inputs or samples, arithmetic range or storage
    /// failures and callback errors. A callback that leaves overflow,
    /// underflow, division by zero or invalid arithmetic flagged also fails.
    /// Returns [`GaussLegendreError::Resolution`] if distinct interior
    /// coordinates exceed [`Context::MAX_PRECISION`] or cannot be formed.
    pub fn integrate(
        &self,
        lower: &Decimal,
        upper: &Decimal,
        mut f: impl FnMut(&mut Context, &Decimal) -> core::result::Result<Decimal, ConversionError>,
    ) -> Result<Decimal> {
        if !lower.is_finite() || !upper.is_finite() {
            return Err(ConversionError::NonFinite.into());
        }
        if lower == upper {
            return Ok(Decimal::ZERO);
        }
        let reverse = lower > upper;
        let (lo, hi) = if reverse {
            (upper, lower)
        } else {
            (lower, upper)
        };
        let mut dot = DecimalDot::new();
        for (x, w) in self.map(lo, hi)? {
            let mut cx = context(self.precision + GUARD)?;
            let y = f(&mut cx, &x)?;
            if !y.is_finite() {
                return Err(ConversionError::NonFinite.into());
            }
            check(&cx)?;
            dot.add_product(&w, &y)?;
        }
        let mut output = context(self.precision)?;
        let answer = dot.finish_round(&mut output);
        check(&output)?;
        Ok(if reverse { -answer } else { answer })
    }
}

#[test]
fn seeds_at_maximum_order() -> Result<()> {
    let n = u32::MAX;
    let first = seed(n, 1)?;
    let last = seed(n, n / 2)?;
    assert!(first < Decimal::ONE && first > seed(n, 2)?);
    assert!(last > Decimal::ZERO && last < seed(n, n / 2 - 1)?);
    Ok(())
}

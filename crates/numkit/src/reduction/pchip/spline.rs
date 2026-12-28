//! Exact Hermite cubics with global curvature constraints or local Akima slopes.

use alloc::vec::Vec;

use super::{ConversionError, Rational as Q, Secant, evaluate};
#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, Global};

/// An interpolating cubic spline on a strictly increasing rational grid.
///
/// Natural and clamped splines have continuous first and second derivatives.
/// Akima slopes provide local control and a continuous first derivative.
/// Each can overshoot the sampled values. Use [`crate::PchipTable`] when a
/// monotone segment between each pair of samples is required.
///
/// Construction stores one derivative per knot and takes O(n) rational
/// operations. Each evaluation finds its segment by binary search. The
/// sizes of exact rational coefficients depend on the inputs.
///
/// ```
/// use numkit::{CubicSpline, Rational as Q};
/// let points = [(0,0),(1,1),(2,0)].map(|(x,y)| (Q::from_integer(x),Q::from_integer(y)));
/// let curve=CubicSpline::natural(&points)?;
/// assert_eq!(curve.at(&Q::new(1,2)?)?,Q::new(11,16)?);
/// assert_eq!(curve.at_with_derivative(&Q::ONE)?,(Q::ONE,Q::ZERO));
/// # Ok::<(),numkit::ConversionError>(())
/// ```
#[derive(Clone, Debug)]
pub struct CubicSpline<'a, #[cfg(has_allocator_api)] A: Allocator = Global> {
    /// Original samples in ascending order.
    points: &'a [(Q, Q)],
    /// Derivatives in sample order.
    #[cfg(not(has_allocator_api))]
    slopes: Vec<Q>,
    /// Storage allocated by the caller.
    #[cfg(has_allocator_api)]
    slopes: Vec<Q, A>,
}

/// One row of a strictly diagonally dominant tridiagonal system.
struct Row {
    /// Coefficient of the previous slope, zero for the first row.
    left: Q,
    /// Coefficient of the current slope.
    diagonal: Q,
    /// Coefficient of the next slope, zero for the final row.
    right: Q,
    /// Right-hand side.
    value: Q,
}

impl Row {
    /// Zero curvature at the endpoint gives 2m + m_neighbor = 3δ.
    /// A given slope instead gives the unit row.
    fn end(delta: &Q, slope: Option<&Q>, first: bool) -> Self {
        if let Some(slope) = slope {
            return Self {
                left: Q::ZERO,
                diagonal: Q::ONE,
                right: Q::ZERO,
                value: slope.clone(),
            };
        }
        Self {
            left: if first { Q::ZERO } else { Q::ONE },
            diagonal: Q::from_integer(2),
            right: if first { Q::ONE } else { Q::ZERO },
            value: Q::from_integer(3) * delta,
        }
    }

    /// Match the second derivatives on the adjacent Hermite cubics.
    /// Each secant slope is weighted by the opposite interval width.
    fn interior(l: &Secant, r: &Secant) -> Self {
        Self {
            left: r.width.clone(),
            diagonal: Q::from_integer(2) * (&l.width + &r.width),
            right: l.width.clone(),
            value: Q::from_integer(3) * (&r.width * &l.slope + &l.width * &r.slope),
        }
    }
}

/// Thomas elimination. Positive widths and strict row dominance guarantee
/// positive pivots. Store normalized superdiagonal and ordinate pairs.
fn solve<#[cfg(has_allocator_api)] A: Allocator + Clone>(
    rows: impl Iterator<Item = Row>,
    #[cfg(has_allocator_api)] allocator: A,
) -> Result<allocated!(A, Vec, Q), ConversionError> {
    let mut reduced: allocated!(A, Vec, (Q, Q)) = vec_in!(rows.size_hint().0, allocator.clone());
    for Row {
        left,
        mut diagonal,
        right,
        mut value,
    } in rows
    {
        if let Some((c, y)) = reduced.last() {
            diagonal -= &left * c;
            value -= left * y;
        }
        reduced.push((right.checked_div(&diagonal)?, value.checked_div(&diagonal)?));
    }
    let mut slopes = vec_in!(reduced.len(), allocator);
    let mut m = Q::ZERO;
    for (c, y) in reduced.into_iter().rev() {
        m = y - c * m;
        slopes.push(m.clone());
    }
    slopes.reverse();
    Ok(slopes)
}

/// Require at least one interval and reject repeated or reversed knots.
fn secants<#[cfg(has_allocator_api)] A: Allocator>(
    points: &[(Q, Q)],
    #[cfg(has_allocator_api)] allocator: A,
) -> Result<allocated!(A, Vec, Secant), ConversionError> {
    if points.len() < 2 {
        return Err(ConversionError::Invalid);
    }
    let mut out = vec_in!(points.len() - 1, allocator);
    for (l, r) in points.iter().zip(points.iter().skip(1)) {
        out.push(Secant::new(l, r)?);
    }
    Ok(out)
}

impl<'a> CubicSpline<'a> {
    /// Interpolate with zero curvature at each endpoint.
    ///
    /// # Errors
    ///
    /// Requires two or more points with strictly increasing abscissas.
    pub fn natural(points: &'a [(Q, Q)]) -> Result<Self, ConversionError> {
        Self::global(
            points,
            None,
            #[cfg(has_allocator_api)]
            Global,
        )
    }

    /// Interpolate with prescribed first derivatives at the left and right ends.
    ///
    /// # Errors
    ///
    /// Requires two or more points with strictly increasing abscissas.
    pub fn clamped(points: &'a [(Q, Q)], left: &Q, right: &Q) -> Result<Self, ConversionError> {
        Self::global(
            points,
            Some((left, right)),
            #[cfg(has_allocator_api)]
            Global,
        )
    }

    /// Compute local Akima slopes. Extrapolate two secants linearly at
    /// each end. When both slope-change weights vanish, use the arithmetic
    /// mean of the two neighboring secants. Two points give a straight line.
    ///
    /// # Errors
    ///
    /// Requires two or more points with strictly increasing abscissas.
    pub fn akima(points: &'a [(Q, Q)]) -> Result<Self, ConversionError> {
        Self::local(
            points,
            #[cfg(has_allocator_api)]
            Global,
        )
    }
}

impl<'a, #[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, CubicSpline, 'a) {
    /// Build a natural spline using `allocator` for slopes and work arrays (Rust 1.100+).
    ///
    /// # Errors
    /// Requires two or more points with strictly increasing abscissas.
    #[cfg(has_allocator_api)]
    pub fn natural_in(points: &'a [(Q, Q)], allocator: A) -> Result<Self, ConversionError> {
        Self::global(points, None, allocator)
    }

    /// Build a clamped spline using `allocator` for slopes and work arrays (Rust 1.100+).
    ///
    /// # Errors
    /// Requires two or more points with strictly increasing abscissas.
    #[cfg(has_allocator_api)]
    pub fn clamped_in(
        points: &'a [(Q, Q)],
        left: &Q,
        right: &Q,
        allocator: A,
    ) -> Result<Self, ConversionError> {
        Self::global(points, Some((left, right)), allocator)
    }

    /// Build an Akima spline using `allocator` for slopes and work arrays (Rust 1.100+).
    ///
    /// # Errors
    /// Requires two or more points with strictly increasing abscissas.
    #[cfg(has_allocator_api)]
    pub fn akima_in(points: &'a [(Q, Q)], allocator: A) -> Result<Self, ConversionError> {
        Self::local(points, allocator)
    }

    /// Assemble endpoint and matching equations in knot order.
    fn global(
        points: &'a [(Q, Q)],
        ends: Option<(&Q, &Q)>,
        #[cfg(has_allocator_api)] allocator: A,
    ) -> Result<Self, ConversionError> {
        let s = secants(
            points,
            #[cfg(has_allocator_api)]
            allocator.clone(),
        )?;
        let first = s.first().ok_or(ConversionError::Invalid)?;
        let last = s.last().ok_or(ConversionError::Invalid)?;
        let left = Row::end(&first.slope, ends.map(|x| x.0), true);
        let right = Row::end(&last.slope, ends.map(|x| x.1), false);
        let interior = s
            .iter()
            .zip(s.iter().skip(1))
            .map(|(a, b)| Row::interior(a, b));
        let slopes = solve(
            core::iter::once(left)
                .chain(interior)
                .chain(core::iter::once(right)),
            #[cfg(has_allocator_api)]
            allocator,
        )?;
        Ok(Self { points, slopes })
    }

    /// Build the local interpolant in the selected storage.
    fn local(
        points: &'a [(Q, Q)],
        #[cfg(has_allocator_api)] allocator: A,
    ) -> Result<Self, ConversionError> {
        let s = secants(
            points,
            #[cfg(has_allocator_api)]
            allocator.clone(),
        )?;
        let ([a, b, ..], [.., c, d]) = (s.as_slice(), s.as_slice()) else {
            return Self::global(
                points,
                None,
                #[cfg(has_allocator_api)]
                allocator,
            );
        };
        let extrapolate = |x: &Q, y: &Q| x + x - y;
        let l = extrapolate(&a.slope, &b.slope);
        let r = extrapolate(&d.slope, &c.slope);
        let mut padded = vec_in!(s.len() + 4, allocator.clone());
        padded.extend([extrapolate(&l, &a.slope), l]);
        padded.extend(s.iter().map(|x| x.slope.clone()));
        padded.push(r.clone());
        padded.push(extrapolate(&r, &d.slope));
        let mut slopes = vec_in!(points.len(), allocator);
        let abs = |x: Q| if x < Q::ZERO { -x } else { x };
        for [a, b, c, d] in padded.array_windows::<4>() {
            let u = abs(d - c);
            let v = abs(b - a);
            let total = &u + &v;
            let m = if total == Q::ZERO {
                (b + c) / Q::from_integer(2)
            } else {
                (u * b + v * c) / total
            };
            slopes.push(m);
        }
        Ok(Self { points, slopes })
    }

    /// Exact first derivatives at the knots.
    pub const fn slopes(&self) -> &[Q] {
        self.slopes.as_slice()
    }

    /// Evaluate inside the closed domain.
    ///
    /// # Errors
    ///
    /// Returns `Range` outside the sample interval.
    pub fn at(&self, x: &Q) -> Result<Q, ConversionError> {
        Ok(evaluate::<false>(self.points, &self.slopes, x)?.0)
    }

    /// Return the exact value and first derivative, including at endpoints.
    ///
    /// # Errors
    ///
    /// Returns `Range` outside the sample interval.
    pub fn at_with_derivative(&self, x: &Q) -> Result<(Q, Q), ConversionError> {
        evaluate::<true>(self.points, &self.slopes, x)
    }
}

//! Exact Hermite cubics with global curvature constraints or local Akima slopes.

use alloc::{vec, vec::Vec};

use super::{ConversionError, Rational as Q, Secant, evaluate};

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
pub struct CubicSpline<'a> {
    /// Original samples in ascending order.
    points: &'a [(Q, Q)],
    /// Derivatives in sample order.
    slopes: Vec<Q>,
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
fn solve(rows: impl Iterator<Item = Row>) -> Result<Vec<Q>, ConversionError> {
    let mut reduced: Vec<(Q, Q)> = Vec::new();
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
    let mut slopes = Vec::with_capacity(reduced.len());
    let mut m = Q::ZERO;
    for (c, y) in reduced.into_iter().rev() {
        m = y - c * m;
        slopes.push(m.clone());
    }
    slopes.reverse();
    Ok(slopes)
}

/// Require at least one interval and reject repeated or reversed knots.
fn secants(points: &[(Q, Q)]) -> Result<Vec<Secant>, ConversionError> {
    if points.len() < 2 {
        return Err(ConversionError::Invalid);
    }
    points
        .iter()
        .zip(points.iter().skip(1))
        .map(|(l, r)| Secant::new(l, r))
        .collect()
}

impl<'a> CubicSpline<'a> {
    /// Interpolate with zero curvature at each endpoint.
    ///
    /// # Errors
    ///
    /// Requires two or more points with strictly increasing abscissas.
    pub fn natural(points: &'a [(Q, Q)]) -> Result<Self, ConversionError> {
        Self::global(points, None)
    }

    /// Interpolate with prescribed first derivatives at the left and right ends.
    ///
    /// # Errors
    ///
    /// Requires two or more points with strictly increasing abscissas.
    pub fn clamped(points: &'a [(Q, Q)], left: &Q, right: &Q) -> Result<Self, ConversionError> {
        Self::global(points, Some((left, right)))
    }

    /// Assemble endpoint and matching equations in knot order.
    fn global(points: &'a [(Q, Q)], ends: Option<(&Q, &Q)>) -> Result<Self, ConversionError> {
        let s = secants(points)?;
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
        )?;
        Ok(Self { points, slopes })
    }

    /// Compute local Akima slopes. Extrapolate two secants linearly at
    /// each end. When both slope-change weights vanish, use the arithmetic
    /// mean of the two neighboring secants. Two points give a straight line.
    ///
    /// # Errors
    ///
    /// Requires two or more points with strictly increasing abscissas.
    pub fn akima(points: &'a [(Q, Q)]) -> Result<Self, ConversionError> {
        let s = secants(points)?;
        let ([a, b, ..], [.., c, d]) = (s.as_slice(), s.as_slice()) else {
            return Self::natural(points);
        };
        let extrapolate = |x: &Q, y: &Q| x + x - y;
        let l = extrapolate(&a.slope, &b.slope);
        let r = extrapolate(&d.slope, &c.slope);
        let mut padded = vec![extrapolate(&l, &a.slope), l];
        padded.extend(s.iter().map(|x| x.slope.clone()));
        padded.push(r.clone());
        padded.push(extrapolate(&r, &d.slope));
        let mut slopes = Vec::with_capacity(points.len());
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

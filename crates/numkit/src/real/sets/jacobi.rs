//! Jacobi elliptic functions on measured arguments and parameters.

use crate::{
    Context, Decimal, Rounding,
    real::{Bounds, RealError, RealSet, SetImage},
};

/// Match the scalar Jacobi refinement budget for locating turns.
const TURN_WORK: usize = 256;

/// The three functions evaluated here.
#[derive(Clone, Copy, PartialEq)]
enum Component {
    /// Elliptic sine.
    Sn,
    /// Elliptic cosine.
    Cn,
    /// Delta amplitude.
    Dn,
}

/// Keep exact points and interval endpoints, including signed zeros.
fn project(x: &RealSet, work: Context) -> Result<Bounds, RealError> {
    match x {
        RealSet::Empty => Err(RealError::Domain),
        RealSet::Interval(i) => Ok(i.clone()),
        RealSet::Ball(b) if b.is_singleton() => Ok(Bounds::singleton(b.center().clone())?),
        RealSet::Ball(b) => {
            let lo = work
                .with_rounding(Rounding::Floor)
                .sub(b.center(), b.radius());
            let hi = work
                .with_rounding(Rounding::Ceiling)
                .add(b.center(), b.radius());
            if !lo.is_finite() || !hi.is_finite() {
                return Err(RealError::Limit);
            }
            Ok(Bounds::new(lo, hi)?)
        }
    }
}

/// Exclude failed scalar evaluations.
fn finite(y: Decimal) -> Result<Decimal, RealError> {
    if y.is_finite() {
        Ok(y)
    } else {
        Err(RealError::Limit)
    }
}

/// The positive quarter period ranges from K(m_lo) to K(m_hi).
/// The upper limit is unbounded when m_hi = 1.
struct Quarter {
    /// Lower bound on the quarter period.
    low: Decimal,
    /// Upper bound, or `None` when unbounded.
    high: Option<Decimal>,
    /// Context rounding down.
    down: Context,
    /// Context rounding up.
    up: Context,
}

impl Quarter {
    /// Bound the quarter period over a range of parameters.
    fn new(m: &Bounds, work: Context) -> Result<Self, RealError> {
        let (a, b) = m.as_bounds();
        let mut down = work.with_rounding(Rounding::Floor);
        let mut up = work.with_rounding(Rounding::Ceiling);
        let low = finite(down.elliptic_k(a))?;
        let high = if *b == Decimal::ONE {
            None
        } else {
            Some(finite(up.elliptic_k(b))?)
        };
        Ok(Self {
            low,
            high,
            down,
            up,
        })
    }

    /// Which positive indices k modulo four can satisfy a ≤ kK ≤ b?
    /// Enclose the integers in [a/K_hi, b/K_lo], including both ends.
    fn classes(&mut self, a: &Decimal, b: &Decimal) -> Result<[bool; 4], RealError> {
        let mut hits = [false; 4];
        if *b <= Decimal::ZERO {
            return Ok(hits);
        }
        let first = if *a > Decimal::ZERO
            && let Some(high) = &self.high
        {
            let lower = finite(self.down.div(a, high))?;
            if lower.is_zero() {
                Decimal::ONE
            } else {
                self.down.ceil(&lower)
            }
        } else {
            Decimal::ONE
        };
        let upper = finite(self.up.div(b, &self.low))?;
        let last = self.up.floor(&upper);
        if first > last {
            return Ok(hits);
        }
        // Reserve a digit to add up to three exactly. If units are
        // unresolved, include every class. Only convert the remainder.
        if first.adjusted() >= self.down.precision() as i64 - 1 {
            return Ok([true; 4]);
        }
        let residue = u32::try_from(&self.down.rem(&first, &Decimal::from(4)))?;
        for (k, hit) in hits.iter_mut().enumerate() {
            let offset = (k as u32 + 4 - residue) % 4;
            *hit = self.down.add(&first, &Decimal::from(offset)) <= last;
        }
        Ok(hits)
    }
}

impl Component {
    /// Evaluate at one point in the rounding direction of `cx`.
    fn scalar(self, u: &Decimal, m: &Decimal, mut cx: Context) -> Result<Decimal, RealError> {
        finite(match self {
            Self::Sn => cx.jacobi_sn(u, m),
            Self::Cn => cx.jacobi_cn(u, m),
            Self::Dn => cx.jacobi_dn(u, m),
        })
    }

    /// Enclose the value at one point.
    fn point(self, u: &Decimal, m: &Decimal, out: Context) -> Result<Bounds, RealError> {
        let lo = self.scalar(u, m, out.with_rounding(Rounding::Floor))?;
        let hi = self.scalar(u, m, out.with_rounding(Rounding::Ceiling))?;
        Ok(Bounds::new(lo, hi)?)
    }

    /// At fixed m, dn has minimum sqrt(1−m) at odd multiples
    /// of K and maximum 1 at even multiples.
    fn turning_value(self, k: usize, m: &Decimal, mut out: Context) -> Result<Bounds, RealError> {
        let value = match self {
            Self::Sn if k % 4 == 3 => -Decimal::ONE,
            Self::Cn if k % 4 == 2 => -Decimal::ONE,
            Self::Dn if k % 2 == 1 => {
                let one = Bounds::singleton(Decimal::ONE)?;
                let delta = one.sub_with(&Bounds::singleton(m.clone())?, &mut out)?;
                return Ok(delta.sqrt_with(&mut out)?);
            }
            _ => Decimal::ONE,
        };
        Ok(Bounds::singleton(value)?)
    }

    /// Bound sn and cn over a rectangle, or dn over an argument
    /// interval at fixed parameter. The amplitude increases with u.
    /// For u > 0 it decreases with m, and for u < 0 it increases.
    fn extrema(self, u: &Bounds, m: &Bounds, out: Context) -> Result<Bounds, RealError> {
        let (a, b) = u.as_bounds();
        let (l, h) = m.as_bounds();
        let first = self.point(a, if *a > Decimal::ZERO { h } else { l }, out)?;
        if u.is_singleton() && m.is_singleton() {
            return Ok(first);
        }
        let last = self.point(b, if *b < Decimal::ZERO { h } else { l }, out)?;
        let mut y = first.hull(last);
        if self != Self::Sn && u.contains_zero() {
            y = y.hull(Bounds::singleton(Decimal::ONE)?);
        }
        let small = Decimal::new(15, 1);
        if *l == Decimal::ONE || (*a >= -&small && *b <= small) {
            return Ok(y);
        }
        // Keep unit resolution in the index even far from the origin.
        let extra = a.adjusted().max(b.adjusted()).clamp(0, TURN_WORK as i64) as usize;
        let work = Context::new((out.precision() + 16 + extra).min(TURN_WORK))
            .map_err(|_| RealError::Limit)?;
        let mut quarter = Quarter::new(m, work)?;
        let positive = quarter.classes(a, b)?;
        let negative = quarter.classes(&-b, &-a)?;
        for (k, (positive, negative)) in positive.into_iter().zip(negative).enumerate() {
            if (self == Self::Sn && k % 2 == 0) || (self == Self::Cn && k % 2 == 1) {
                continue;
            }
            if positive || negative {
                let turn = self.turning_value(k, l, work)?;
                if positive {
                    y = y.hull(turn.clone());
                }
                if negative {
                    y = y.hull(if self == Self::Sn {
                        turn.try_neg()?
                    } else {
                        turn
                    });
                }
            }
        }
        Ok(y)
    }

    /// For varying m, bound dn by its positive square root and by
    /// sech(max |u|). The latter follows from |dn′| ≤ dn sqrt(1−dn²).
    fn varying_dn(u: &Bounds, m: &Bounds, out: Context) -> Result<Bounds, RealError> {
        let mut work =
            Context::new((out.precision() + 16).min(96)).map_err(|_| RealError::Limit)?;
        let sn = Self::Sn.extrema(u, m, work)?;
        let prod = sn.square_with(&mut work)?.mul_with(m, &mut work)?;
        let one = Bounds::singleton(Decimal::ONE)?;
        let d = one.sub_with(&prod, &mut work)?.sqrt_with(&mut work)?;
        let (a, b) = u.as_bounds();
        let t = if a.total_cmp_abs(b).is_gt() { a } else { b };
        // The first bound is already valid if sech is out of range.
        let Ok(lower) = Self::Dn.scalar(t, &Decimal::ONE, work.with_rounding(Rounding::Floor))
        else {
            return Ok(d);
        };
        d.intersection(Bounds::new(lower, Decimal::ONE)?)
            .ok_or(RealError::Unresolved)
    }

    /// Enclose the function over two measurements.
    fn image(self, x: &RealSet, parameter: &RealSet, p: usize) -> Result<SetImage, RealError> {
        if !(1..=96).contains(&p) {
            return Err(RealError::Limit);
        }
        if matches!(x, RealSet::Empty) || matches!(parameter, RealSet::Empty) {
            return Ok(SetImage::Empty);
        }
        let work = Context::new(p + 24).map_err(|_| RealError::Limit)?;
        let u = project(x, work)?;
        let m = project(parameter, work)?;
        let (l, h) = m.as_bounds();
        if *l < Decimal::ZERO || *h > Decimal::ONE {
            return Err(RealError::Limit);
        }
        let mut out = Context::new(p).map_err(|_| RealError::Limit)?;
        let range = if self == Self::Dn && !m.is_singleton() {
            Self::varying_dn(&u, &m, out)?
        } else {
            self.extrema(&u, &m, out)?
        };
        Ok(SetImage::Defined(range.round_with(&mut out)?))
    }
}

impl RealSet {
    /// Enclose Jacobi sn(u|m) on independent measurements of u and
    /// the squared modulus m. Include all possible turning values.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, RealSet, SetImage};
    /// let u = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::from(2))?);
    /// let m = RealSet::from(Bounds::singleton(Decimal::ZERO)?);
    /// let y = Bounds::new(Decimal::ZERO, Decimal::ONE)?;
    /// assert_eq!(u.jacobi_sn_at(&m, 8)?, SetImage::Defined(y));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Requires 1 through 96 output digits, finite u and 0 ≤ m ≤ 1.
    /// Unsupported work or a failed scalar evaluation gives [`RealError::Limit`].
    /// Arithmetic errors propagate. Inputs outside the window are never clipped.
    pub fn jacobi_sn_at(&self, m: &Self, precision: usize) -> Result<SetImage, RealError> {
        Component::Sn.image(self, m, precision)
    }

    /// Enclose Jacobi cn(u|m), including extrema on either side of zero.
    ///
    /// # Errors
    ///
    /// The limits of [`Self::jacobi_sn_at`] apply.
    pub fn jacobi_cn_at(&self, m: &Self, precision: usize) -> Result<SetImage, RealError> {
        Component::Cn.image(self, m, precision)
    }

    /// Enclose Jacobi dn(u|m). With varying m, the square-root formula
    /// treats m and sn² as independent and can overestimate the range.
    ///
    /// # Errors
    ///
    /// The limits of [`Self::jacobi_sn_at`] apply. Disjoint bounds
    /// from the two estimates give [`RealError::Unresolved`].
    pub fn jacobi_dn_at(&self, m: &Self, precision: usize) -> Result<SetImage, RealError> {
        Component::Dn.image(self, m, precision)
    }
}

#[cfg(test)]
mod tests {
    use super::{Context, Decimal, Quarter, RealError, Rounding};

    #[test]
    fn closed_turn_bounds_and_unresolved_units() -> Result<(), RealError> {
        // An exact quarter period isolates endpoint comparisons from AGM rounding.
        let work = Context::new(8).map_err(|_| RealError::Limit)?;
        let mut q = Quarter {
            low: Decimal::from(2),
            high: Some(Decimal::from(2)),
            down: work.with_rounding(Rounding::Floor),
            up: work.with_rounding(Rounding::Ceiling),
        };
        assert_eq!(
            q.classes(&Decimal::from(18), &Decimal::from(20))?,
            [false, true, true, false]
        );
        assert_eq!(
            q.classes(&Decimal::from(24), &Decimal::from(24))?,
            [true, false, false, false]
        );
        assert_eq!(
            q.classes(&Decimal::from(23), &Decimal::from(23))?,
            [false; 4]
        );
        let huge = Decimal::new(1, -1000);
        assert_eq!(q.classes(&huge, &huge)?, [true; 4]);
        Ok(())
    }
}

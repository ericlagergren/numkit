//! Inverse error functions through the smaller normal tail.

use crate::{
    Context, Decimal, Rounding, Status,
    real::{Bounds, Limits, PartialRange, RealError, RealSet, SetImage, adaptive::Meter, series},
};

/// Maximum projection digits to distinguish a pole or center.
const PROJECTION: usize = 8192;
/// The width of either domain.
const TWO: Decimal = Decimal::new(2, 0);

/// The two inverse error functions.
#[derive(Clone, Copy)]
enum Inverse {
    /// Inverse of erf, defined on (−1, 1).
    Erf,
    /// Inverse of erfc, defined on (0, 2).
    Erfc,
}

/// For d ≤ 1/4 put z = d sqrt(π)/2 ≤ 1/4 and y = erf⁻¹(d).
/// The integral of exp(−t²) from 0 to 2z is at least
/// 2z−(2z)³/3 ≥ z, so y ≤ 2z. Thus 0 ≤ y−z ≤ y³/3 ≤ 8z³/3.
fn small(d: &Bounds, cx: &mut Context) -> Result<Bounds, RealError> {
    let mut limits = Limits::new(cx.precision());
    limits.max_terms = 8 * cx.precision() + 18;
    let pi = series::pi(cx, &mut Meter::new(limits))?;
    let z = d
        .mul_with(&pi.sqrt_with(cx)?, cx)?
        .div_with(&Bounds::singleton(TWO)?, cx)?;
    let error = z
        .square_with(cx)?
        .mul_with(&z, cx)?
        .mul_with(&Bounds::singleton(Decimal::from(8))?, cx)?
        .div_with(&Bounds::singleton(Decimal::from(3))?, cx)?;
    Ok(z.add_with(&error.hull(Bounds::singleton(Decimal::ZERO)?), cx)?)
}

/// Invert only q ≤ 1/2, using the direct upper tail. A positive
/// argument below the normal work window is a finite work failure.
fn tail(twice_q: Bounds, p: usize, cx: &mut Context) -> Result<Bounds, RealError> {
    let two = Bounds::singleton(TWO)?;
    let q = twice_q.div_with(&two, cx)?;
    if *q.as_bounds().0 <= Decimal::ZERO {
        return Err(RealError::Limit);
    }
    let SetImage::Defined(normal) = RealSet::from(q).normal_isf_at(p + 16)? else {
        return Err(RealError::Unresolved);
    };
    Ok(normal.div_with(&two.sqrt_with(cx)?, cx)?)
}

impl Inverse {
    /// Open domain ends and the input mapping to zero.
    fn landmarks(self) -> [Decimal; 3] {
        match self {
            Self::Erf => [-Decimal::ONE, Decimal::ZERO, Decimal::ONE],
            Self::Erfc => [Decimal::ZERO, Decimal::ONE, TWO],
        }
    }

    /// Evaluate at one point inside the domain.
    fn endpoint(self, x: &Decimal, p: usize) -> Result<Bounds, RealError> {
        let mut out = Context::new(p).map_err(|_| RealError::Limit)?;
        let [left, center, right] = self.landmarks();
        if *x == center {
            let zero = match self {
                Self::Erf => out.round(x),
                Self::Erfc => Decimal::ZERO,
            };
            return Ok(Bounds::singleton(zero)?);
        }
        let mut work = Context::new(2 * p + 24).map_err(|_| RealError::Limit)?;
        let below = *x < center;
        let negative = match self {
            Self::Erf => below,
            Self::Erfc => !below,
        };
        let t = Bounds::singleton(x.clone())?;
        let c = Bounds::singleton(center)?;
        let d = if below {
            c.sub_with(&t, &mut work)?
        } else {
            t.sub_with(&c, &mut work)?
        };
        let high = d.as_bounds().1;
        let y = if high.adjusted() < -((p / 2 + 5) as i64) {
            small(&d, &mut work)?
        } else {
            // Form the gap to the nearer domain edge directly.
            // For erfc near zero this retains the original small x.
            let twice_q = if below {
                t.sub_with(&Bounds::singleton(left)?, &mut work)?
            } else {
                Bounds::singleton(right)?.sub_with(&t, &mut work)?
            };
            tail(twice_q, p, &mut work)?
        };
        let y = if negative { y.try_neg()? } else { y };
        Ok(y.round_with(&mut out)?)
    }

    /// The first argument sets the image infimum. A missing argument
    /// denotes an actual open boundary, never a rounded finite input.
    fn image(self, a: &Decimal, b: &Decimal, p: usize) -> Result<SetImage, RealError> {
        let [left, _, right] = self.landmarks();
        if *a >= right || *b <= left {
            return Ok(SetImage::Undefined);
        }
        let lo = (*a > left).then_some(a);
        let hi = (*b < right).then_some(b);
        let ends = match self {
            Self::Erf => (lo, hi),
            Self::Erfc => (hi, lo),
        };
        let partial = match ends {
            (None, None) => PartialRange::Entire,
            (Some(x), None) => PartialRange::AtLeast(self.endpoint(x, p)?.into_bounds().0),
            (None, Some(y)) => PartialRange::AtMost(self.endpoint(y, p)?.into_bounds().1),
            (Some(x), Some(y)) => {
                let first = self.endpoint(x, p)?;
                // Opposite signed zeros select different sides of the atan2 cut.
                let range = if x == y && x.is_sign_negative() == y.is_sign_negative() {
                    first
                } else {
                    Bounds::new(first.into_bounds().0, self.endpoint(y, p)?.into_bounds().1)?
                };
                return Ok(SetImage::Defined(range));
            }
        };
        Ok(SetImage::Partial(partial))
    }

    /// Enclose the function over a measurement.
    fn range(self, x: &RealSet, p: usize) -> Result<SetImage, RealError> {
        if !(1..=128).contains(&p) {
            return Err(RealError::Limit);
        }
        let b = match x {
            RealSet::Empty => return Ok(SetImage::Empty),
            RealSet::Interval(i) => {
                let (a, b) = i.as_bounds();
                return self.image(a, b, p);
            }
            RealSet::Ball(b) if b.is_singleton() => return self.image(b.center(), b.center(), p),
            RealSet::Ball(b) => b,
        };
        let landmarks = self.landmarks();
        let [left, _, right] = &landmarks;
        let at_left = b.contains(left);
        let at_right = b.contains(right);
        let mut digits = 2 * p + 24;
        loop {
            let work = Context::new(digits).map_err(|_| RealError::Limit)?;
            let mut down = work.with_rounding(Rounding::Floor);
            let mut up = work.with_rounding(Rounding::Ceiling);
            let lo = down.sub(b.center(), b.radius());
            let hi = up.add(b.center(), b.radius());
            if lo.is_nan() || hi.is_nan() {
                return Err(RealError::Limit);
            }
            if lo >= *right || hi <= *left {
                return Ok(SetImage::Undefined);
            }
            let false_pole = (!at_left && lo <= *left) || (!at_right && hi >= *right);
            let near = |v: &Decimal, mut cx: Context| {
                cx.status().contains(Status::INEXACT)
                    && landmarks.iter().any(|t| {
                        let d = cx.sub(v, t);
                        d.is_zero() || d.adjusted() + (digits as i64) < p as i64 + 8
                    })
            };
            if digits == PROJECTION {
                if false_pole {
                    return Err(RealError::Unresolved);
                }
            } else if false_pole || (!at_left && near(&lo, down)) || (!at_right && near(&hi, up)) {
                digits = (2 * digits).min(PROJECTION);
                continue;
            }
            return self.image(&lo, &hi, p);
        }
    }
}

impl RealSet {
    /// Enclose the increasing inverse error function on the part of a
    /// measurement strictly between −1 and 1. Preserve signed zero.
    /// Meeting an open end from inside gives an unbounded partial range.
    ///
    /// ```
    /// use numkit::Decimal;
    /// use numkit::real::{Bounds, PartialRange, RealSet, SetImage};
    /// let x = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::ONE)?);
    /// assert_eq!(x.erf_inv_at(12)?, SetImage::Partial(PartialRange::AtLeast(Decimal::ZERO)));
    /// # Ok::<(), numkit::real::RealError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Supports 1 through 128 digits. A required finite endpoint with
    /// inverse magnitude above 64/√2 or unsupported work gives
    /// [`RealError::Limit`]. Inconclusive normal-tail comparisons or
    /// a spurious projected pole at 8192 digits give [`RealError::Unresolved`].
    /// Arithmetic errors propagate. The bounds need not be adjacent.
    pub fn erf_inv_at(&self, precision: usize) -> Result<SetImage, RealError> {
        Inverse::Erf.range(self, precision)
    }

    /// Enclose the decreasing inverse complementary error function on
    /// the part of a measurement strictly between zero and two.
    ///
    /// # Errors
    ///
    /// The work limits of [`Self::erf_inv_at`] apply.
    pub fn erfc_inv_at(&self, precision: usize) -> Result<SetImage, RealError> {
        Inverse::Erfc.range(self, precision)
    }
}

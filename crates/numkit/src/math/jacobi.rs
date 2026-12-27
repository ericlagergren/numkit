//! Jacobi elliptic functions by repeated argument doubling.

use crate::{BigUint, Context, ConversionError, Decimal, DecimalOperand, Interval, Status};

/// Maximum requested digits for nontrivial results.
const PRECISION: usize = 96;
/// Maximum working digits after refinement.
const WORK: usize = 256;

/// Outward decimal endpoints.
type Bounds = Interval<Decimal>;

/// A single requested component.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Component {
    /// Sine of the amplitude.
    Sn,
    /// Cosine of the amplitude.
    Cn,
    /// Derivative of the amplitude.
    Dn,
}

/// Small exact coefficient.
fn point(n: u32) -> Result<Bounds, ConversionError> {
    Bounds::singleton(Decimal::from(n))
}

/// Enclose q = sn² at |u|/2^shifts ≤ 1. Start another p halvings
/// down. With z = v², the error after z − (1+m)z²/3 lies strictly
/// between zero and z³, by integrating q'' = 2 − 4(1+m)q + 6m q².
fn reduced_square(
    u: &Bounds,
    m: &Bounds,
    shifts: usize,
    c: &mut Context,
) -> Result<Bounds, ConversionError> {
    let scale = Bounds::singleton(Decimal::from(BigUint::from(1u8) << (c.p + shifts)))?;
    let z = u.div_with(&scale, c)?.square_with(c)?;
    let one = point(1)?;
    let four = point(4)?;
    let zz = z.square_with(c)?;
    let correction = one
        .add_with(m, c)?
        .mul_with(&zz, c)?
        .div_with(&point(3)?, c)?;
    let tail = zz.mul_with(&z, c)?.hull(point(0)?);
    let mut q = z.sub_with(&correction, c)?.add_with(&tail, c)?;
    for _ in 0..c.p {
        let mq = m.mul_with(&q, c)?;
        let denominator = one.sub_with(&mq.mul_with(&q, c)?, c)?.square_with(c)?;
        q = four
            .mul_with(&q, c)?
            .mul_with(&one.sub_with(&q, c)?, c)?
            .mul_with(&one.sub_with(&mq, c)?, c)?
            .div_with(&denominator, c)?;
    }
    Ok(q)
}

/// Keep the signs through the last doublings, which can cross zeros.
struct Values {
    /// Jacobi sn.
    sn: Bounds,
    /// Jacobi cn.
    cn: Bounds,
    /// Jacobi dn.
    dn: Bounds,
}

impl Values {
    /// Recover the positive square roots in the first quadrant.
    fn reduced(q: Bounds, m: &Bounds, c: &mut Context) -> Result<Self, ConversionError> {
        let one = point(1)?;
        Ok(Self {
            cn: one.sub_with(&q, c)?.sqrt_with(c)?,
            dn: one.sub_with(&m.mul_with(&q, c)?, c)?.sqrt_with(c)?,
            sn: q.sqrt_with(c)?,
        })
    }

    /// Jacobi double-angle formulas. On the real axis dn stays positive.
    fn double(self, m: &Bounds, c: &mut Context) -> Result<Self, ConversionError> {
        let s = self.sn.square_with(c)?;
        let b = self.cn.square_with(c)?;
        let d = self.dn.square_with(c)?;
        let ms = m.mul_with(&s, c)?;
        let denominator = point(1)?.sub_with(&s.mul_with(&ms, c)?, c)?;
        Ok(Self {
            sn: self
                .sn
                .mul_with(&self.cn, c)?
                .mul_with(&self.dn, c)?
                .mul_with(&point(2)?, c)?
                .div_with(&denominator, c)?,
            cn: b
                .sub_with(&s.mul_with(&d, c)?, c)?
                .div_with(&denominator, c)?,
            dn: d
                .sub_with(&ms.mul_with(&b, c)?, c)?
                .div_with(&denominator, c)?,
        })
    }
}

/// Enclose a positive argument. For very small arguments bound each
/// correction directly, without requiring a representable squared sine.
fn bounds(
    x: &Decimal,
    parameter: &Decimal,
    which: Component,
    p: usize,
) -> Result<Bounds, ConversionError> {
    let c = &mut Context {
        p,
        ..Context::DEFAULT
    };
    let u = Bounds::singleton(x.clone())?.round_with(c)?;
    let m = Bounds::singleton(parameter.clone())?.round_with(c)?;
    if x.adjusted() < -(p as i64) {
        let factor = point(1)?.sub_with(&u.square_with(c)?, c)?;
        let lower = if which == Component::Sn {
            u.mul_with(&factor, c)?
        } else {
            factor
        };
        let upper = if which == Component::Sn {
            u.into_bounds().1
        } else {
            Decimal::ONE
        };
        return Bounds::new(lower.into_bounds().0, upper);
    }
    let shifts = [1u32, 2, 4]
        .into_iter()
        .take_while(|&k| *x > Decimal::from(k))
        .count();
    let q = reduced_square(&u, &m, shifts, c)?;
    let mut values = Values::reduced(q, &m, c)?;
    for _ in 0..shifts {
        values = values.double(&m, c)?;
    }
    // Strict even at a rounding boundary. For dn use dn² = 1 − m sn²
    // with m > 0 and check sn is nonzero first.
    let (result, upper) = match which {
        Component::Sn if shifts == 0 => (values.sn, u.into_bounds().1),
        Component::Cn if shifts == 0 => (values.cn, Decimal::ONE),
        Component::Dn if !values.sn.contains_zero() => (values.dn, Decimal::ONE),
        Component::Sn => return Ok(values.sn),
        Component::Cn => return Ok(values.cn),
        Component::Dn => return Ok(values.dn),
    };
    let (lo, hi) = result.into_bounds();
    Bounds::new(lo, if hi > upper { upper } else { hi })
}

impl Context {
    /// Jacobi elliptic sine sn(u|m), using parameter m (the squared modulus).
    /// At m = 0 this is sin(u), at m = 1 it is tanh(u). Preserve signed zero.
    ///
    /// Supports |u| ≤ 8 and 0 ≤ m ≤ 1. Nontrivial results require at most
    /// 96 requested digits. Infinite inputs signal invalid operation.
    /// Exceeded limits and unresolved rounding return quiet NaN with
    /// [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut c = Context::new(10)?;
    /// let m = Decimal::new(5, 1);
    /// assert_eq!(c.jacobi_sn(&Decimal::ONE, &m).to_string(), "0.8030018249");
    /// assert_eq!(c.jacobi_cn(&Decimal::ONE, &m).to_string(), "0.5959765677");
    /// assert_eq!(c.jacobi_dn(&Decimal::ONE, &m).to_string(), "0.8231610016");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn jacobi_sn(&mut self, u: &impl DecimalOperand, m: &impl DecimalOperand) -> Decimal {
        self.jacobi(&u.as_decimal(), &m.as_decimal(), Component::Sn)
    }

    /// Jacobi elliptic cosine cn(u|m). This reduces to cos(u) for m = 0
    /// and 1/cosh(u) for m = 1. Same limits as [`Self::jacobi_sn`].
    pub fn jacobi_cn(&mut self, u: &impl DecimalOperand, m: &impl DecimalOperand) -> Decimal {
        self.jacobi(&u.as_decimal(), &m.as_decimal(), Component::Cn)
    }

    /// Jacobi delta amplitude dn(u|m), the positive square root of
    /// 1−m sn²(u|m). This is one for m = 0 and 1/cosh(u) for m = 1.
    /// Same limits as [`Self::jacobi_sn`].
    pub fn jacobi_dn(&mut self, u: &impl DecimalOperand, m: &impl DecimalOperand) -> Decimal {
        self.jacobi(&u.as_decimal(), &m.as_decimal(), Component::Dn)
    }

    /// Apply parity before checking one-sided rounding of both endpoints.
    fn jacobi(&mut self, u: &Decimal, m: &Decimal, which: Component) -> Decimal {
        if let Some(nan) = self.nan(&[u, m]) {
            return nan;
        }
        if !u.is_finite() || !m.is_finite() {
            return self.invalid();
        }
        let x = u.abs();
        if x > Decimal::from(8) || *m < Decimal::ZERO || *m > Decimal::ONE {
            return self.limit();
        }
        if x.is_zero() || (which == Component::Dn && m.is_zero()) {
            return if which == Component::Sn {
                self.round(u)
            } else {
                self.round(&Decimal::ONE)
            };
        }
        if self.exact || self.p > PRECISION {
            return self.limit();
        }
        let mut p = self.p + 24;
        loop {
            if let Ok(interval) = bounds(&x, m, which, p)
                && !interval.contains_zero()
            {
                let (lo, hi) = interval.into_bounds();
                let (lo, hi) = if u.neg && which == Component::Sn {
                    (-hi, -lo)
                } else {
                    (lo, hi)
                };
                let round = |v, upper| {
                    let mut scratch = *self;
                    scratch.clear_status();
                    let z = scratch.near(v, upper);
                    (z, scratch.status())
                };
                let (a, flags) = round(&lo, false);
                let (b, other) = round(&hi, true);
                if (a <= lo || a >= hi)
                    && a.total_cmp(&b).is_eq()
                    && flags == other
                    && flags.contains(Status::INEXACT)
                {
                    self.raise(flags);
                    return a;
                }
            }
            if p == WORK {
                return self.limit();
            }
            p = (p * 2).min(WORK);
        }
    }
}

//! Real-character L-values at positive, nonintegral real orders.

use alloc::{vec, vec::Vec};

use super::integer::{continued, units, valid};
use crate::{
    Context, ConversionError, Decimal, DecimalOperand, Interval,
    math::hurwitz::{self, Form},
};

/// A directed enclosure of one working value.
type Bounds = Interval<Decimal>;
/// A certified working interval or an arithmetic limit.
type Evaluation = Result<Bounds, ConversionError>;

/// A small positive integer used as a modulus, prime or residue.
fn point(n: usize) -> Evaluation {
    Bounds::singleton(Decimal::from(n))
}

/// Find the smallest modulus giving the same values on every unit
/// modulo q. The reduced table must itself be a character.
fn primitive(chi: &[i8]) -> Vec<i8> {
    'candidate: for d in 1..chi.len() {
        if !chi.len().is_multiple_of(d) {
            continue;
        }
        let mut table = vec![0; d];
        for (a, sign) in units(chi) {
            let Some(slot) = table.get_mut(a as usize % d) else {
                continue 'candidate;
            };
            if *slot != 0 && *slot != sign {
                continue 'candidate;
            }
            *slot = sign;
        }
        if valid(&table) {
            return table;
        }
    }
    chi.to_vec()
}

/// Write the value as L(0)+s·D(s). Keep its constant apart through
/// each product, including the q^(−s) scale, so a tiny correction can
/// decide the rounding direction at a representable L(0).
fn restore(
    c: &mut Context,
    mut slope: Bounds,
    s: &Bounds,
    chi: &[i8],
    modulus: usize,
) -> Evaluation {
    let mut base = Bounds::from_rational(&continued(1, chi)?, c)?;
    let scale = hurwitz::difference(c, &point(chi.len())?, s)?;
    slope = base.mul_add_with(&scale, &slope, c)?;
    for p in [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31] {
        if !modulus.is_multiple_of(p) || chi.len().is_multiple_of(p) {
            continue;
        }
        // For F(s) = F(0)+s·G(s), the slope of the product is
        // F(s)·D(s) + L(0)·G(s). A missing factor with F(0)=0
        // never requires subtracting a rounded power from one.
        let d = hurwitz::difference(c, &point(p)?, s)?;
        let (constant, change) = match chi.get(p % chi.len()) {
            Some(1) => (point(0)?, d.try_neg()?),
            Some(-1) => (point(2)?, d),
            _ => return Err(ConversionError::Range),
        };
        let factor = change.mul_add_with(s, &constant, c)?;
        slope = slope.mul_add_with(&factor, &base.mul_with(&change, c)?, c)?;
        base = base.mul_with(&constant, c)?;
    }
    slope.mul_add_with(s, &base, c)
}

/// Retain s−1 from the original decimal, so neither a finite pole
/// distance nor its sign is lost to the working projection.
fn bounds(order: &Decimal, chi: &[i8], modulus: usize, form: Form, p: usize) -> Evaluation {
    let c = &mut Context {
        p,
        ..Context::DEFAULT
    };
    let original = Bounds::singleton(order.clone())?;
    let delta = original.sub_with(&point(1)?, c)?;
    let s = original.round_with(c)?;
    let q = point(chi.len())?;
    let mut sum = point(0)?;
    for (a, sign) in units(chi) {
        let shift = point(a as usize)?.div_with(&q, c)?;
        let term = hurwitz::fractional(c, &shift, &s, &delta, form)?;
        sum = if sign > 0 {
            sum.add_with(&term, c)?
        } else {
            sum.sub_with(&term, c)?
        };
    }
    let mut y = sum.mul_with(&hurwitz::scale(c, &q, &s)?, c)?;
    if form == Form::Regular && !chi.contains(&-1) {
        // Restore φ(q) q^(−s)/(s−1), keeping the pole separate
        // until the last addition. The regular part can decide a
        // directed rounding when the pole is on a decimal grid point.
        let phi = point(units(chi).count())?;
        let d = hurwitz::difference(c, &q, &delta)?;
        let regular = d.mul_with(&phi, c)?.div_with(&q, c)?;
        let pole = phi.div_with(&q.mul_with(&delta, c)?, c)?;
        y = y.add_with(&regular, c)?.add_with(&pole, c)?;
    }
    if form == Form::Slope {
        return restore(c, y, &s, chi, modulus);
    }
    Ok(y)
}

impl Context {
    /// Real Dirichlet L-function for a table of χ(0), …, χ(q−1).
    /// Integer orders use [`Self::dirichlet_l_integer`], including
    /// continuations and the principal pole at one. Positive infinity
    /// gives one. Negative infinity and invalid tables signal invalid
    /// operation. NaNs propagate before table validation.
    ///
    /// Noninteger orders from 10⁻¹⁰⁰⁰ through 64 support 1 through 34
    /// requested digits. Exceeding a limit or failing to prove rounding
    /// gives quiet NaN with [`crate::Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(12)?;
    /// let s = Decimal::new(5, 1);
    /// assert_eq!(cx.dirichlet_l(&s, &[0, 1, 0, -1]), cx.dirichlet_beta(&s));
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn dirichlet_l(&mut self, s: &impl DecimalOperand, chi: &[i8]) -> Decimal {
        let s = s.as_decimal();
        if let Some(nan) = self.nan(&[&s]) {
            return nan;
        }
        if chi.len() > 32 {
            return self.limit();
        }
        if !valid(chi) {
            return self.invalid();
        }
        if s.is_infinite() {
            return if s.neg {
                self.invalid()
            } else {
                self.round(&Decimal::ONE)
            };
        }
        if s.is_integer() {
            return match i32::try_from(&*s) {
                Ok(order) => self.dirichlet_l_integer(order, chi),
                Err(_) => self.limit(),
            };
        }
        if s.neg || *s > Decimal::from(64) || s.adjusted() < -1000 || self.exact || self.p > 34 {
            return self.limit();
        }
        let modulus = chi.len();
        if *s <= Decimal::new(1, 5) {
            let reduced = primitive(chi);
            return self.refine_hurwitz(|p| bounds(&s, &reduced, modulus, Form::Slope, p));
        }
        let form = if *s >= Decimal::new(95, 2) && *s <= Decimal::new(105, 2) {
            Form::Regular
        } else {
            Form::Ordinary
        };
        self.refine_hurwitz(|p| bounds(&s, chi, modulus, form, p))
    }
}

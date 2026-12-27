//! Complete Legendre integral of the third kind by positive duplication.

use super::{PRECISION, STEPS, WORK};
use crate::{Context, ConversionError, Decimal, DecimalOperand, Interval, Rounding, Status};

/// Evaluate Π(n|m) without subtracting two large symmetric integrals.
/// The invariant in the integration variable t is
/// (a t² + b p) / ((t² + p²) sqrt((t² + u²)(t² + v²))).
/// Pair t with uv/t and substitute s = t − uv/t. All coefficients
/// remain positive, and the new u and v bound the angular denominator.
fn bounds(n: &Decimal, m: &Decimal, digits: usize) -> Result<Interval<Decimal>, ConversionError> {
    let mut c = Context::new(digits).map_err(|_| ConversionError::Range)?;
    let one = Interval::singleton(Decimal::ONE)?;
    let two = Interval::singleton(Decimal::from(2))?;
    let complement = |x: &Decimal, c: &mut Context| {
        // Form the difference before rounding: a characteristic arbitrarily
        // close to one can still have a representable positive complement.
        one.sub_with(&Interval::singleton(x.clone())?, c)?
            .sqrt_with(c)
    };
    let mut u = one.clone();
    let mut v = complement(m, &mut c)?;
    let mut p = complement(n, &mut c)?;
    let mut a = one.clone();
    let mut b = one.div_with(&p, &mut c)?;
    for _ in 0..STEPS {
        let product = u.mul_with(&v, &mut c)?;
        let g = product.div_with(&p, &mut c)?;
        let next_a = a.add_with(&b.div_with(&p, &mut c)?, &mut c)?;
        b = a.mul_add_with(&g, &b, &mut c)?.mul_with(&two, &mut c)?;
        a = next_a;
        p = p.add_with(&g, &mut c)?;
        u = u.add_with(&v, &mut c)?;
        v = product.sqrt_with(&mut c)?.mul_with(&two, &mut c)?;

        // Now u ≥ v. The remaining square root in the angular
        // integral is between v and u everywhere. This test only
        // decides when to use the enclosure, never its validity.
        let upper = u.as_bounds().1;
        let lower = v.as_bounds().0;
        let gap = c.sub(upper, lower);
        if gap.is_zero() || gap.adjusted() < upper.adjusted() - digits as i64 + 12 {
            let scale = Interval::new(lower.clone(), upper.clone())?;
            let half_pi = Interval::new(
                c.with_rounding(Rounding::Floor).frac_pi_2(),
                c.with_rounding(Rounding::Ceiling).frac_pi_2(),
            )?;
            let ratio = a
                .mul_add_with(&u, &b, &mut c)?
                .div_with(&u.add_with(&p, &mut c)?, &mut c)?;
            return ratio.div_with(&scale, &mut c)?.mul_with(&half_pi, &mut c);
        }
    }
    Err(ConversionError::Range)
}

impl Context {
    /// Complete elliptic integral of the third kind Π(n|m).
    /// Integrate 1 / ((1−n sin²θ) √(1−m sin²θ)) over 0 ≤ θ ≤ π/2.
    /// The first argument is the characteristic and the second is the
    /// parameter (squared modulus), as in [`Self::elliptic_pi_inc`].
    ///
    /// Finite n,m below one give the ordinary real integral. At one
    /// the integral diverges with [`Status::DIVISION_BY_ZERO`]. Inputs
    /// above one signal [`Status::INVALID_OPERATION`]. A negative infinite
    /// argument gives zero if the other is below one and is invalid at
    /// the singular boundary. For n = 0 use [`Self::elliptic_k`].
    ///
    /// Nontrivial results require at most 512 requested digits. Unresolved
    /// rounding or exhaustion returns NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(10)?;
    /// let n = Decimal::new(2, 1);
    /// let m = Decimal::new(5, 1);
    /// assert_eq!(cx.elliptic_pi(&n, &m).to_string(), "2.092956583");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn elliptic_pi(&mut self, n: &impl DecimalOperand, m: &impl DecimalOperand) -> Decimal {
        let n = n.as_decimal();
        let m = m.as_decimal();
        if let Some(nan) = self.nan(&[&n, &m]) {
            return nan;
        }
        if n.is_zero() {
            return self.elliptic_k(m.as_ref());
        }
        if *n > Decimal::ONE || *m > Decimal::ONE {
            return self.invalid();
        }
        let singular = *n == Decimal::ONE || *m == Decimal::ONE;
        if n.is_infinite() || m.is_infinite() {
            return if singular {
                self.invalid()
            } else {
                self.round(&Decimal::ZERO)
            };
        }
        if singular {
            self.raise(Status::DIVISION_BY_ZERO);
            return Decimal::INFINITY;
        }
        if self.exact || self.p > PRECISION {
            return self.limit();
        }
        let mut digits = self.p + 48;
        loop {
            let Ok(enclosure) = bounds(&n, &m, digits) else {
                return self.limit();
            };
            let (lo, hi) = enclosure.as_bounds();
            let round = |x: &Decimal| {
                let mut scratch = *self;
                scratch.clear_status();
                let y = scratch.round(x);
                (y, scratch.status())
            };
            let (left, flags) = round(lo);
            let (right, other) = round(hi);
            if flags == other
                && flags.contains(Status::INEXACT)
                && left.total_cmp(&right).is_eq()
                && (&left < lo || &left > hi)
            {
                self.raise(flags);
                return left;
            }
            if digits == WORK {
                return self.limit();
            }
            digits = (2 * digits).min(WORK);
        }
    }
}

//! Circular functions in units of a caller-specified full turn.

use crate::{Context, Decimal, Operand, Rounding, Status, coeff::fits};

/// One half, used for the exact angles with denominator 12.
const HALF: Decimal = Decimal::new(5, 1);

/// Which circular function to evaluate after reducing the angle.
#[derive(Clone, Copy, PartialEq)]
enum Circular {
    /// Sine or inverse sine.
    Sin,
    /// Cosine or inverse cosine.
    Cos,
    /// Tangent or inverse tangent.
    Tan,
}

impl Context {
    /// Check the guarded precision and the transient conversion coefficients.
    /// The scaled dividend has at most p + 1 plus the unit's 20 digits.
    /// The inverse product adds at most 20 digits from the scale u/2.
    fn unit_places(&self, extra: usize) -> Option<usize> {
        let p = self.places(extra)?;
        fits(p.checked_add(21)? as u64).then_some(p)
    }

    /// Sine of 2πx/u, where u is the number of units in a turn.
    /// Zero units or an infinite angle signal invalid operation.
    pub fn sin_u(&mut self, x: &impl Operand, u: u64) -> Decimal {
        self.circular_units(&x.as_decimal(), u, Circular::Sin)
    }

    /// Cosine of 2πx/u. Domain and units follow [`Self::sin_u`].
    pub fn cos_u(&mut self, x: &impl Operand, u: u64) -> Decimal {
        self.circular_units(&x.as_decimal(), u, Circular::Cos)
    }

    /// Tangent of 2πx/u. Odd quarter turns signal division by zero.
    pub fn tan_u(&mut self, x: &impl Operand, u: u64) -> Decimal {
        self.circular_units(&x.as_decimal(), u, Circular::Tan)
    }

    /// Reduce modulo a full turn exactly before converting to half turns.
    fn circular_units(&mut self, x: &Decimal, u: u64, op: Circular) -> Decimal {
        if let Some(q) = self.nan(&[x]) {
            return q;
        }
        if u == 0 || x.is_infinite() {
            return self.invalid();
        }
        let units = Decimal::from(u);
        let mut exact = Self::UNLIMITED;
        // The fast residue keeps quotient parity modulo *two* turns.
        // Finish the reduction even when the input scale is enormous.
        let r = match x.residue(&units) {
            Some(reduced) => exact.rem(&reduced, &units),
            None => exact.rem(x, &units),
        };
        if !r.is_finite() {
            return self.limit();
        }
        let digits = r.precision();
        // Sine and cosine can be exactly ±1/2 at twelfths of a turn,
        // even when their argument in half turns is nonterminating.
        if op != Circular::Tan {
            if !digits.checked_add(2).is_some_and(|n| fits(n as u64)) {
                return self.limit();
            }
            let twelfths = exact.mul(&r.abs(), &Decimal::from(12));
            let is_multiple = |k: u128| twelfths == Decimal::from(k * u128::from(u));
            if op == Circular::Sin {
                if is_multiple(1) || is_multiple(5) {
                    return self.round(&HALF.with_sign(x.neg));
                }
                if is_multiple(7) || is_multiple(11) {
                    return self.round(&HALF.with_sign(!x.neg));
                }
            } else {
                if is_multiple(2) || is_multiple(10) {
                    return self.round(&HALF);
                }
                if is_multiple(4) || is_multiple(8) {
                    return self.round(&-HALF);
                }
            }
        }
        // Subtracting an axis or pole can consume the entire residue width.
        // Keep a full destination precision beyond that cancellation.
        let Some(p) = self.unit_places(digits) else {
            return self.limit();
        };
        let mut guard = Self { p, ..Self::DEFAULT };
        let twice = exact.add(&r, &r);
        let angle = guard.div(&twice, &units);
        if !angle.is_finite() || guard.status().contains(Status::INSUFFICIENT_STORAGE) {
            return self.limit();
        }
        if angle.is_zero() && !r.is_zero() {
            // Losing a nonzero angle below the guarded grid leaves
            // sin and tan far below half a destination unit even
            // after multiplication by π. Cosine is just below one.
            return if op == Circular::Cos {
                self.near(&Decimal::ONE, true)
            } else {
                self.signal_underflow(r.neg)
            };
        }
        match op {
            Circular::Sin => self.sin_pi(&angle),
            Circular::Cos => self.cos_pi(&angle),
            Circular::Tan => self.tan_pi(&angle),
        }
    }

    /// Inverse sine in units of u per turn. A zero scale gives signed
    /// zero for inputs in the domain.
    pub fn asin_u(&mut self, x: &impl Operand, u: u64) -> Decimal {
        self.inverse_units(&x.as_decimal(), &Decimal::ONE, u, Circular::Sin)
    }

    /// Inverse cosine in units of u per turn, between zero and u/2.
    pub fn acos_u(&mut self, x: &impl Operand, u: u64) -> Decimal {
        self.inverse_units(&x.as_decimal(), &Decimal::ONE, u, Circular::Cos)
    }

    /// Inverse tangent in units of u per turn, between −u/4 and u/4.
    pub fn atan_u(&mut self, x: &impl Operand, u: u64) -> Decimal {
        self.atan2_u(x, &Decimal::ONE, u)
    }

    /// Polar angle in units of u per turn, between −u/2 and u/2.
    pub fn atan2_u(&mut self, y: &impl Operand, x: &impl Operand, u: u64) -> Decimal {
        self.inverse_units(&y.as_decimal(), &x.as_decimal(), u, Circular::Tan)
    }

    /// Scale the half-turn result before the destination rounding. Recognize
    /// rational angles which become exact only after changing units.
    fn inverse_units(&mut self, y: &Decimal, x: &Decimal, u: u64, op: Circular) -> Decimal {
        if let Some(q) = self.nan(&[y, x]) {
            return q;
        }
        if op != Circular::Tan && y.abs() > Decimal::ONE {
            return self.invalid();
        }
        if u == 0 {
            return Decimal::ZERO.with_sign(op != Circular::Cos && y.neg);
        }
        let units = Decimal::from(u);
        if op != Circular::Tan && y.abs() == HALF {
            let denominator = match (op, y.neg) {
                (Circular::Cos, true) => 3,
                (Circular::Cos, false) => 6,
                _ => 12,
            };
            return self.div(
                &units.with_sign(op == Circular::Sin && y.neg),
                &Decimal::from(denominator),
            );
        }
        let Some(p) = self.unit_places(0) else {
            return self.limit();
        };
        // Round away from a nearby exact angle so scaling cannot erase
        // the side of a diagonal or axis. A negative cosine input near
        // zero gives just over a quarter turn, near −1 just under half.
        let above = match op {
            Circular::Cos => y.neg && y.abs() < HALF,
            Circular::Tan if y.adjusted().abs_diff(x.adjusted()) <= 1 => {
                (y.abs() > x.abs()) ^ x.neg
            }
            Circular::Tan => x.neg && y.abs() > x.abs(),
            Circular::Sin => false,
        };
        let mut w = Self {
            p,
            rounding: if above { Rounding::Up } else { Rounding::Down },
            ..Self::DEFAULT
        };
        let angle = match op {
            Circular::Sin => w.asin_pi(y),
            Circular::Cos => w.acos_pi(y),
            Circular::Tan => w.atan2_pi(y, x),
        };
        if !angle.is_finite() || w.status().contains(Status::INSUFFICIENT_STORAGE) {
            return self.limit();
        }
        if angle.is_zero() && w.status().contains(Status::INEXACT) {
            // Scaling by u/2 recovers at most 19 of 32 guard digits.
            return self.signal_underflow(angle.neg);
        }
        let scale = w.mul(&units, &HALF);
        self.mul(&angle, &scale)
    }
}

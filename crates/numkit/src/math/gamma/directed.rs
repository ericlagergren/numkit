//! Directed Stirling expansions on the positive axis, with recurrence
//! and reflection. See docs/math/gamma.md for the error bounds.

use alloc::vec::Vec;

use crate::{
    BigUint, Context, ConversionError, Decimal, Interval, Rounding, Status,
    coeff::ten,
    elementary::approx::stirling_table::{ORDER, STIRLING},
    math::finer,
};

/// Private outward decimal bounds.
type Bounds = Interval<Decimal>;
/// Checked arithmetic within a pass.
type Result<T> = core::result::Result<T, ConversionError>;

/// Real functions sharing the same correction and argument reduction.
#[derive(PartialEq, Eq, Clone, Copy)]
pub(super) enum Function {
    /// Γ(x).
    Gamma,
    /// ln |Γ(x)|.
    Log,
    /// Γ'(x)/Γ(x).
    Psi,
}

/// Exact integer singleton.
fn point(n: usize) -> Result<Bounds> {
    Bounds::singleton(Decimal::from(n as u64))
}

/// The absolute coefficients a_k = |B_2k| 6^(2k)/(2k)! satisfy
/// a_1=3, (2k+1)a_k=sum a_i a_(k-i) and a_k<=3 by Euler's formula.
/// Store floors at scale S. The downward error in units of 1/S is
/// bounded by 4^k by induction, since 1+6 sum_{i<k}4^i/(2k+1) <= 4^k.
fn coefficient(values: &mut Vec<BigUint>, scale: &BigUint, places: usize) -> Result<Bounds> {
    let k = values.len() + 1;
    let a = if k == 1 {
        scale * 3u8
    } else {
        let mut sum = BigUint::ZERO;
        for (x, y) in values
            .iter()
            .zip(values.iter().rev())
            .take(values.len() / 2)
        {
            sum += x * y;
        }
        sum <<= 1usize;
        if k.is_multiple_of(2) {
            let x = values.get(k / 2 - 1).ok_or(ConversionError::Invalid)?;
            sum += x * x;
        }
        sum / scale / (2 * k + 1)
    };
    let decimal = |v: BigUint| Decimal::raw(false, v.into(), -(places as i64));
    let hi = &a + (BigUint::ONE << (2 * k));
    let lo = a.clone();
    values.push(a);
    Bounds::new(decimal(lo), decimal(hi))
}

/// For positive z the Stirling and digamma remainders have the
/// sign of the first omitted term and no greater absolute value.
/// Stop at any term by replacing its magnitude with [0, upper].
fn correction(c: &mut Context, z: &Bounds, psi: bool) -> Result<Bounds> {
    let one = point(1)?;
    if z.as_bounds().0.adjusted() >= c.p as i64 {
        return Bounds::new(Decimal::ZERO, one.div_with(z, c)?.into_bounds().1);
    }
    let scale = ten(2 * c.p);
    let mut values = Vec::new();
    let denom = point(36)?.mul_with(z, c)?;
    let mut weight = one.div_with(&denom, c)?;
    let square = denom.mul_with(z, c)?;
    let mut sum = point(0)?;
    for k in 1..=c.p {
        let mut term = coefficient(&mut values, &scale, 2 * c.p)?.mul_with(&weight, c)?;
        let odd = point(2 * k - 1)?;
        if psi {
            term = term.mul_with(&odd, c)?.div_with(z, c)?;
        }
        let last = k == c.p || term.as_bounds().1.adjusted() < -(c.p as i64);
        if last {
            term = Bounds::new(Decimal::ZERO, term.into_bounds().1)?;
        }
        sum = if k.is_multiple_of(2) {
            sum.sub_with(&term, c)?
        } else {
            sum.add_with(&term, c)?
        };
        if last {
            break;
        }
        weight = weight
            .mul_with(&odd, c)?
            .mul_with(&point(2 * k)?, c)?
            .div_with(&square, c)?;
    }
    Ok(sum)
}

/// A short Stirling expansion with a generated bound on the omitted term.
#[derive(Clone, Copy)]
struct Schedule {
    /// Lower bound on the shifted argument.
    minimum: u64,
    /// Number of Stirling correction terms to retain.
    terms: usize,
    /// The remainder has magnitude at most 2 to this negative power.
    remainder_bits: u32,
}

impl Schedule {
    /// Select an initial schedule with at least 31, 50 or 89 decimal
    /// places in the remainder bound. Unresolved roundings use refinement.
    fn for_precision(p: usize) -> Option<Self> {
        let (index, words) = match p {
            ..=16 => (0, 2),
            17..=34 => (1, 3),
            35..=70 => (2, 5),
            _ => return None,
        };
        let &(minimum, terms) = ORDER.get(index)?;
        Some(Self {
            minimum,
            terms,
            remainder_bits: 64 * words - 24,
        })
    }

    /// Each exact coefficient is between m·2^(e−320) and
    /// (m+1)·2^(e−320). Convert both to the decimal grid outwards.
    fn correction(self, c: &mut Context, z: &Bounds) -> Result<Bounds> {
        let places = c.p;
        let unit = ten(places);
        let decimal = |coeff: BigUint| Decimal::raw(false, coeff.into(), -(places as i64));
        let reciprocal = point(1)?.div_with(z, c)?;
        let square = reciprocal.square_with(c)?;
        let table = STIRLING.get(..self.terms).ok_or(ConversionError::Invalid)?;
        let mut sum = point(0)?;
        for &(words, exponent) in table.iter().rev() {
            let m = ruint::Uint::<320, 5>::from_limbs(words);
            let scaled = BigUint::from_bytes_le(&m.to_le_bytes::<40>()) * &unit;
            let shift = (320 - exponent) as usize;
            let lo = &scaled >> shift;
            let hi = ((scaled + &unit - 1u8) >> shift) + 1u8;
            let coefficient = Bounds::new(decimal(lo), decimal(hi))?;
            sum = coefficient.sub_with(&square.mul_with(&sum, c)?, c)?;
        }
        let sum = sum.mul_with(&reciprocal, c)?;
        let remainder = Decimal::raw(
            false,
            BigUint::from(5u8).pow(self.remainder_bits).into(),
            -i64::from(self.remainder_bits),
        );
        let tail = Bounds::new(Decimal::ZERO, remainder)?;
        if self.terms.is_multiple_of(2) {
            sum.add_with(&tail, c)
        } else {
            sum.sub_with(&tail, c)
        }
    }
}

/// Shift 1+|x| upward, collecting either a product or reciprocal sum.
fn positive(
    c: &mut Context,
    x: &Bounds,
    pi: &Bounds,
    psi: bool,
    schedule: Option<Schedule>,
) -> Result<Bounds> {
    let one = point(1)?;
    let half = Bounds::singleton(Decimal::new(5, 1))?;
    let mut z = one.add_with(x, c)?;
    let mut undo = point(usize::from(!psi))?;
    let threshold = Decimal::from(schedule.map_or(c.p as u64, |s| s.minimum));
    while z.as_bounds().0 < &threshold {
        undo = if psi {
            undo.add_with(&one.div_with(&z, c)?, c)?
        } else {
            undo.mul_with(&z, c)?
        };
        z = z.add_with(&one, c)?;
    }
    let log = z.ln_with(c)?;
    let tail = if let Some(schedule) = schedule {
        schedule.correction(c, &z)?
    } else {
        correction(c, &z, psi)?
    };
    if psi {
        log.sub_with(&half.div_with(&z, c)?, c)?
            .sub_with(&tail, c)?
            .sub_with(&undo, c)
    } else {
        let constant = pi.mul_with(&point(2)?, c)?.ln_with(c)?.mul_with(&half, c)?;
        z.sub_with(&half, c)?
            .mul_with(&log, c)?
            .sub_with(&z, c)?
            .add_with(&constant, c)?
            .add_with(&tail, c)?
            .sub_with(&undo.ln_with(c)?, c)
    }
}

/// Near the two zeros, bound the Taylor remainder by 2 h² since
/// ψ'(x) = sum 1/(x+j)² < 4 on [3/4, 9/4].
fn near_zero(c: &mut Context, x: &Decimal) -> Result<Option<Bounds>> {
    if x.neg || !(-1..=0).contains(&x.adjusted()) {
        return Ok(None);
    }
    let k = usize::from(*x > Decimal::new(15, 1)) + 1;
    let h = Context::UNLIMITED.clone().sub(x, &Decimal::from(k as u64));
    if !h.is_finite() || h.adjusted() >= -(c.p as i64) {
        return Ok(None);
    }
    let h = Bounds::singleton(h)?;
    let euler = Bounds::new(
        c.with_rounding(Rounding::Floor).euler_gamma(),
        c.with_rounding(Rounding::Ceiling).euler_gamma(),
    )?;
    let main = point(k - 1)?.sub_with(&euler, c)?.mul_with(&h, c)?;
    let error = h.square_with(c)?.mul_with(&point(2)?, c)?.into_bounds().1;
    Ok(Some(main.add_with(&Bounds::new(Decimal::ZERO, error)?, c)?))
}

/// Reflect at the original decimal argument, before rounding near a pole.
fn attempt(
    c: &mut Context,
    x: &Decimal,
    f: Function,
    schedule: Option<Schedule>,
) -> Result<(Bounds, bool)> {
    if f == Function::Log
        && let Some(b) = near_zero(c, x)?
    {
        return Ok((b, false));
    }
    let mut down = c.with_rounding(Rounding::Floor);
    let mut up = c.with_rounding(Rounding::Ceiling);
    if f == Function::Psi && *x == Decimal::ONE {
        return Ok((Bounds::new(-up.euler_gamma(), -down.euler_gamma())?, false));
    }
    let pi = Bounds::new(down.pi(), up.pi())?;
    if f == Function::Log && *x == Decimal::new(5, 1) {
        return Ok((pi.ln_with(c)?.div_with(&point(2)?, c)?, false));
    }
    let a = Bounds::singleton(x.abs())?;
    // For 0 < t <= 1/4, 0 < ln Γ(1-t) < 2t by monotonicity
    // of psi and -2 < psi(3/4) < psi(1) < 0. Factor out the pole
    // before sin(pi*x) or a rounded input can underflow.
    if x.neg && f != Function::Psi && x.adjusted() < -(c.p as i64) {
        let hi = up.mul(&x.abs(), &Decimal::from(2));
        return Ok((
            Bounds::new(Decimal::ZERO, hi)?.sub_with(&a.ln_with(c)?, c)?,
            true,
        ));
    }
    let psi = f == Function::Psi;
    let regular = positive(c, &a, &pi, psi, schedule)?;
    if !x.neg {
        let term = if psi {
            point(1)?.div_with(&a, c)?
        } else {
            a.ln_with(c)?
        };
        return Ok((regular.sub_with(&term, c)?, false));
    }
    let sine = Bounds::new(down.sin_pi(x), up.sin_pi(x))?;
    if sine.contains_zero() {
        return Err(ConversionError::Range);
    }
    let negative = sine.as_bounds().1.is_sign_negative();
    if psi {
        let cos = Bounds::new(down.cos_pi(x), up.cos_pi(x))?;
        let cot = cos.div_with(&sine, c)?;
        Ok((regular.sub_with(&pi.mul_with(&cot, c)?, c)?, false))
    } else {
        let magnitude = if negative { sine.try_neg()? } else { sine };
        let log = pi.ln_with(c)?.sub_with(&magnitude.ln_with(c)?, c)?;
        Ok((log.sub_with(&regular, c)?, negative))
    }
}

impl Context {
    /// Project the log-gamma enclosure through exp when needed, and test
    /// both endpoints independently in the destination context.
    fn gamma_pass(
        &mut self,
        c: &mut Context,
        x: &Decimal,
        f: Function,
        schedule: Option<Schedule>,
    ) -> Result<Option<(Decimal, i8)>> {
        let (mut bounds, neg) = attempt(c, x, f, schedule)?;
        if f == Function::Gamma {
            let (a, b) = bounds.as_bounds();
            let mut down = c.with_rounding(Rounding::Floor);
            let mut up = c.with_rounding(Rounding::Ceiling);
            down.clear_status();
            let lo = down.exp_certified(a);
            if down.status().contains(Status::OVERFLOW) {
                return Ok(Some((self.extreme(neg, true), 0)));
            }
            let hi = up.exp_certified(b);
            if hi.is_finite() && !hi.is_zero() && hi.adjusted() < self.etiny() - 1 {
                return Ok(Some((self.extreme(neg, false), 0)));
            }
            bounds = if neg {
                Bounds::new(-hi, -lo)
            } else {
                Bounds::new(lo, hi)
            }?;
        }
        let (a, b) = bounds.as_bounds();
        let mut left = *self;
        left.clear_status();
        let mut right = left;
        let first = left.round(a);
        let second = right.round(b);
        if first.total_cmp(&second).is_eq()
            && left.status() == right.status()
            && left.status().contains(Status::INEXACT)
            && (&first < a || &first > b)
        {
            self.raise(left.status());
            return Ok(Some((first, if neg { -1 } else { 1 })));
        }
        Ok(None)
    }

    /// Require agreement on representation and flags and exclude the
    /// rounded number from the enclosure to prove inexactness.
    pub(super) fn directed_gamma(&mut self, x: &Decimal, f: Function) -> (Decimal, i8) {
        let mut p = self.p + 20;
        if f == Function::Gamma
            && !x.neg
            && !x.is_integer()
            && let Some(schedule) = Schedule::for_precision(self.p)
        {
            let mut c = Self { p, ..Self::DEFAULT };
            if let Ok(Some(answer)) = self.gamma_pass(&mut c, x, f, Some(schedule)) {
                return answer;
            }
        }
        while p <= Context::MAX_PRECISION && crate::coeff::fits(2 * p as u64) {
            let mut c = Self { p, ..Self::DEFAULT };
            let Ok(answer) = self.gamma_pass(&mut c, x, f, None) else {
                break;
            };
            if let Some(answer) = answer {
                return answer;
            }
            let Some(next) = finer(p) else {
                break;
            };
            p = next;
        }
        (self.limit(), 0)
    }
}

#[cfg(test)]
mod tests {
    use super::{Context, Decimal, Function, Schedule};

    #[test]
    fn short_expansion_agrees_with_general_bounds() {
        let x = Decimal::new(3, 1);
        for p in [16, 34, 70] {
            let mut cx = Context::new(p).unwrap();
            let mut reference = cx;
            let mut work = Context::new(p + 20).unwrap();
            let schedule = Schedule::for_precision(p).unwrap();
            let fast = cx
                .gamma_pass(&mut work, &x, Function::Gamma, Some(schedule))
                .unwrap()
                .unwrap();
            let answer = reference
                .gamma_pass(&mut work, &x, Function::Gamma, None)
                .unwrap()
                .unwrap();
            assert!(fast.0.total_cmp(&answer.0).is_eq());
            assert_eq!(cx.status(), reference.status());
        }
    }
}

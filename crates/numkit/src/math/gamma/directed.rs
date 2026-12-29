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

/// Exact additive identity.
const ZERO: Bounds = Bounds::decimal_point(0, 0);
/// Exact multiplicative identity.
const ONE: Bounds = Bounds::decimal_point(1, 0);
/// Exact doubling factor.
const TWO: Bounds = Bounds::decimal_point(2, 0);
/// Exact half in the leading Stirling terms.
const HALF: Bounds = Bounds::decimal_point(5, 1);

/// Evaluate a single value in both rounding directions.
fn enclose(c: &Context, evaluate: impl Fn(&mut Context) -> Decimal) -> Result<Bounds> {
    Bounds::new(
        evaluate(&mut c.with_rounding(Rounding::Floor)),
        evaluate(&mut c.with_rounding(Rounding::Ceiling)),
    )
}

/// Reflect an enclosure when its sign must be reversed.
fn reflect_if(bounds: Bounds, reflect: bool) -> Bounds {
    if reflect { bounds.reflected() } else { bounds }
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
        let (lower, upper) = values.split_at(values.len() / 2);
        let mut upper = upper.iter().rev();
        let mut sum = BigUint::ZERO;
        for (x, y) in lower.iter().zip(&mut upper) {
            sum += x * y;
        }
        sum <<= 1usize;
        if let Some(x) = upper.next() {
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
    if z.as_bounds().0.adjusted() >= c.p as i64 {
        return Bounds::new(Decimal::ZERO, z.recip_with(c)?.into_bounds().1);
    }
    let scale = ten(2 * c.p);
    let mut values = Vec::new();
    let denom = Bounds::decimal_point(36, 0).mul_with(z, c)?;
    let square = denom.mul_with(z, c)?;
    // The factor (2k−1)/z for ψ changes the initial weight and replaces
    // the odd factor 2k−1 with 2k+1 in the ratio of successive weights.
    let mut weight = (if psi { &square } else { &denom }).recip_with(c)?;
    let mut sum = ZERO;
    for k in 1..=c.p {
        let mut term = coefficient(&mut values, &scale, 2 * c.p)?.mul_with(&weight, c)?;
        let last = k == c.p || term.as_bounds().1.adjusted() < -(c.p as i64);
        if last {
            term = Bounds::new(Decimal::ZERO, term.into_bounds().1)?;
        }
        sum = sum.add_with(&reflect_if(term, k.is_multiple_of(2)), c)?;
        if last {
            break;
        }
        // The integer ratio numerator fits i128 at MAX_PRECISION.
        let even = 2 * k as i128;
        let odd = if psi { even + 1 } else { even - 1 };
        weight = weight
            .mul_with(&Bounds::decimal_point(even * odd, 0), c)?
            .div_with(&square, c)?;
    }
    Ok(sum)
}

/// A short Stirling expansion with a generated bound on the omitted term.
#[derive(Clone, Copy)]
struct Schedule {
    /// Lower bound on the shifted argument.
    minimum: u64,
    /// Generated coefficients of the retained terms.
    coefficients: &'static [([u64; 5], i16)],
    /// The remainder has magnitude at most 2 to this negative power.
    remainder_bits: u32,
}

impl Schedule {
    /// Bind a generated order to its coefficient prefix and remainder bound.
    const fn new((minimum, terms): (u64, usize), words: u32) -> Self {
        let (coefficients, _) = STIRLING.split_at(terms);
        Self {
            minimum,
            coefficients,
            remainder_bits: 64 * words - 24,
        }
    }

    /// Select an initial schedule with at least 31, 50 or 89 decimal
    /// places in the remainder bound. Unresolved roundings use refinement.
    const fn for_precision(p: usize) -> Option<Self> {
        let [small, medium, large] = const {
            let [small, medium, large] = ORDER;
            [
                Self::new(small, 2),
                Self::new(medium, 3),
                Self::new(large, 5),
            ]
        };
        match p {
            ..=16 => Some(small),
            17..=34 => Some(medium),
            35..=70 => Some(large),
            _ => None,
        }
    }

    /// Each exact coefficient is between m·2^(e−320) and
    /// (m+1)·2^(e−320). Convert both to the decimal grid outwards.
    fn correction(self, c: &mut Context, z: &Bounds) -> Result<Bounds> {
        let places = c.p;
        let unit = ten(places);
        let decimal = |coeff: BigUint| Decimal::raw(false, coeff.into(), -(places as i64));
        let reciprocal = z.recip_with(c)?;
        let square = reciprocal.square_with(c)?;
        let mut sum = ZERO;
        for &(words, exponent) in self.coefficients.iter().rev() {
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
        sum.add_with(
            &reflect_if(tail, !self.coefficients.len().is_multiple_of(2)),
            c,
        )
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
    let mut z = ONE.add_with(x, c)?;
    let mut undo = if psi { ZERO } else { ONE };
    let threshold = Decimal::from(schedule.map_or(c.p as u64, |s| s.minimum));
    while z.as_bounds().0 < &threshold {
        undo = if psi {
            undo.add_with(&z.recip_with(c)?, c)?
        } else {
            undo.mul_with(&z, c)?
        };
        z = z.add_with(&ONE, c)?;
    }
    let log = z.ln_with(c)?;
    let tail = if let Some(schedule) = schedule {
        schedule.correction(c, &z)?
    } else {
        correction(c, &z, psi)?
    };
    if psi {
        log.sub_with(&HALF.div_with(&z, c)?, c)?
            .sub_with(&tail, c)?
            .sub_with(&undo, c)
    } else {
        let constant = pi.mul_with(&TWO, c)?.ln_with(c)?.mul_with(&HALF, c)?;
        z.sub_with(&HALF, c)?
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
    let h = Bounds::finite_point(h);
    let euler = enclose(c, Context::euler_gamma)?;
    let slope = if k == 1 { ZERO } else { ONE };
    let main = slope.sub_with(&euler, c)?.mul_with(&h, c)?;
    let error = h.square_with(c)?.mul_with(&TWO, c)?.into_bounds().1;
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
    if f == Function::Psi && *x == Decimal::ONE {
        return Ok((enclose(c, Context::euler_gamma)?.reflected(), false));
    }
    let a = Bounds::finite_point(x.abs());
    // For 0 < t <= 1/4, 0 < ln Γ(1-t) < 2t by monotonicity
    // of psi and -2 < psi(3/4) < psi(1) < 0. Factor out the pole
    // before sin(pi*x) or a rounded input can underflow.
    if x.neg && f != Function::Psi && x.adjusted() < -(c.p as i64) {
        let hi = c
            .with_rounding(Rounding::Ceiling)
            .mul(a.as_bounds().0, &Decimal::from(2));
        return Ok((
            Bounds::new(Decimal::ZERO, hi)?.sub_with(&a.ln_with(c)?, c)?,
            true,
        ));
    }
    let pi = enclose(c, Context::pi)?;
    if f == Function::Log && *x == Decimal::new(5, 1) {
        return Ok((pi.ln_with(c)?.div_with(&TWO, c)?, false));
    }
    let psi = f == Function::Psi;
    let regular = positive(c, &a, &pi, psi, schedule)?;
    if !x.neg {
        let term = if psi { a.recip_with(c)? } else { a.ln_with(c)? };
        return Ok((regular.sub_with(&term, c)?, false));
    }
    let sine = enclose(c, |c| c.sin_pi(x))?;
    if sine.contains_zero() {
        return Err(ConversionError::Range);
    }
    let negative = sine.as_bounds().1.is_sign_negative();
    if psi {
        let cos = enclose(c, |c| c.cos_pi(x))?;
        let cot = cos.div_with(&sine, c)?;
        Ok((regular.sub_with(&pi.mul_with(&cot, c)?, c)?, false))
    } else {
        let magnitude = reflect_if(sine, negative);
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
            bounds = reflect_if(Bounds::new(lo, hi)?, neg);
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

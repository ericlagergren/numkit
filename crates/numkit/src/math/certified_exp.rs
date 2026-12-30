//! Directed fixed-point bounds for the exponential. The error argument
//! and independent vector generator are in docs/math/certified-exp.md.
mod pow;
pub(crate) use pow::power_fits;
pub(super) use pow::{Rational, rational_power};

use super::finer;
use crate::{Coeff, Context, Decimal, Rounding, Small, Status, coeff::fits};

#[cfg(all(test, numkit_exp_bench))]
mod bench;
mod burst;
#[cfg(test)]
mod burst_tests;
mod minus_one;

/// Floor or ceiling of a nonnegative integer ratio. A discarded fraction
/// below one unit of the numerator affects only the ceiling.
fn quotient(n: &Coeff, d: &Coeff, lost: bool, up: bool) -> Coeff {
    let (mut q, r) = n.div_rem(d);
    if up && (lost || r != Small(0)) {
        q.increment();
    }
    q
}

mod gaussian;

/// Enclose |x| / 2^k in units of 10^-w. Shift before division to avoid
/// materializing an exponent gap in the divisor.
fn reduce(x: &Decimal, w: usize, k: usize) -> (Coeff, Coeff) {
    let shift = x.exp + w as i64;
    let (n, lost) = if shift >= 0 {
        (x.coeff.scale(shift as usize), false)
    } else {
        let (q, lost, _) = x.coeff.discard(-shift, false);
        (q, lost)
    };
    let (lo, r) = n.div_rem(&Small(2).pow(k));
    let mut hi = lo.clone();
    if lost || r != Small(0) {
        hi.increment();
    }
    (lo, hi)
}

/// One outward Taylor recurrence. Dividing the exact product by 10^w
/// before n preserves the floor and the evidence needed for the ceiling.
fn term(a: &Coeff, t: &Coeff, n: usize, w: usize, up: bool) -> Coeff {
    let (q, lost, _) = a.mul(t).discard(w as i64, false);
    quotient(&q, &Small(n as u128), lost, up)
}

/// Enclose exp(t), with 0 < t < 1/16. Once the first omitted term
/// is at most one unit, its entire tail is less than two units.
fn series(t: (Coeff, Coeff), w: usize) -> Option<(Coeff, Coeff)> {
    let mut lo = Small(1).scale(w);
    let mut hi = lo.clone();
    let (mut a, mut b) = (lo.clone(), hi.clone());
    for n in 1..=w + 2 {
        a = term(&a, &t.0, n, w, false);
        b = term(&b, &t.1, n, w, true);
        if b <= Small(1) {
            return Some((lo, hi.add(&Small(2))));
        }
        lo = lo.add(&a);
        hi = hi.add(&b);
    }
    None
}

mod logaddexp;

/// Square positive endpoints independently. A separate exponent keeps
/// working precision independent of the final exponent range.
fn square(x: Decimal, w: usize, up: bool) -> Option<Decimal> {
    let m = x.coeff.square();
    let cut = m.digits().saturating_sub(w) as i64;
    let (mut q, lost, _) = m.discard(cut, false);
    if up && lost {
        q.increment();
    }
    let exp = x.exp.checked_mul(2)?.checked_add(cut)?;
    // Leave room for subtraction of the destination exponent limits.
    if exp.unsigned_abs() > 5_000_000_000_000_000_000 {
        return None;
    }
    Some(Decimal::raw(false, q, exp))
}

/// Bound exp(x) at w working places.
pub(super) fn bounds(x: &Decimal, w: usize) -> Option<(Decimal, Decimal)> {
    signed_bounds(x, w, x.neg)
}

/// Apply the given sign to the input magnitude without copying it.
/// Use the recurrence at low working precision and when
/// the split tree would exceed addressable workspace on this target.
pub(super) fn signed_bounds(x: &Decimal, w: usize, negative: bool) -> Option<(Decimal, Decimal)> {
    if w >= 1024 && burst::workspace(w).is_some() {
        burst::bounds(x, w, negative)
    } else {
        recurrence(x, w, negative)
    }
}

/// Original recurrence and its halving schedule, retained as the control.
fn recurrence(x: &Decimal, w: usize, negative: bool) -> Option<(Decimal, Decimal)> {
    let k = halvings(x, w);
    reconstruct(series(reduce(x, w, k), w)?, w, k, negative)
}

/// Balance Taylor terms against the number of reconstruction squares.
fn halvings(x: &Decimal, w: usize) -> usize {
    let digits = (x.adjusted() + 1).max(0) as usize;
    let extra = if x.adjusted() < -(w.isqrt() as i64) {
        0
    } else {
        w.isqrt()
    };
    4 * (digits + 1) + extra
}

/// Reverse the sign reduction, then undo the halvings.
fn reconstruct(
    pair: (Coeff, Coeff),
    w: usize,
    k: usize,
    negative: bool,
) -> Option<(Decimal, Decimal)> {
    reconstruct_with(pair, w, k, negative, |_| w)
}

/// Directed cuts remain valid even when the precision changes by stage.
fn reconstruct_with(
    (mut a, mut b): (Coeff, Coeff),
    w: usize,
    k: usize,
    negative: bool,
    precision: impl Fn(usize) -> usize,
) -> Option<(Decimal, Decimal)> {
    if negative {
        let unit = Small(1).scale(2 * w);
        (a, b) = (
            quotient(&unit, &b, false, false),
            quotient(&unit, &a, false, true),
        );
    }
    let mut lo = Decimal::raw(false, a, -(w as i64));
    let mut hi = Decimal::raw(false, b, -(w as i64));
    for i in 1..=k {
        let w = precision(i);
        lo = square(lo, w, false)?;
        hi = square(hi, w, true)?;
    }
    Some((lo, hi))
}

mod hyperbolic;

impl Context {
    /// Correctly round the natural exponential in the context's rounding
    /// mode. Like [`Self::exp`], this operation checks directed bounds
    /// and adds working places until they decide the result and its
    /// conditions. Binary splitting can use several times the working
    /// precision for exact intermediate products.
    ///
    /// Infinities and zeros are exact. Other results are transcendental,
    /// so an exact context gives a quiet NaN and raises only
    /// [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding, Status};
    /// let mut cx = Context::new(4)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.exp_certified(&Decimal::ONE).to_string(), "2.718");
    /// assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn exp_certified(&mut self, x: &Decimal) -> Decimal {
        self.exp_certified_with_limit(x, Self::MAX_PRECISION)
    }

    /// As [`Self::exp_certified`] for kernels that bound their own work.
    /// Signal [`Status::INSUFFICIENT_STORAGE`] if `limit` working places
    /// cannot decide the result.
    pub(crate) fn exp_certified_with_limit(&mut self, x: &Decimal, limit: usize) -> Decimal {
        self.exp_certified_using(x, limit, signed_bounds)
    }

    /// Keep the special cases and destination decision common to both kernels.
    fn exp_certified_using(
        &mut self,
        x: &Decimal,
        limit: usize,
        algorithm: impl FnMut(&Decimal, usize, bool) -> Option<(Decimal, Decimal)>,
    ) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_infinite() {
            return if x.neg {
                self.round(&Decimal::ZERO)
            } else {
                Decimal::INFINITY
            };
        }
        if x.is_zero() {
            return self.round(&Decimal::ONE);
        }
        let limit = limit.min(Self::MAX_PRECISION);
        if !self.refinable() || self.p > limit {
            return self.limit();
        }
        if x.adjusted() > 18 {
            // e^3 > 10, so |x| >= 10^19 exceeds every context range.
            return self.extreme(false, !x.neg);
        }
        if x.adjusted() < -(self.p as i64) - 2 {
            // |exp(x) - 1| < 2|x|. A proxy on the same side of one
            // inside half the smaller adjacent spacing has identical flags.
            let unit = Small(1).scale(self.p + 1);
            let m = if x.neg {
                unit.sub(&Small(1))
            } else {
                unit.add(&Small(1))
            };
            return self.finish(Decimal::raw(false, m, -(self.p as i64) - 1), false);
        }

        let start = self.p + 12 + x.adjusted().max(0) as usize;
        self.refine_exp(x, start, limit, algorithm, Self::round)
    }

    /// Project each exponential bound directly into the destination.
    /// The projection rounds either the endpoint or the endpoint minus
    /// one, without an intermediate rounding in the destination format.
    fn refine_exp(
        &mut self,
        x: &Decimal,
        start: usize,
        limit: usize,
        mut algorithm: impl FnMut(&Decimal, usize, bool) -> Option<(Decimal, Decimal)>,
        project: impl Fn(&mut Self, &Decimal) -> Decimal,
    ) -> Decimal {
        let mut w = start.min(limit);
        loop {
            let Some((lo, hi)) = algorithm(x, w, x.neg) else {
                // An unrepresentable workspace or refused allocation is
                // different from an enclosure straddling a rounding boundary.
                return self.limit();
            };
            let mut work = *self;
            work.clear_status();
            let a = project(&mut work, &lo);
            let flags = work.clear_status();
            let b = project(&mut work, &hi);
            // For nonzero finite decimal x, both exp(x) and exp(x) − 1
            // are transcendental. Exact endpoint flags cannot certify them.
            if flags.contains(Status::INEXACT) && flags == work.status() && a.total_cmp(&b).is_eq()
            {
                self.raise(flags);
                return a;
            }
            let Some(next) = finer(w).filter(|_| w < limit) else {
                return self.limit();
            };
            w = next.min(limit);
        }
    }

    /// One outward bound for 2^x at a finite interval endpoint.
    pub(crate) fn exp2_bound(&mut self, x: &Decimal) -> Decimal {
        // Both 2 and 5 have one digit. For n < 0 the terminating
        // decimal is 5^|n| times 10^n. Round the exact coefficient once.
        if let Ok(n) = i64::try_from(x)
            && n.unsigned_abs() <= self.p as u64 * 4
        {
            if !fits(n.unsigned_abs()) {
                return self.limit();
            }
            let base = if n < 0 { Small(5) } else { Small(2) };
            let coefficient = base.pow(n.unsigned_abs() as usize);
            return self.finish(Decimal::raw(false, coefficient, n.min(0)), false);
        }
        if !self.refinable() {
            return self.limit();
        }
        // 2^4 > 10. Outside these cutoffs the result either overflows
        // or lies strictly below one tenth of the smallest positive value.
        if *x >= Decimal::from(4 * (self.exponents().1 + 1)) {
            return self.extreme(false, true);
        }
        if *x <= Decimal::from(4 * (self.etiny() - 1)) {
            return self.extreme(false, false);
        }
        self.exp_from_log_bound(x, 2)
    }

    /// One outward bound for 10^x at a finite interval endpoint. This
    /// composition need not give the tightest possible directed rounding.
    pub(crate) fn exp10_bound(&mut self, x: &Decimal) -> Decimal {
        // Only use the exact integer shift of exp10. Its general
        // fractional approximation has no enclosure.
        if i64::try_from(x).is_ok() {
            return self.exp10(x);
        }
        if !self.refinable() {
            return self.limit();
        }
        // Exponents outside this range have known directed results. This
        // also bounds the intermediate argument for the squaring routine.
        if *x >= Decimal::from(self.exponents().1 + 1) {
            return self.extreme(false, true);
        }
        if *x < Decimal::from(self.etiny()) {
            return self.extreme(false, false);
        }
        self.exp_from_log_bound(x, 10)
    }

    /// Enclose exp(x ln(base)) after exact cases and range cutoffs.
    /// Both bases exceed one. Only the final exponential sets flags.
    fn exp_from_log_bound(&mut self, x: &Decimal, base: u8) -> Decimal {
        let mode = self.rounding;
        debug_assert!(matches!(mode, Rounding::Floor | Rounding::Ceiling));
        // Use the full exponent range for the intermediate argument. The
        // extra places reduce widening when |x| has up to 19 integer digits.
        // For x < 0 the product reverses the logarithm's bounds.
        let mut work = Self {
            p: (self.p + 20).min(Self::MAX_PRECISION),
            rounding: if !x.neg {
                mode
            } else if mode == Rounding::Floor {
                Rounding::Ceiling
            } else {
                Rounding::Floor
            },
            ..Self::DEFAULT
        };
        let log = work.ln_certified(&Decimal::from(base));
        if !log.is_finite() {
            return self.limit();
        }
        work.rounding = mode;
        let arg = work.mul(x, &log);
        if !arg.is_finite()
            || work
                .status()
                .intersects(Status::OVERFLOW | Status::INSUFFICIENT_STORAGE)
        {
            return self.limit();
        }
        if arg.is_zero() {
            // A nonzero fractional argument may round to zero even at the
            // widest exponent limits. The resulting bound of one is inexact.
            self.raise(Status::INEXACT | Status::ROUNDED);
        }
        self.exp_certified(&arg)
    }
}

mod powers;

#[cfg(test)]
mod tests {
    use super::{Context, Decimal, Small, Status, reduce, series, square};

    #[test]
    fn outward_steps() {
        // 0.10001 / 16 scaled by 10^4 is 62.50625. Even when the
        // truncated dividend divides evenly, a discarded digit matters.
        assert_eq!(
            reduce(&Decimal::new(10001, 5), 4, 4),
            (Small(62), Small(63))
        );
        assert_eq!(reduce(&Decimal::new(9601, 5), 4, 4), (Small(60), Small(61)));
        // exp(10^-4) is strictly between 1.0001 and 1.0002.
        // The first omitted term is one unit, so two upper units are needed.
        assert_eq!(
            series((Small(1), Small(1)), 4),
            Some((Small(10000), Small(10002)))
        );
        let x = Decimal::new(123, 2);
        assert_eq!(square(x.clone(), 3, false), Some(Decimal::new(151, 2)));
        assert_eq!(square(x, 3, true), Some(Decimal::new(152, 2)));
    }

    #[test]
    fn refine_or_signal_exhaustion() -> Result<(), Box<dyn std::error::Error>> {
        let mut cx = Context::new(3)?;
        // Just below ln(1.245), a half-even rounding boundary for exp.
        let x: Decimal = "0.2191355299166709374175024293869911743991005028681846157353019851475344417831998966341852".parse()?;
        cx.traps = Status::INSUFFICIENT_STORAGE | Status::INEXACT;
        cx.raise(Status::OVERFLOW);
        for _ in 0..2 {
            assert_eq!(
                cx.checked(|c| c.exp_certified_with_limit(&x, 30)),
                Err(Status::INSUFFICIENT_STORAGE)
            );
        }
        assert_eq!(
            cx.clear_status(),
            Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
        );
        assert_eq!(cx.exp_certified_with_limit(&x, 140), Decimal::new(124, 2));
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
        assert!(cx.exp_certified_with_limit(&x, 2).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        let mut exact = Context::UNLIMITED;
        assert!(exact.exp_certified(&Decimal::ONE).is_nan());
        assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
        Ok(())
    }
}

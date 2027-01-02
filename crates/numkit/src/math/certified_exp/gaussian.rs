//! Certified Gaussian functions. See docs/math/certified-erf.md.

mod central;
mod inverse;
mod normal;

use super::{bounds, quotient, term};
use crate::{
    Coeff, Context, Decimal, Rounding, Small, Status,
    coeff::fits,
    math::{constants::circle, gaussian::tail_levels},
};

/// Ordered lower and upper magnitudes on a common decimal grid.
type Endpoints = (Coeff, Coeff);

/// Check the working context and the widest fixed-point coefficients.
/// The largest powers use three grid widths. Allow 64 more digits
/// for integer parts of up to three word-sized factors and carries.
fn grid_fits(w: usize) -> bool {
    w <= Context::MAX_PRECISION
        && w.checked_mul(3)
            .and_then(|digits| digits.checked_add(64))
            .and_then(|digits| u64::try_from(digits).ok())
            .is_some_and(fits)
}

/// Double the precision, including a final trial at the type's capacity.
fn next_width(w: usize, capacity: usize) -> Option<usize> {
    (w < capacity).then(|| w.saturating_mul(2).min(capacity))
}

/// In units of 10^-w enclose |x| 10^-s and x². Keeping s separate
/// preserves relative accuracy even at the smallest input exponent.
fn argument(x: &Decimal, w: usize, s: i64) -> (Endpoints, Endpoints) {
    let shift = x.exp - s + w as i64;
    let (a, b) = if shift >= 0 {
        let m = x.coeff.scale(shift as usize);
        (m.clone(), m)
    } else {
        let (lo, lost, _) = x.coeff.discard(-shift, false);
        let hi = lo.add(&Small(u128::from(lost)));
        (lo, hi)
    };
    let cut = w as i64 - 2 * s;
    let lo = a.square().discard(cut, false).0;
    let (mut hi, lost, _) = b.square().discard(cut, false);
    if lost {
        hi.increment();
    }
    ((a, b), (lo, hi))
}

/// Enclose the positive central series on the w-place grid.
fn series(z: &Endpoints, w: usize) -> Option<Endpoints> {
    central::series(z, w).or_else(|| series_recurrence(z, w))
}

/// Positive series for erf after factoring out 2x exp(−z)/√π.
/// With t₀ = 1, tₙ/tₙ₋₁ = 2z/(2n+1). Once the following ratios
/// are at most 1/2, the remainder starting at n is at most 2tₙ.
fn series_recurrence(z: &Endpoints, w: usize) -> Option<Endpoints> {
    let (a, b) = (z.0.add(&z.0), z.1.add(&z.1));
    let mut lo = Small(1).scale(w);
    let mut hi = lo.clone();
    let (mut t, mut u) = (lo.clone(), hi.clone());
    let mut divisor = 3usize;
    loop {
        let next = divisor.checked_add(2)?;
        t = term(&t, &a, divisor, w, false);
        u = term(&u, &b, divisor, w, true);
        if u <= Small(1) && b.add(&b) <= Small(next as u128).scale(w) {
            return Some((lo, hi.add(&u.add(&u))));
        }
        lo = lo.add(&t);
        hi = hi.add(&u);
        divisor = next;
    }
}

/// For I_n = ∫₀^∞ tⁿ exp(−t²−2xt) dt, integration by parts gives
/// R_n = I_n/I_(n−1) = n/[2(x+R_(n+1))] and 2I₀ = 1/(x+R₁).
/// Since all ratios are positive, R_depth lies in [0,depth/(2x)].
/// Every depth encloses the true denominator. The depth estimate
/// only controls the width and work, never validity.
fn denominator(x: &Endpoints, square: u64, w: usize) -> Endpoints {
    let depth = tail_levels(square, 4 * w);
    let (a, b) = x;
    // Divide the exact scaled numerator k·10^(2w)/2 by each endpoint.
    // Subtract a shared step to advance both outward divisions together.
    let step = Small(5).scale(2 * w - 1);
    let mut numerator = step.mul(&Small(u128::from(depth)));
    let mut lo = a.clone();
    let mut hi = b.add(&quotient(&numerator, a, false, true));
    for _ in 1..depth {
        numerator = numerator.sub(&step);
        (lo, hi) = (
            a.add(&quotient(&numerator, &hi, false, false)),
            b.add(&quotient(&numerator, &lo, false, true)),
        );
    }
    (lo, hi)
}

/// Directed bounds on √2 in units of 10^-w.
fn root_two(w: usize) -> Endpoints {
    let lo = Small(2).scale(2 * w).sqrt().0;
    let hi = lo.add(&Small(1));
    (lo, hi)
}

/// Bound √(nπ) in units of 10^-w for n equal to one or two.
fn root_pi(w: usize, n: u64) -> Option<Endpoints> {
    let pi = circle(w, n, 1);
    let a = Coeff::from(pi.lo).scale(w).sqrt().0;
    let (mut b, exact) = Coeff::from(pi.hi).scale(w).sqrt();
    if !exact {
        b.increment();
    }
    if a == Small(0) {
        return None;
    }
    Some((a, b))
}

/// Return the factor multiplying exp(−z), in units of 10^(s−w).
/// The direct tail uses s = 0 because its argument is at least 1.
fn factor(x: &Endpoints, z: &Endpoints, w: usize, tail: bool, square: u64) -> Option<Endpoints> {
    let (a, b) = root_pi(w, 1)?;
    if tail {
        let (u, v) = denominator(x, square, w);
        let numerator = Small(1).scale(3 * w);
        Some((
            quotient(&numerator, &b.mul(&v), false, false),
            quotient(&numerator, &a.mul(&u), false, true),
        ))
    } else {
        let (u, v) = series(z, w)?;
        Some((
            quotient(&x.0.add(&x.0).mul(&u), &b, false, false),
            quotient(&x.1.add(&x.1).mul(&v), &a, false, true),
        ))
    }
}

/// Bound exp(−z) with the coefficient z on the w-place grid.
fn exp_neg(z: Coeff, w: usize) -> Option<(Decimal, Decimal)> {
    if z == Small(0) {
        return Some((Decimal::ONE, Decimal::ONE));
    }
    bounds(&Decimal::raw(true, z, -(w as i64)), w)
}

/// Multiply the directed factors and exponentials exactly. Share the
/// exponential evaluation when both square endpoints coincide.
fn scaled_exp(z: Endpoints, factors: Endpoints, s: i64, w: usize) -> Option<(Decimal, Decimal)> {
    let (lo, hi) = if z.0 == z.1 {
        exp_neg(z.0, w)?
    } else {
        (exp_neg(z.1, w)?.0, exp_neg(z.0, w)?.1)
    };
    let exp = s - w as i64;
    Some((
        Decimal::raw(false, lo.coeff.mul(&factors.0), lo.exp + exp),
        Decimal::raw(false, hi.coeff.mul(&factors.1), hi.exp + exp),
    ))
}

/// Convert the positive central or tail enclosure to the requested
/// function. Only apply a sign change after outward subtraction.
fn restore(
    (lo, hi): (Decimal, Decimal),
    tail: bool,
    neg: bool,
    complement: bool,
    w: usize,
) -> Option<(Decimal, Decimal)> {
    if tail && complement && !neg {
        return Some((lo, hi));
    }
    let mut down = Context::new(w).ok()?.with_rounding(Rounding::Floor);
    let mut up = down.with_rounding(Rounding::Ceiling);
    let (a, b) = if tail {
        let base = Decimal::from(if complement { 2 } else { 1 });
        (down.sub(&base, &hi), up.sub(&base, &lo))
    } else if !complement {
        (lo, hi)
    } else if neg {
        (down.add(&Decimal::ONE, &lo), up.add(&Decimal::ONE, &hi))
    } else {
        (down.sub(&Decimal::ONE, &hi), up.sub(&Decimal::ONE, &lo))
    };
    if !a.is_finite() || !b.is_finite() || a > b {
        return None;
    }
    Some(if neg && !complement { (-b, -a) } else { (a, b) })
}

/// Endpoint agreement alone cannot establish inexactness if the
/// rounded number itself is still inside the enclosure.
fn project(cx: &mut Context, lo: Decimal, hi: Decimal) -> Option<Decimal> {
    let mut work = *cx;
    work.clear_status();
    let a = work.round(&lo);
    let flags = work.clear_status();
    let b = work.round(&hi);
    if flags.contains(Status::INEXACT)
        && flags == work.status()
        && a.total_cmp(&b).is_eq()
        && (a < lo || a > hi)
    {
        cx.raise(flags);
        Some(a)
    } else {
        None
    }
}

/// The integer lower bound selects the series or continued fraction.
fn square_floor(z: &Endpoints, w: usize) -> Option<u64> {
    let Small(k) = z.0.discard(w as i64, false).0 else {
        return None;
    };
    u64::try_from(k).ok()
}

/// Bound the positive central value or its direct complementary tail.
fn positive(
    m: &Endpoints,
    z: Endpoints,
    s: i64,
    w: usize,
    square: u64,
) -> Option<((Decimal, Decimal), bool)> {
    let tail = square >= w.div_ceil(2) as u64;
    let factors = factor(m, &z, w, tail, square)?;
    Some((scaled_exp(z, factors, s, w)?, tail))
}

/// Build and project one enclosure, or ask for a finer grid.
fn attempt(cx: &mut Context, x: &Decimal, complement: bool, w: usize) -> Option<Decimal> {
    let s = x.adjusted().min(0);
    let (m, z) = argument(x, w, s);
    let square = square_floor(&z, w)?;
    if (!complement || x.neg) && square >= 3 * (cx.p as u64 + 2) {
        // erfc(|x|) < exp(−x²) < 10^(−p−2) since exp(3) > 10.
        return Some(saturated(cx, x.neg, complement));
    }
    let (values, tail) = positive(&m, z, s, w, square)?;
    let (lo, hi) = restore(values, tail, x.neg, complement, w)?;
    project(cx, lo, hi)
}

/// Project an open interval lying strictly inside half the smaller
/// neighboring spacing of the limiting value.
fn saturated(cx: &mut Context, neg: bool, complement: bool) -> Decimal {
    if complement {
        if neg {
            cx.near(&Decimal::from(2), true)
        } else {
            cx.extreme(false, false)
        }
    } else {
        cx.near(&Decimal::ONE.with_sign(neg), !neg)
    }
}

impl Context {
    /// Correctly round the Gaussian error function in the context's
    /// rounding mode. NaNs, infinities and zeros follow the usual rules.
    /// Other inputs need a finite destination precision. Refinement can
    /// use several times the working precision for intermediate products.
    /// If rounding or flags remain undecided at the workspace capacity,
    /// return a quiet NaN with [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal, Rounding};
    /// let mut cx = Context::new(6)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.erf_certified(&Decimal::ONE).to_string(), "0.842700");
    /// assert_eq!(cx.erfc_certified(&Decimal::from(10)).to_string(), "2.08848E-45");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn erf_certified(&mut self, x: &Decimal) -> Decimal {
        self.certified_gaussian(x, false)
    }

    /// Correctly round the complementary error function, evaluating small
    /// positive tails directly. See [`Self::erf_certified`] for refinement
    /// and workspace behavior.
    pub fn erfc_certified(&mut self, x: &Decimal) -> Decimal {
        self.certified_gaussian(x, true)
    }

    /// Deal with exact cases and strict cells before enclosing the result.
    fn certified_gaussian(&mut self, x: &Decimal, complement: bool) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_zero() {
            return if complement {
                self.round(&Decimal::ONE)
            } else {
                self.round(x)
            };
        }
        if x.is_infinite() {
            let value = if complement {
                Decimal::from(if x.neg { 2 } else { 0 })
            } else {
                Decimal::ONE.with_sign(x.neg)
            };
            return self.round(&value);
        }
        if !self.refinable() {
            return self.limit();
        }
        if complement && x.adjusted() < -(self.p as i64) - 2 {
            // 0 < erf(|x|) < 2|x|, strictly inside half either spacing.
            return self.near(&Decimal::ONE, !x.neg);
        }
        if x.cmp_mag(&Decimal::new(2, -9)).is_ge() {
            // 0 < erfc(|x|) < exp(−4·10¹⁸), below every possible Etiny.
            return saturated(self, x.neg, complement);
        }
        self.refine_gaussian(|cx, w| attempt(cx, x, complement, w))
    }

    /// Refine the directed forward enclosures until projection decides the
    /// result or the next working grid exceeds available capacity.
    fn refine_gaussian(
        &mut self,
        mut attempt: impl FnMut(&mut Self, usize) -> Option<Decimal>,
    ) -> Decimal {
        let mut w = self.p.saturating_add(24).min(Self::MAX_PRECISION);
        while grid_fits(w) {
            if let Some(answer) = attempt(self, w) {
                return answer;
            }
            let Some(next) = next_width(w, Self::MAX_PRECISION) else {
                break;
            };
            w = next;
        }
        self.limit()
    }
}

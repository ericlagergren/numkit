//! Normalized Fresnel integrals on a bounded real interval.

use crate::{Context, Decimal, DecimalOperand, Rounding, Status};

/// Supported digits in the destination.
const PRECISION: usize = 512;
/// Working digits, including those lost when terms cancel.
const WORK: usize = 1024;
/// Maximum number of paired power advances per evaluation.
const STEPS: u32 = 4096;

/// Directed bound for the magnitudes in one of the Taylor series.
/// Write z=πx²/2. Before integration the nth term is z^n/n!.
struct Side {
    /// Isolated working context.
    c: Context,
    /// Bound on |x|, the factor outside the sum.
    x: Decimal,
    /// Bound on z².
    square: Decimal,
    /// Bound on z^n/n!.
    power: Decimal,
    /// Bound on z^n/(n! (2n+1)).
    term: Decimal,
    /// Signed bound on the accumulated terms.
    sum: Decimal,
}

impl Side {
    /// Start at n=0 for C or n=1 for S.
    fn new(mut c: Context, x: &Decimal, sine: bool) -> Self {
        let x = c.round(x);
        let square = c.mul(&x, &x);
        let half_pi = c.frac_pi_2();
        let z = c.mul(&half_pi, &square);
        let square = c.mul(&z, &z);
        let (power, term) = if sine {
            let term = c.div(&z, &Decimal::from(3));
            (z, term)
        } else {
            (Decimal::ONE, Decimal::ONE)
        };
        Self {
            c,
            x,
            square,
            power,
            term,
            sum: Decimal::ZERO,
        }
    }

    /// Include a signed term, reversing the bound on subtraction.
    fn include(&mut self, other: &Self, negative: bool) {
        self.sum = if negative {
            self.c.sub(&self.sum, &other.term)
        } else {
            self.c.add(&self.sum, &self.term)
        };
    }

    /// Advance from degree n−2 to degree n of the trigonometric expansion.
    fn advance(&mut self, divisor: &Decimal, n: u32) {
        self.power = self.c.mul_div(&self.power, &self.square, divisor);
        self.term = self.c.div(&self.power, &Decimal::from(2 * n + 1));
    }
}

/// Bound the first term x or πx³/6 separately from its negative
/// correction. Keep the decimal exponent out of the cube.
fn leading(mut c: Context, x: &Decimal, sine: bool) -> Decimal {
    let mut u = c.round(&Context::mantissa(x));
    if sine {
        let square = c.mul(&u, &u);
        let cube = c.mul(&square, &u);
        let half_pi = c.frac_pi_2();
        u = c.mul_div(&cube, &half_pi, &Decimal::from(3));
        u.exp += 3 * x.adjusted();
    } else {
        u.exp += x.adjusted();
    }
    u
}

/// Once z² ≤ (n+1)(n+2), successive magnitudes decrease. The
/// alternating tail has the first omitted sign and is no larger.
fn bounds(x: &Decimal, sine: bool, p: usize) -> Option<(Decimal, Decimal, bool)> {
    let c = Context {
        p,
        ..Context::DEFAULT
    };
    let down = c.with_rounding(Rounding::Floor);
    let up = c.with_rounding(Rounding::Ceiling);
    if 4 * (x.adjusted() + 1) < -(p as i64 + 8) {
        // In each series the relative correction is below x^4. It
        // lies strictly below the last place of either leading bound.
        return Some((leading(down, x, sine), leading(up, x, sine), true));
    }
    let mut lo = Side::new(down, x, sine);
    let mut hi = Side::new(up, x, sine);
    let cutoff = hi.term.adjusted() - p as i64;
    let mut n = u32::from(sine);
    for k in 0..STEPS {
        let negative = k % 2 == 1;
        lo.include(&hi, negative);
        hi.include(&lo, negative);
        n += 2;
        let divisor = Decimal::from(n * (n - 1));
        lo.advance(&divisor, n);
        hi.advance(&divisor, n);
        if hi.term.adjusted() < cutoff && hi.square <= divisor {
            if negative {
                hi.sum = hi.c.add(&hi.sum, &hi.term);
            } else {
                lo.sum = lo.c.sub(&lo.sum, &hi.term);
            }
            // Resolve cancellation before multiplying two positive
            // intervals. If positivity is undecided, try more digits.
            if lo.sum <= Decimal::ZERO {
                return None;
            }
            let a = lo.c.mul(&lo.sum, &lo.x);
            let b = hi.c.mul(&hi.sum, &hi.x);
            return Some((a, b, false));
        }
    }
    None
}

impl Context {
    /// Normalized Fresnel integral C(x), the integral of cos(πt²/2)
    /// from zero to x. Preserves signed zeros and maps ±∞ to ±1/2.
    ///
    /// Nonzero finite arguments require |x| ≤ 16 and at most 512
    /// requested digits. Unresolved rounding or an exceeded limit
    /// returns NaN and signals [`Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Decimal};
    /// let mut cx = Context::new(10)?;
    /// assert_eq!(cx.fresnel_c(&Decimal::ONE).to_string(), "0.7798934004");
    /// assert_eq!(cx.fresnel_s(&Decimal::ONE).to_string(), "0.4382591474");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn fresnel_c(&mut self, x: &impl DecimalOperand) -> Decimal {
        self.fresnel(&x.as_decimal(), false)
    }

    /// Normalized Fresnel integral S(x), the integral of sin(πt²/2)
    /// from zero to x. Preserves signed zeros and maps ±∞ to ±1/2.
    /// The same work limits apply as for [`Self::fresnel_c`].
    pub fn fresnel_s(&mut self, x: &impl DecimalOperand) -> Decimal {
        self.fresnel(&x.as_decimal(), true)
    }

    /// Both integrals are odd. Work with positive magnitudes until the
    /// final rounding so floor and ceiling act on the signed endpoints.
    fn fresnel(&mut self, x: &Decimal, sine: bool) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_zero() {
            return self.round(x);
        }
        if x.is_infinite() {
            return self.round(&Decimal::new(5, 1).with_sign(x.neg));
        }
        let u = x.abs();
        if self.exact || self.p > PRECISION || u > Decimal::from(16) {
            return self.limit();
        }
        if sine && 3 * u.adjusted() + 4 < self.etiny() - 2 {
            // In this range 0 < S(u) < u³, far below one subnormal unit.
            return self.extreme(x.neg, false);
        }
        let mut p = self.p + 48;
        loop {
            if let Some((a, b, tiny)) = bounds(&u, sine, p) {
                let round = |magnitude: &Decimal| {
                    let mut out = *self;
                    out.clear_status();
                    let v = magnitude.clone().with_sign(x.neg);
                    let z = if tiny {
                        out.near(&v, !x.neg)
                    } else {
                        out.round(&v)
                    };
                    (z, out.status())
                };
                let (lo, flags) = round(&a);
                let (hi, other) = round(&b);
                if flags.contains(Status::INEXACT) && flags == other && lo.total_cmp(&hi).is_eq() {
                    // Establish inexactness, too. In the tiny path
                    // the magnitude is strictly below b and cannot
                    // cross the preceding working digit below a.
                    let y = lo.abs();
                    if y < a || y > b || (tiny && y == b) {
                        self.raise(flags);
                        return lo;
                    }
                }
            }
            if p == WORK {
                return self.limit();
            }
            p = (2 * p).min(WORK);
        }
    }
}

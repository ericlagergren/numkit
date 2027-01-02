//! Integer enclosures for positive constants. See docs/math/constants.md.

use num_integer::Integer;

use super::{certified_log, finer, work::pi_bounds};
use crate::{BigUint, Context, Decimal, coeff::ten};

/// Both endpoints are integers in units of 10^-places.
pub(super) struct Bounds {
    /// Lower bound, rounded down.
    pub(super) lo: BigUint,
    /// Upper bound, rounded up.
    pub(super) hi: BigUint,
}

/// Binary split of the factorial series. Return P = (a+1)...b and
/// P times the sum of a!/k! for a < k <= b.
pub(crate) fn exp_sum(a: usize, b: usize) -> (BigUint, BigUint) {
    if b - a == 1 {
        return (BigUint::from(b), BigUint::ONE);
    }
    let mid = a + (b - a) / 2;
    let (p, x) = exp_sum(a, mid);
    let (q, y) = exp_sum(mid, b);
    (p * &q, x * q + y)
}

/// For n >= 2 the omitted tail of e is below 1/n! by geometric
/// comparison. The last half of the factors alone exceed the scale.
pub(super) fn natural_base(places: usize) -> Bounds {
    let mut n = 4usize;
    while n / 2 * ((n / 2).ilog10() as usize) <= places {
        n *= 2;
    }
    let (factorial, sum) = exp_sum(0, n);
    let scale = ten(places);
    let lo = &scale * sum / factorial + scale;
    let hi = &lo + 2u8;
    Bounds { lo, hi }
}

impl Bounds {
    /// Start from an exact scaled integer.
    fn point(x: BigUint) -> Self {
        Self {
            lo: x.clone(),
            hi: x,
        }
    }

    /// Add an enclosure in the same units.
    fn add(&mut self, rhs: &Self) {
        self.lo += &rhs.lo;
        self.hi += &rhs.hi;
    }

    /// Multiply both endpoints by n/d with outward rounding.
    fn scaled(&self, n: u64, d: u64) -> Self {
        Self {
            lo: &self.lo * n / d,
            hi: (&self.hi * n + (d - 1)) / d,
        }
    }

    /// a' = n a / d, b' = (n b + a') / d.
    fn advance(&mut self, weighted: &mut Self, n: u64, d: u64) {
        *self = self.scaled(n, d);
        weighted.lo = (&weighted.lo * n + &self.lo) / d;
        weighted.hi = (&weighted.hi * n + &self.hi + (d - 1)) / d;
    }
}

/// Expand exp(n) Ein(n) as a positive series with harmonic weights.
pub(super) fn euler(places: usize) -> Bounds {
    let scale = ten(places);
    let n = 3 * places as u64;
    let mut a = Bounds::point(scale.clone());
    let mut b = Bounds::point(BigUint::ZERO);
    let mut den = Bounds::point(scale.clone());
    let mut num = Bounds::point(BigUint::ZERO);
    for k in 1..=3 * n {
        a.advance(&mut b, n, k);
        den.add(&a);
        num.add(&b);
    }
    // Each subsequent ratio is below 1/2, even with harmonic weights.
    den.hi += a.hi;
    num.hi += b.hi;
    let (log_lo, log_hi) = certified_log::bounds(&Decimal::from(n), places, false);
    // The omitted E1(n) is positive and below one unit.
    Bounds {
        lo: num.lo * &scale / den.hi - log_hi.magnitude() - 1u8,
        hi: (num.hi * scale).div_ceil(&den.lo) - log_lo.magnitude(),
    }
}

/// Integrate the geometric series in (1 - x²)/2 against −ln x on [0,1].
fn catalan(places: usize) -> Bounds {
    let scale = ten(places);
    let terms = scale.bits();
    let mut a = Bounds::point(scale >> 1u32);
    let mut b = Bounds::point(a.lo.clone());
    let mut sum = Bounds::point(a.lo.clone());
    for k in 1..terms {
        a.advance(&mut b, k, 2 * k + 1);
        sum.add(&b);
    }
    sum.hi += 1u8;
    sum
}

/// Alternating sum with exact term ratios less than one. Stop when
/// the lower bound of the first omitted magnitude reaches zero.
fn alternating(mut term: Bounds, step: impl Fn(&Bounds, u64) -> Bounds) -> Bounds {
    let mut sum = Bounds::point(BigUint::ZERO);
    let mut k = 0u64;
    while term.lo != BigUint::ZERO {
        if k.is_multiple_of(2) {
            sum.add(&term);
        } else {
            sum.lo -= &term.hi;
            sum.hi -= &term.lo;
        }
        term = step(&term, k);
        k += 1;
    }
    if k.is_multiple_of(2) {
        sum.hi += term.hi;
    } else {
        sum.lo -= term.hi;
    }
    sum
}

/// Apéry's alternating series, starting at 5/4 for k = 1.
fn apery(places: usize) -> Bounds {
    alternating(Bounds::point(ten(places) * 5u8 / 4u8), |term, i| {
        let k = i + 1;
        if k < 1_000_000 {
            return term.scaled(k.pow(3), 2 * (k + 1).pow(2) * (2 * k + 1));
        }
        let n = BigUint::from(k).pow(3);
        let d = BigUint::from(k + 1).pow(2) * (2 * k + 1) * 2u8;
        Bounds {
            lo: &term.lo * &n / &d,
            hi: (&term.hi * n).div_ceil(&d),
        }
    })
}

/// Enclose pi times a fraction in units of 10^-places.
pub(super) fn circle(places: usize, numerator: u64, denominator: u64) -> Bounds {
    let scale = ten(places);
    let bits = scale.bits() as usize;
    let (lo, hi) = pi_bounds(bits);
    Bounds {
        lo: (lo * &scale) >> bits,
        hi: ((hi * scale) >> bits) + 1u8,
    }
    .scaled(numerator, denominator)
}

impl Context {
    /// Natural logarithm of two, using [`Self::ln_certified`].
    pub fn ln_2(&mut self) -> Decimal {
        self.ln_certified(&Decimal::from(2))
    }

    /// Natural logarithm of ten, using [`Self::ln_certified`].
    pub fn ln_10(&mut self) -> Decimal {
        self.ln_certified(&Decimal::from(10))
    }

    /// Square root of two, following the context's rounding mode.
    pub fn sqrt_2(&mut self) -> Decimal {
        self.sqrt_round(&Decimal::from(2), self.rounding)
    }

    /// Golden ratio (1 + √5)/2, rounded once in the context.
    pub fn golden_ratio(&mut self) -> Decimal {
        self.constant(|p| {
            let scale = ten(p);
            let root = (&scale * &scale * 5u8).sqrt();
            let lo = (root + scale) >> 1u32;
            Bounds { hi: &lo + 1u8, lo }
        })
    }

    /// One turn in radians, rounded directly from an enclosure of 2π.
    pub fn tau(&mut self) -> Decimal {
        self.constant(|p| circle(p, 2, 1))
    }

    /// One quarter turn in radians, π/2.
    pub fn frac_pi_2(&mut self) -> Decimal {
        self.constant(|p| circle(p, 1, 2))
    }

    /// One eighth turn in radians, π/4.
    pub fn frac_pi_4(&mut self) -> Decimal {
        self.constant(|p| circle(p, 1, 4))
    }

    /// Euler–Mascheroni constant γ, the limit of Hₙ − ln n.
    ///
    /// The result is certified in the context's rounding mode. Working
    /// places grow until they decide the rounding and prove inexactness.
    /// Nobody has proved that γ is irrational. If it were a rounding
    /// boundary of the context, this would not end before memory runs out.
    /// No such value is known. An exact context gives a quiet NaN with
    /// [`crate::Status::INSUFFICIENT_STORAGE`].
    ///
    /// ```
    /// use numkit::{Context, Rounding};
    /// let mut cx = Context::new(8)?.with_rounding(Rounding::Floor);
    /// assert_eq!(cx.euler_gamma().to_string(), "0.57721566");
    /// # Ok::<(), numkit::InvalidContext>(())
    /// ```
    pub fn euler_gamma(&mut self) -> Decimal {
        self.constant(euler)
    }

    /// Catalan's constant G, the alternating sum of inverse odd squares.
    /// Rounding and refinement follow [`Self::euler_gamma`]. The
    /// irrationality of G is unproved as well.
    pub fn catalan(&mut self) -> Decimal {
        self.constant(catalan)
    }

    /// Apéry's constant ζ(3), the sum of reciprocal cubes.
    /// Rounding follows [`Self::euler_gamma`]. Apéry proved that ζ(3) is
    /// irrational, so the refinement always ends.
    pub fn apery(&mut self) -> Decimal {
        self.constant(apery)
    }

    /// Refine until the final representation and flags are determined.
    pub(super) fn constant(&mut self, enclose: impl Fn(usize) -> Bounds) -> Decimal {
        if !self.refinable() {
            return self.limit();
        }
        // Apéry's 5/4 seed needs two places. At one place the lower
        // bound for Euler's constant can also cross zero before subtraction.
        let mut places = self.p + 16;
        loop {
            let bounds = enclose(places);
            let endpoint = |n: BigUint| Decimal::raw(false, n.into(), -(places as i64));
            let lo = endpoint(bounds.lo);
            let hi = endpoint(bounds.hi);
            let mut left = *self;
            let mut right = *self;
            left.clear_status();
            right.clear_status();
            let a = left.round(&lo);
            let b = right.round(&hi);
            // The irrationality of γ and G is unknown. Verify that
            // the rounded result is strictly outside the enclosure.
            if a.total_cmp(&b).is_eq() && left.status() == right.status() && (a < lo || a > hi) {
                self.raise(left.status());
                return a;
            }
            let Some(next) = finer(places) else {
                return self.limit();
            };
            places = next;
        }
    }
}

//! Trigonometric functions and argument reduction in radians.

use num_integer::Integer;
use num_traits::Signed;

use super::{Work, finer};
use crate::{
    BigInt, BigUint, Context, Decimal, Operand, Small, Status,
    coeff::{fits, ten},
    elementary::{
        Trig as Component,
        approx::{Arg, Inverse, Op},
    },
};

mod certified;
mod half_turn;

/// A large radian argument reduced once for all three functions.
pub(crate) struct Reduced {
    /// Fractional digits, independent of the argument's exponent.
    places: usize,
    /// Signed sine in units of 10^-places.
    sin: BigInt,
    /// Signed cosine in units of 10^-places.
    cos: BigInt,
}

impl Reduced {
    /// Fractional digits of the workspace for a target precision.
    pub(super) fn places(precision: usize) -> Option<usize> {
        Some(precision.checked_add(160)?.max(256))
    }

    /// Preserve ample relative precision even after cancellation near an axis.
    pub(crate) fn new(neg: bool, coeff: &BigUint, exp: i64, precision: usize) -> Option<Self> {
        let places = Self::places(precision)?;
        let (q, offset) = super::phase::reduce(coeff, exp, places)?;
        let work = Work::new(places);
        let r = work.mul(&work.rescaled(&offset, places), &(work.pi() >> 1usize));
        let (sin, cos) = work.quadrant(&r, q);
        let sin = work.integer(&sin, places);
        Some(Self {
            places,
            sin: if neg { -sin } else { sin },
            cos: work.integer(&cos, places),
        })
    }

    /// Bound both components in absolute working units. The reduced phase
    /// loses <2 units including any input truncation, and pi is accurate
    /// to a few units. On |r| < 0.8 the Taylor recurrences contract by <1/2 and
    /// cost <8 units per term including
    /// truncating r^2. Each series stops in <= places+2 steps (after
    /// the first two terms each ratio is <1/10). Sine and cosine are
    /// 1-Lipschitz. The bound of 200 units per place covers all of them.
    fn bounds(&self, op: Component) -> Option<(BigInt, BigInt)> {
        let e = 10_000_000_000u64.max(200 * (self.places as u64 + 2));
        match op {
            Component::Sin => Some((&self.sin - e, &self.sin + e)),
            Component::Cos => Some((&self.cos - e, &self.cos + e)),
            Component::Tan => {
                let s = self.sin.abs();
                let c = self.cos.abs();
                if s <= e.into() || c <= e.into() {
                    return None;
                }
                let unit = BigInt::from(ten(self.places));
                let lo = ((&s - e) * &unit).div_floor(&(&c + e));
                let hi = ((s + e) * unit).div_ceil(&(c - e));
                Some(if self.sin.sign() == self.cos.sign() {
                    (lo, hi)
                } else {
                    (-hi, -lo)
                })
            }
        }
    }

    /// Round as `decide` for fixed-width formats. Uncertainty raises
    /// [`Status::INSUFFICIENT_STORAGE`].
    pub(crate) fn round(&self, ctx: &mut Context, op: Component) -> Decimal {
        self.decide(ctx, op).unwrap_or_else(|| ctx.limit())
    }

    /// Round both endpoints with fresh flags. Reject any uncertainty in
    /// sign, last digit, quantum or status. Never leak speculative flags.
    pub(super) fn decide(&self, ctx: &mut Context, op: Component) -> Option<Decimal> {
        let (lo, hi) = self.bounds(op)?;
        let decimal = |v: BigInt| {
            let mut z = Decimal::from(v);
            z.exp = -(self.places as i64);
            z
        };
        ctx.enclosed(decimal(lo), decimal(hi), false)
    }
}

impl Work {
    /// Evaluate an inverse function of a finite operand in its domain, or
    /// the arctangent of an infinity.
    pub(super) fn arc(&self, x: &Decimal, kind: Trig) -> BigInt {
        let half = || self.pi() >> 1usize;
        let mut angle = if kind == Trig::Atan {
            if x.is_infinite() || x.adjusted() > self.places as i64 {
                half()
            } else {
                self.atan_pos(&self.fixed(&x.abs()))
            }
        } else {
            let t = self.fixed(&x.abs());
            let b = self.sqrt(&(self.one() - self.mul(&t, &t)));
            if b == BigInt::ZERO {
                half()
            } else {
                self.atan_pos(&self.div(&t, &b))
            }
        };
        if x.neg {
            angle = -angle;
        }
        if kind == Trig::Acos {
            half() - angle
        } else {
            angle
        }
    }
}

/// Dispatch shared argument checks and reduction by function.
#[derive(Copy, Clone, Debug, PartialEq)]
pub(super) enum Trig {
    /// Sine.
    Sin,
    /// Cosine.
    Cos,
    /// Tangent.
    Tan,
    /// Inverse sine.
    Asin,
    /// Inverse cosine.
    Acos,
    /// Inverse tangent.
    Atan,
}

impl Context {
    /// The circle constant at the configured precision.
    ///
    /// The general path starts with 32 guard places. An exact context or
    /// unresolved rounding within working precision and storage capacity
    /// signals [`crate::Status::INSUFFICIENT_STORAGE`].
    pub fn pi(&mut self) -> Decimal {
        if let Some(z) = self.quick(Some(Op::Pi), false) {
            return z;
        }
        self.refined(0, false, |w| (w.decimal(&w.pi()), 0))
    }

    /// Sine of an angle in radians. See [`Self::sin_certified`] for a
    /// directed check in the destination rounding mode.
    pub fn sin(&mut self, x: &impl Operand) -> Decimal {
        self.trig::<true>(&x.as_decimal(), Trig::Sin)
    }

    /// Cosine of an angle in radians. See [`Self::cos_certified`] for a
    /// directed check in the destination rounding mode.
    pub fn cos(&mut self, x: &impl Operand) -> Decimal {
        self.trig::<true>(&x.as_decimal(), Trig::Cos)
    }

    /// Tangent of an angle in radians. See [`Self::tan_certified`] for a
    /// directed check in the destination rounding mode.
    pub fn tan(&mut self, x: &impl Operand) -> Decimal {
        self.trig::<true>(&x.as_decimal(), Trig::Tan)
    }

    /// Sine and cosine in radians with the conditions of both calls.
    /// See [`Self::sin_cos_certified`] for joint certification.
    pub fn sin_cos(&mut self, x: &impl Operand) -> (Decimal, Decimal) {
        let x = x.as_decimal();
        if x.is_finite() && !x.is_zero() && x.adjusted() >= 1024 {
            let pair = self.reduce_at(&x, self.p);
            return (
                self.large_angle(&x, Component::Sin, pair.as_ref()),
                self.large_angle(&x, Component::Cos, pair.as_ref()),
            );
        }
        if let Some(pair) = self.shared_angle(&x) {
            return pair;
        }
        (
            self.trig::<true>(&x, Trig::Sin),
            self.trig::<true>(&x, Trig::Cos),
        )
    }

    /// Evaluate both functions once and round them separately. None leaves
    /// special values, tiny and long operands to [`Self::trig`].
    fn shared_angle(&mut self, x: &Decimal) -> Option<(Decimal, Decimal)> {
        if self.exact || !x.is_finite() || x.is_zero() || x.adjusted() < -(self.p as i64) - 4 {
            return None;
        }
        if self.p <= 70 {
            return self.quick_pair(Arg::new(x)?);
        }
        if self.is_long(x) {
            return None;
        }
        let w = Work::new(self.places(Self::angle_places(x))?);
        let (s, c) = w.sin_cos(&w.fixed(x));
        let mut finish = |v, kind| {
            let v = w.decimal(&v);
            if self.resolved(&v, 0, false) {
                self.approximate(v, false)
            } else {
                self.trig::<true>(x, kind)
            }
        };
        Some((finish(s, Trig::Sin), finish(c, Trig::Cos)))
    }

    /// Extra places to reduce an angle in radians.
    fn angle_places(x: &Decimal) -> usize {
        let adj = x.adjusted();
        let full = adj.unsigned_abs().saturating_add(x.precision() as u64);
        // A small argument loses its leading zeros, and its correction lies
        // twice as many digits further down.
        let zeros = 3 * (-adj).max(0) as u64;
        usize::try_from((adj.max(0) as u64 + zeros).min(full)).unwrap_or(usize::MAX)
    }

    /// Reduce first, so that the series do not carry the integer digits.
    /// Double the precision after the given first reduction until an
    /// enclosure decides the rounding of the irrational result.
    fn large_angle(&mut self, x: &Decimal, op: Component, first: Option<&Reduced>) -> Decimal {
        if let Some(z) = first.and_then(|pair| pair.decide(self, op)) {
            return z;
        }
        if self.exact || !self.reducible(x) {
            return self.limit();
        }
        let mut precision = self.p;
        while let Some(next) = finer(precision) {
            precision = next;
            if let Some(z) = self
                .reduce_at(x, precision)
                .and_then(|pair| pair.decide(self, op))
            {
                return z;
            }
        }
        self.limit()
    }

    /// Check the space for integer and fractional digits before
    /// constructing the reciprocal. None can also mean that the places do
    /// not determine the quadrant.
    pub(super) fn reduce_at(&self, x: &Decimal, precision: usize) -> Option<Reduced> {
        let places = Reduced::places(precision)?;
        if self.exact || !fits(places as u64 + x.adjusted().max(0) as u64) {
            return None;
        }
        // Truncation here contributes less than 10^-8 phase units.
        let cut = (-x.exp - places as i64 - 8).max(0);
        if cut >= x.precision() as i64 {
            return None;
        }
        let coeff = x.coeff.discard(cut, false).0;
        Reduced::new(x.neg, &coeff.big(), x.exp + cut, precision)
    }

    /// Inverse sine in radians. See [`Self::asin_certified`] for a
    /// directed check in the destination rounding mode.
    pub fn asin(&mut self, x: &impl Operand) -> Decimal {
        self.trig::<false>(&x.as_decimal(), Trig::Asin)
    }

    /// Inverse cosine in radians. See [`Self::acos_certified`] for a
    /// directed check in the destination rounding mode.
    pub fn acos(&mut self, x: &impl Operand) -> Decimal {
        self.trig::<false>(&x.as_decimal(), Trig::Acos)
    }

    /// Inverse tangent in radians. See [`Self::atan_certified`] for a
    /// directed enclosure check in the destination rounding mode.
    pub fn atan(&mut self, x: &impl Operand) -> Decimal {
        self.trig::<false>(&x.as_decimal(), Trig::Atan)
    }

    /// Handle special values and choose enough places for argument reduction.
    fn trig<const DIRECT: bool>(&mut self, x: &Decimal, kind: Trig) -> Decimal {
        if let Some(n) = self.nan(&[x]) {
            return n;
        }
        if x.is_infinite() && kind != Trig::Atan {
            return self.invalid();
        }
        if matches!(kind, Trig::Asin | Trig::Acos) && x.abs() > Decimal::ONE {
            return self.invalid();
        }
        if kind == Trig::Acos && *x == Decimal::ONE {
            return Decimal::ZERO;
        }
        if x.is_zero() && kind != Trig::Acos {
            return if kind == Trig::Cos {
                Decimal::ONE
            } else {
                x.clone()
            };
        }
        let adj = x.adjusted();
        if DIRECT && adj >= 1024 {
            let op = match kind {
                Trig::Sin => Component::Sin,
                Trig::Cos => Component::Cos,
                _ => Component::Tan,
            };
            let pair = self.reduce_at(x, self.p);
            return self.large_angle(x, op, pair.as_ref());
        }
        // For tiny x, |f(x) - x| < |x|^3 for these odd functions.
        // Only substitute a signed sticky tail if that bound lies below
        // the input quantum. A long mantissa can straddle a boundary.
        let below_quantum = 3 * (adj + 1) <= x.exp;
        if adj < -(self.p as i64) - 4 && kind != Trig::Acos && (kind == Trig::Cos || below_quantum)
        {
            // The first correction is too small to affect the retained digits
            // except at a boundary. Retain its sign for directed rounding.
            let base = if kind == Trig::Cos {
                Decimal::ONE
            } else {
                x.clone()
            };
            let neg = match kind {
                Trig::Cos => true,
                Trig::Sin | Trig::Atan => !x.neg,
                _ => x.neg,
            };
            let eps = Decimal::raw(
                neg,
                Small(1),
                base.exp.min(base.adjusted() - self.p as i64) - 4,
            );
            return self.add(&base, &eps);
        }
        let op = Arg::new(x).map(|x| match kind {
            Trig::Sin => Op::Radians(Component::Sin, x),
            Trig::Cos => Op::Radians(Component::Cos, x),
            Trig::Tan => Op::Radians(Component::Tan, x),
            Trig::Asin => Op::Inverse(Inverse::Asin, x),
            Trig::Acos => Op::Inverse(Inverse::Acos, x),
            Trig::Atan => Op::Inverse(Inverse::Atan, x),
        });
        if x.is_finite()
            && x.abs() != Decimal::ONE
            && let Some(z) = self.quick(op, false)
        {
            return z;
        }
        if let Some(z) = self.long_trig::<DIRECT>(x, kind) {
            return z;
        }
        // The inverse functions lose the leading zeros in the same way.
        let zeros = 3 * (-adj).max(0) as u64;
        let near = if matches!(kind, Trig::Asin | Trig::Acos) {
            Self::near_one(x)
        } else {
            0
        };
        let extra = match kind {
            Trig::Sin | Trig::Cos | Trig::Tan => Self::angle_places(x) as u64,
            Trig::Asin | Trig::Acos => {
                let full = x.precision() as u64 + (-adj).max(0).min(self.p as i64 + 5) as u64;
                (zeros + near as u64).min(full)
            }
            Trig::Atan => {
                let digits = if below_quantum {
                    0
                } else {
                    x.precision() as u64
                };
                zeros.min((-adj).max(0) as u64 + digits)
            }
        };
        let extra = usize::try_from(extra).unwrap_or(usize::MAX);
        // Every result is transcendental after the special values above.
        self.refined(extra, false, |w| match kind {
            Trig::Sin | Trig::Cos | Trig::Tan if DIRECT => {
                let (s, c) = w.sin_cos(&w.fixed(x));
                if kind == Trig::Cos {
                    (w.decimal(&c), 0)
                } else if kind == Trig::Sin {
                    (w.decimal(&s), 0)
                } else if c == BigInt::ZERO {
                    // Too close to a pole for this workspace.
                    (Decimal::ZERO, 0)
                } else {
                    // An error of one unit in the cosine changes the
                    // quotient by the square of the tangent.
                    let v = w.decimal(&w.div(&s, &c));
                    let lost = 2 * (v.adjusted() + 1).max(0) as usize;
                    (v, lost)
                }
            }
            // The complement 1-|x| loses at most `near` digits, and its
            // root half as many again.
            Trig::Asin | Trig::Acos => (w.decimal(&w.arc(x, kind)), near),
            _ => (w.decimal(&w.arc(x, kind)), 0),
        })
    }

    /// Returns the angle of the point `(x, y)` in radians.
    ///
    /// The arguments follow the `atan2(y, x)` convention. The sign
    /// of `y` distinguishes the two sides of the negative real
    /// axis, even when `y` is zero. See [`Self::atan2_certified`] for
    /// a directed check in the destination rounding mode.
    pub fn atan2(&mut self, y: &impl Operand, x: &impl Operand) -> Decimal {
        self.polar_angle(&y.as_decimal(), &x.as_decimal())
    }

    /// Choose a quadrant before reducing the ratio to a nonnegative argument.
    fn polar_angle(&mut self, y: &Decimal, x: &Decimal) -> Decimal {
        if let Some(n) = self.nan(&[y, x]) {
            return n;
        }
        if (y.is_zero() || x.is_infinite() && !y.is_infinite()) && !x.neg {
            return Decimal::ZERO.with_sign(y.neg);
        }
        if y.is_finite() && x.is_finite() && !x.is_zero() && !y.is_zero() {
            let args = Arg::new(y).zip(Arg::new(x));
            if let Some(z) = self.quick(args.map(|(y, x)| Op::Polar(y, x)), false) {
                return z;
            }
        }
        // A small ratio in the first quadrant needs its leading zeros on
        // top of the working precision. Smaller ones take the quotient path.
        let gap = if x.neg || !x.is_finite() || !y.is_finite() || x.is_zero() || y.is_zero() {
            0
        } else {
            (x.adjusted() - y.adjusted() + 1).max(0)
        };
        // The rounded quotient t has the direction of atan(t) only if t^2/3 is
        // below the relative distance of an inexact t from a boundary. That
        // distance shrinks with the digits of the operands, which therefore
        // bound the gap otherwise.
        let long = y.precision().max(self.p + 1 + x.precision()) as i64;
        let decided = 2 * (gap - 2) >= long;
        let extra = if gap > self.p as i64 + 33 && decided {
            0
        } else {
            gap as usize
        };
        let Some(mut places) = self.places(extra) else {
            return self.limit();
        };
        loop {
            let w = Work::new(places);
            let pi = w.pi();
            let a = if y.is_zero() || x.is_infinite() && !y.is_infinite() {
                pi
            } else if x.is_zero() || y.is_infinite() && !x.is_infinite() {
                pi / 2
            } else {
                let t = if x.is_infinite() && y.is_infinite() {
                    &pi / 4
                } else {
                    let mut c = Self {
                        p: w.places,
                        ..Self::DEFAULT
                    };
                    let ratio = c.div(&y.abs(), &x.abs());
                    if ratio.adjusted() > w.places as i64 || ratio.is_infinite() {
                        &pi / 2
                    } else if ratio.adjusted() < -(w.places as i64) && !x.neg {
                        if c.status().contains(Status::INEXACT) {
                            return self.div(y, x);
                        }
                        return self.atan(&ratio.with_sign(y.neg));
                    } else {
                        w.atan_pos(&w.fixed(&ratio))
                    }
                };
                if x.neg { pi - t } else { t }
            };
            let v = w.decimal(&a).with_sign(y.neg);
            if self.resolved(&v, 0, false) {
                return self.approximate(v, false);
            }
            let Some(next) = finer(places) else {
                return self.limit();
            };
            places = next;
        }
    }
}

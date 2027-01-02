//! Arithmetic on coefficients of at most 70 digits in four limbs.
//!
//! These functions put the kernels and tables of the 256-bit interchange
//! formats behind [`Context`], whose precision is chosen at runtime. An
//! exact sum, product or scaled dividend has at most 143 digits and fits
//! eight limbs, so that only the rounded coefficient can need the heap.
//!
//! None stands for an operand or a precision that is too long, for a zero
//! operand and for a result next to the exponent limits. The callers then
//! use the general path, which gives the same results and flags.
#![expect(
    clippy::indexing_slicing,
    reason = "each table index is bounded by the digit counts, as documented at its use"
)]

use core::cmp::Ordering;

use crate::{
    Context, Decimal, Rounding, Status,
    bounded::compact::{POW10, compact_digits},
    coeff::Coeff::{self, Large, Small},
    decimal::arithmetic::assign,
    interchange::{
        double,
        quad::{CUT, FAR, FIRST, TEN, increments},
    },
    limbs::{self, accumulate, digits, is_zero, less, mul_wide, split, split_far, unscale},
};

/// A coefficient of at most 70 digits.
type Quad = [u64; 4];
/// Low and high halves of an exact intermediate.
type Pair = (Quad, Quad);

/// Longest coefficient.
const LONGEST: usize = 70;
/// Longest intermediate. [`digits`] compares it with the next power, which
/// must be in [`TEN`].
const EXACT: usize = 2 * LONGEST + 2;
const _: () = assert!(TEN.len() >= EXACT + 2);
/// Longest coefficient of the arithmetic in two limbs.
const PAIR: usize = 38;

/// Additional powers of ten for two-limb products. Smaller cuts can reuse
/// the decimal128 factors, even when they need two corrections.
const PRODUCT_CUTS: [limbs::Reciprocal<2>; PAIR + 1 - double::CUT.len()] = {
    let mut table = [double::CUT[0]; PAIR + 1 - double::CUT.len()];
    // Three divisors, and twice the precision limit, fit two limbs.
    assert!(POW10[PAIR] <= u128::MAX / 3);
    let mut k = double::CUT.len();
    while k <= PAIR {
        let d = POW10[k];
        let shift = d.ilog2();
        let scale = 1u128 << shift;
        assert!(d / 2 < scale && scale < d);
        let divisor = limbs::unpair(d);
        let numerator = ([0; 2], limbs::unpair(scale));
        let factor = limbs::divide(numerator, divisor).quotient;
        // Verify factor = floor(2^(128 + shift) / d).
        let (rest, borrow) = limbs::sub_pair(numerator, &limbs::mul(factor, divisor));
        assert!(!borrow && is_zero(&rest.1) && limbs::pair(rest.0) < d);
        table[k - double::CUT.len()] = limbs::Reciprocal {
            divisor,
            factor,
            shift,
        };
        k += 1;
    }
    table
};

/// Divide M by d = 10^k for 1 <= k <= 38 and a quotient below 10^38.
///
/// Write W = 2^128, u = 2^shift, n = floor(M/u), c = floor(Wu/d).
/// Since d/2 < u < d and M < d * 10^38, n < 2 * 10^38 < W.
/// The estimate before its final floor falls short by less than
/// u/d + n/W < 2. The integer estimate is therefore at most two low.
/// The residual is below 3d < W, so its low half is the entire residual.
#[inline]
fn split_product(m: limbs::Pair<2>, t: &limbs::Reciprocal<2>) -> ([u64; 2], [u64; 2]) {
    let (lo, hi) = m;
    let n = limbs::shift_right(lo, hi, t.shift);
    let mut q = limbs::pair(limbs::mul(n, t.factor).1);
    let d = limbs::pair(t.divisor);
    let mut rem = limbs::pair(lo).wrapping_sub(q.wrapping_mul(d));
    for _ in 0..2 {
        let correct = rem >= d;
        rem -= if correct { d } else { 0 };
        q += u128::from(correct);
    }
    (limbs::unpair(q), limbs::unpair(rem))
}

/// Store a magnitude inline if it fits.
#[inline]
fn store(m: &Pair) -> Coeff {
    let [a, b, c, d] = m.0;
    if c | d == 0 && is_zero(&m.1) {
        Small(u128::from(b) << 64 | u128::from(a))
    } else {
        let mut words = [0; 8];
        words[..4].copy_from_slice(&m.0);
        words[4..].copy_from_slice(&m.1);
        crate::coeff::leaf(&words)
    }
}

/// Read a magnitude of at most 512 bits.
#[inline]
fn load(words: &[u64]) -> Option<Pair> {
    if words.len() > 9 {
        return None;
    }
    let mut m = ([0; 4], [0; 4]);
    for &word in words.iter().rev() {
        let (lo, carry) = limbs::scale(m.0, crate::DecimalUint::RADIX, word);
        let (hi, overflow) = limbs::scale(m.1, crate::DecimalUint::RADIX, carry);
        if overflow != 0 {
            return None;
        }
        m = (lo, hi);
    }
    Some(m)
}

/// Drop between one and 139 places, leaving at most 70 digits. Return the
/// quotient, whether the discarded part is nonzero, and its order relative
/// to one half.
#[inline]
fn cut(m: Pair, places: usize) -> (Quad, bool, Ordering) {
    let divisor = &TEN[places];
    let (q, rem) = if let Some(t) = CUT.get(places) {
        let (q, rem) = split(m, t);
        (q, (rem, [0; 4]))
    } else {
        split_far(m, &FAR[places - FIRST], divisor)
    };
    if is_zero(&rem.0) && is_zero(&rem.1) {
        return (q, false, Ordering::Less);
    }
    let (lo, carry) = limbs::double(rem.0, false);
    let twice = (lo, limbs::double(rem.1, carry).0);
    let side = if less(twice, divisor) {
        Ordering::Less
    } else if twice == *divisor {
        Ordering::Equal
    } else {
        Ordering::Greater
    };
    (q, true, side)
}

/// Remove at most the given number of trailing zeros and return the count.
fn strip(q: &mut Quad, limit: usize) -> usize {
    let mut count = 0;
    // Each decimal zero needs a factor of two, which rules out most values.
    let mut take = |step: usize| {
        let Some(low) = q.iter().position(|&x| x != 0) else {
            return false;
        };
        let twos = 64 * low + q[low].trailing_zeros() as usize;
        if step > twos || step > limit - count {
            return false;
        }
        let (z, rem) = unscale(*q, limbs::TEN[step], 0);
        if rem == 0 {
            *q = z;
            count += step;
        }
        rem == 0
    };
    while take(16) {}
    for step in [8, 4, 2, 1] {
        take(step);
    }
    count
}

impl Coeff {
    /// Limbs of a coefficient of at most 70 digits.
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn quad(&self) -> Option<Quad> {
        match self {
            Small(n) => Some([*n as u64, (n >> 64) as u64, 0, 0]),
            // Four decimal words cover up to 76 digits.
            Large(n) if n.len() > 4 => None,
            Large(n) => {
                let m = load(n)?;
                less(m, &TEN[LONGEST]).then_some(m.0)
            }
        }
    }

    /// Multiply by a power of ten in limbs.
    pub(crate) fn scale_limbs(&self, n: usize) -> Option<Self> {
        if n > EXACT - LONGEST {
            return None;
        }
        Some(store(&mul_wide(self.quad()?, &TEN[n])))
    }

    /// As [`Self::discard_known`] without a sticky digit, in limbs.
    pub(crate) fn cut_limbs(&self, places: usize, len: usize) -> Option<(Self, bool, Ordering)> {
        if places == 0 || places >= 2 * LONGEST || len > EXACT || len > places + LONGEST {
            return None;
        }
        let m = match self {
            Small(_) => (self.quad()?, [0; 4]),
            Large(n) => load(n)?,
        };
        let (q, lost, side) = cut(m, places);
        Some((store(&(q, [0; 4])), lost, side))
    }
}

/// A nonzero exact operand of at most 140 digits.
struct Term {
    /// Sign.
    neg: bool,
    /// Exponent.
    exp: i64,
    /// Magnitude.
    m: Pair,
}

impl Term {
    /// Read a finite number.
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn new(x: &Decimal) -> Option<Self> {
        let m = x.coeff.quad()?;
        (!is_zero(&m)).then_some(Self {
            neg: x.neg,
            exp: x.exp,
            m: (m, [0; 4]),
        })
    }

    /// Multiply finite numbers exactly.
    #[cfg_attr(not(debug_assertions), inline(always))]
    fn product(x: &Decimal, y: &Decimal) -> Option<Self> {
        let (a, b) = (Self::new(x)?, Self::new(y)?);
        Some(Self {
            neg: a.neg ^ b.neg,
            exp: a.exp + b.exp,
            m: limbs::mul(a.m.0, b.m.0),
        })
    }
}

/// A nonzero coefficient that fits decimal128, regardless of the context precision.
#[inline]
fn pair_factor(x: &Decimal) -> Option<[u64; 2]> {
    let Small(n) = x.coeff else {
        return None;
    };
    (n != 0 && n < POW10[double::DIGITS]).then_some(limbs::unpair(n))
}

impl Context {
    /// Whether every rounded coefficient fits four limbs.
    #[inline]
    const fn short(&self) -> bool {
        self.p <= LONGEST && !self.exact
    }

    /// Round a nonzero magnitude of at most 143 digits. A sticky tail
    /// requires more digits than the precision.
    #[inline]
    fn seal(&mut self, neg: bool, m: Pair, exp: i64, sticky: bool) -> Option<Decimal> {
        let len = digits(m, TEN);
        let places = len.saturating_sub(self.p);
        let adjusted = exp + len as i64 - 1;
        let mut exp = exp + places as i64;
        // Leave subnormal results, overflow and clamping to the general
        // path. A carry can still add one to both exponents.
        if adjusted < self.emin
            || adjusted >= self.emax
            || exp >= self.etop()
            || places >= 2 * LONGEST
            || (sticky && places == 0)
        {
            return None;
        }
        let mut q = m.0;
        if places > 0 {
            let (z, lost, side) = cut(m, places);
            q = z;
            self.flags |= Status::ROUNDED;
            if lost || sticky {
                self.flags |= Status::INEXACT;
                // A tail below the last digit breaks a tie.
                let tie = side == Ordering::Equal && !sticky;
                let up = increments(neg, &q, side == Ordering::Less, tie, self.rounding);
                q = limbs::add(q, [0; 4], up).0;
                if q == TEN[self.p].0 {
                    q = TEN[self.p - 1].0;
                    exp += 1;
                }
            }
        }
        Some(Decimal::raw(neg, store(&(q, [0; 4])), exp))
    }

    /// Add two nonzero numbers and round once.
    #[inline]
    fn combine(&mut self, x: Term, y: Term) -> Option<Decimal> {
        // u has the larger exponent.
        let (u, mut v) = if x.exp >= y.exp { (x, y) } else { (y, x) };
        let mut m = u.m;
        if u.exp > v.exp {
            let len = digits(m, TEN) as i64;
            let top = u.exp + len - 1;
            // Two places below the last significant digit, the other
            // operand only contributes its sign, as in the general path.
            let guard = u.exp.min(top - self.p as i64 - 1) - 1;
            if v.exp < guard && v.exp + (digits(v.m, TEN) as i64) - 1 < guard {
                v.m = (limbs::word(1), [0; 4]);
                v.exp = guard;
            }
            let gap = u.exp - v.exp;
            if len + gap > EXACT as i64 {
                return None;
            }
            m = if gap <= 19 {
                let (lo, c) = limbs::scale(m.0, limbs::TEN[gap as usize], 0);
                (lo, limbs::scale(m.1, limbs::TEN[gap as usize], c).0)
            } else if is_zero(&m.1) {
                mul_wide(m.0, &TEN[gap as usize])
            } else {
                // More than 77 digits leave at most 65 for the power.
                mul_wide(TEN[gap as usize].0, &m)
            };
        }
        let (lo, hi, negative) = accumulate(m, v.m, u.neg != v.neg);
        if is_zero(&lo) && is_zero(&hi) {
            let zero = Decimal::raw(self.rounding == Rounding::Floor, Small(0), v.exp);
            return Some(self.finish(zero, false));
        }
        self.seal(u.neg != negative, (lo, hi), v.exp, false)
    }

    /// Add finite numbers, taking the sign of y as given.
    pub(crate) fn sum_limbs(&mut self, x: &Decimal, y: &Decimal, neg: bool) -> Option<Decimal> {
        if !self.short() {
            return None;
        }
        let y = Term {
            neg,
            ..Term::new(y)?
        };
        self.combine(Term::new(x)?, y)
    }

    /// Compute a × b + c for finite numbers with a single rounding.
    pub(crate) fn fused_limbs(&mut self, a: &Decimal, b: &Decimal, c: &Decimal) -> Option<Decimal> {
        if !self.short() {
            return None;
        }
        if let Some(z) = self.fused_pair(a, b, c, None, false) {
            return Some(z);
        }
        self.combine(Term::product(a, b)?, Term::new(c)?)
    }

    /// Compute a × b + c × d or a × b - c × d for finite numbers with a
    /// single rounding.
    pub(crate) fn products_limbs(
        &mut self,
        [a, b, c, d]: [&Decimal; 4],
        subtract: bool,
    ) -> Option<Decimal> {
        if !self.short() {
            return None;
        }
        if let Some(z) = self.fused_pair(a, b, c, Some(d), subtract) {
            return Some(z);
        }
        let mut y = Term::product(c, d)?;
        y.neg ^= subtract;
        self.combine(Term::product(a, b)?, y)
    }

    /// Reuse decimal128 alignment and multiply in two limbs at precision 34.
    /// With at most 70 digits in the aligned sum, a single cut suffices.
    /// The fourth operand is absent for FMA.
    #[inline]
    fn fused_pair(
        &mut self,
        a: &Decimal,
        b: &Decimal,
        c: &Decimal,
        d: Option<&Decimal>,
        subtract: bool,
    ) -> Option<Decimal> {
        if self.p != double::DIGITS || self.exact {
            return None;
        }
        let (x, y, z) = (pair_factor(a)?, pair_factor(b)?, pair_factor(c)?);
        let second = match d {
            Some(d) => (
                c.neg ^ d.neg ^ subtract,
                limbs::mul(z, pair_factor(d)?),
                c.exp + d.exp,
            ),
            None => (c.neg, (z, [0; 2]), c.exp),
        };
        let first = (a.neg ^ b.neg, limbs::mul(x, y), a.exp + b.exp);
        let (neg, m, exp) = double::sum(first, second, d.is_none());
        self.seal_fused_pair(neg, m, exp)
    }

    /// Round an aligned sum under the runtime exponent limits. A result
    /// outside the fast path leaves the status flags untouched.
    #[inline]
    fn seal_fused_pair(&mut self, neg: bool, m: limbs::Pair<2>, exp: i64) -> Option<Decimal> {
        use double::{CUT, DIGITS, TEN};
        let len = digits(m, TEN);
        if len == 0 {
            let zero = Decimal::raw(self.rounding == Rounding::Floor, Small(0), exp);
            return Some(self.finish(zero, false));
        }
        let places = len.saturating_sub(DIGITS);
        let adjusted = exp + len as i64 - 1;
        let mut exp = exp + places as i64;
        // The general path handles tininess, overflow and clamping. Leave
        // room for rounding to carry into the next decade.
        if adjusted < self.emin || adjusted >= self.emax || exp >= self.etop() {
            return None;
        }
        let mut q = m.0;
        if places > 0 {
            // The aligned sum has at most 2 * DIGITS + 2 digits.
            let t = &CUT[places];
            let (z, rem) = split(m, t);
            let lost = !is_zero(&rem);
            self.flags |= Status::ROUNDED;
            if lost {
                self.flags |= Status::INEXACT;
            }
            q = limbs::nearest(neg, z, rem, &t.divisor, lost, true, self.rounding);
            if q == TEN[DIGITS].0 {
                q = TEN[DIGITS - 1].0;
                exp += 1;
            }
        }
        Some(Decimal::raw(neg, Small(limbs::pair(q)), exp))
    }

    /// Multiply finite numbers.
    pub(crate) fn product_limbs(&mut self, x: &Decimal, y: &Decimal) -> Option<Decimal> {
        if !self.short() {
            return None;
        }
        if let (Small(a), Small(b)) = (&x.coeff, &y.coeff)
            && self.p <= PAIR
            && let Some(z) = self.product_pair(x.neg ^ y.neg, *a, *b, x.exp + y.exp)
        {
            return Some(z);
        }
        let z = Term::product(x, y)?;
        self.seal(z.neg, z.m, z.exp, false)
    }

    /// Round to at most 38 digits using the integer square-root remainder.
    /// Exponent limits and ambiguous midpoints use the guarded path.
    #[inline]
    fn root_pair(&mut self, x: &Decimal, mode: Rounding) -> Option<Decimal> {
        const _: () = assert!(double::TEN.len() >= 2 * PAIR);
        let p = self.p;
        if p > PAIR {
            return None;
        }
        // Keep 2p or 2p - 1 radicand digits and make the exponent even.
        let places = 2 * p as i64 - x.precision() as i64;
        let places = places - ((x.exp - places) & 1);
        let mut exp = (x.exp - places) / 2;
        let adjusted = exp + p as i64 - 1;
        if adjusted < self.emin || adjusted >= self.emax || exp >= self.etop() {
            return None;
        }
        let ideal = x.exp.div_euclid(2);
        if exp < ideal
            && let Small(n) = x.coeff
            && let Ok(n) = u64::try_from(n)
            && let Some(m) = n.checked_mul(if x.exp & 1 == 0 { 1 } else { 10 })
            && let Some(q) = limbs::square_root(m)
        {
            // A short square already has the preferred exponent.
            return Some(self.finish(Decimal::raw(false, Small(u128::from(q)), ideal), false));
        }
        let (q, rem, lost) = if p <= 18 {
            let (n, lost) = if places >= 0 {
                // The scaled radicand has at most 36 digits, so the input
                // is inline and the power fits u128.
                let Small(n) = x.coeff else { return None };
                (n * POW10[places as usize], false)
            } else {
                let (v, lost) = x.coeff.binary_prefix::<2>(-places);
                (limbs::pair(v?), lost)
            };
            // A root below 10^18 has three spare bits in a word.
            let ([q], [rem]) = limbs::decimal_root(([n as u64], [(n >> 64) as u64]));
            ([q, 0], u128::from(rem), lost)
        } else {
            let (m, lost) = if places >= 0 {
                let m = match &x.coeff {
                    Small(n) => mul_wide(limbs::unpair(*n), &double::TEN[places as usize]),
                    Large(_) => {
                        // A promoted coefficient has at least 39 digits.
                        // At most 37 more places fit in the radicand.
                        let [a, b, c, d] = x.coeff.binary_limbs::<4>()?;
                        mul_wide(limbs::unpair(POW10[places as usize]), &([a, b], [c, d]))
                    }
                };
                (m, false)
            } else {
                let (v, lost) = x.coeff.binary_prefix::<4>(-places);
                let [a, b, c, d] = v?;
                (([a, b], [c, d]), lost)
            };
            if is_zero(&m.1) {
                let [a, b] = m.0;
                let [q] = limbs::root(([a], [b]));
                let rem = limbs::pair(m.0) - u128::from(q) * u128::from(q);
                ([q, 0], rem, lost)
            } else if p < PAIR {
                // Below 10^37 the root has three spare bits in two words.
                let (q, rem) = limbs::decimal_root(m);
                (q, limbs::pair(rem), lost)
            } else {
                let q = limbs::root(m);
                // The remainder is at most 2q < 2^128.
                let rem = limbs::sub(m.0, limbs::mul_low(q, q), false).0;
                (q, limbs::pair(rem), lost)
            }
        };
        if rem == 0 && !lost {
            // Remove only zeros introduced by scaling. A cut in the other
            // direction discarded only zeros from the exact root.
            let (q, zeros) = limbs::strip_by_inverse(q, ideal - exp);
            if exp > ideal {
                self.flags |= Status::ROUNDED;
            }
            return Some(self.finish(
                Decimal::raw(false, Small(limbs::pair(q)), exp + zeros),
                false,
            ));
        }
        // For a truncated root q, halfway squares to q² + q + 1/4.
        // A discarded fraction can change the decision only when rem = q.
        let n = limbs::pair(q);
        if rem == n && lost {
            return None;
        }
        let mut n = n + u128::from(limbs::increments(false, &q, rem <= n, false, mode));
        if n == POW10[p] {
            n = POW10[p - 1];
            exp += 1;
        }
        self.flags |= Status::ROUNDED | Status::INEXACT;
        Some(Decimal::raw(false, Small(n), exp))
    }

    /// Square root of a positive number, with a guard digit when needed.
    pub(crate) fn root_limbs(&mut self, x: &Decimal, r: Rounding) -> Option<Decimal> {
        if !self.short() {
            return None;
        }
        if let Some(z) = self.root_pair(x, r) {
            return Some(z);
        }
        let a = x.coeff.quad()?;
        let odd = x.exp.rem_euclid(2);
        let len = digits((a, [0; 4]), TEN) as i64;
        // A radicand of 2p + 1 or 2p + 2 digits has a root of p + 1.
        let need = 2 * (self.p as i64 + 1) - len;
        let shift = need - (need + odd) % 2;
        let shift = if shift < odd { return None } else { shift };
        let m = mul_wide(a, &TEN[shift as usize]);
        let mut q = if is_zero(&m.1) {
            let [u, v] = limbs::root(([m.0[0], m.0[1]], [m.0[2], m.0[3]]));
            [u, v, 0, 0]
        } else {
            limbs::root(m)
        };
        let rem = limbs::sub(m.0, limbs::mul_low(q, q), false).0;
        let sticky = !is_zero(&rem);
        let mut exp = (x.exp - shift) / 2;
        if !sticky {
            let ideal = x.exp.div_euclid(2);
            let (z, zeros) = limbs::strip_by_inverse(q, ideal - exp);
            q = z;
            exp += zeros;
        }
        let mode = core::mem::replace(&mut self.rounding, r);
        let z = self.seal(false, (q, [0; 4]), exp, sticky);
        self.rounding = mode;
        z
    }

    /// Divide two nonzero inline coefficients in two limbs and round once.
    ///
    /// Choosing the last place before dividing gives a quotient of exactly
    /// the precision, so that the remainder alone decides the rounding. None
    /// also stands for operands or a precision over [`PAIR`] digits. No flag
    /// changes in that case.
    #[inline]
    pub(crate) fn quotient_pair(&mut self, x: &Decimal, y: &Decimal) -> Option<Decimal> {
        use crate::interchange::double::{self, TEN};
        const _: () = assert!(TEN.len() >= 2 * PAIR);
        let (&Small(a), &Small(b)) = (&x.coeff, &y.coeff) else {
            return None;
        };
        if a == 0 || b == 0 || self.exact || self.p > PAIR {
            return None;
        }
        let neg = x.neg ^ y.neg;
        let ideal = x.exp - y.exp;
        if a == b {
            return Some(self.finish(Decimal::raw(neg, Small(1), ideal), false));
        }
        // Short integers and common terminating fractions need no scaled
        // dividend. Above decimal128 precision, try all simple quotients
        // before paying for the more general trailing-zero removal.
        let word = (a | b) >> 64 == 0;
        if word && (a as u64).is_multiple_of(b as u64) {
            let q = u128::from(a as u64 / b as u64);
            return Some(self.finish(Decimal::raw(neg, Small(q), ideal), false));
        }
        if (self.p > double::DIGITS || word && b.is_power_of_two())
            && let Some(q) = Self::simple_quotient(x, y)
        {
            return Some(self.finish(q, false));
        }
        let (da, db) = (compact_digits(a), compact_digits(b));
        if da > PAIR || db > PAIR {
            return None;
        }
        // A divisor of 10^db needs only a small exact multiplier. It is
        // at most ten, so scaling a word cannot overflow u128. Remove
        // only the zeros introduced by that scale.
        if word
            && b.is_multiple_of(5)
            && let Some(&scale) = limbs::TEN.get(db)
            && scale.is_multiple_of(b as u64)
        {
            let mut q = a * u128::from(scale / b as u64);
            let mut places = db;
            while places > 0 && q.is_multiple_of(10) {
                q /= 10;
                places -= 1;
            }
            return Some(self.finish(Decimal::raw(neg, Small(q), ideal - places as i64), false));
        }
        // Compare at a common length.
        let less = if da >= db {
            a < b * POW10[da - db]
        } else {
            a * POW10[db - da] < b
        };
        let (from, to) = (self.p + db + usize::from(less), da + 1);
        let mut exp = ideal + to as i64 - from as i64;
        let adjusted = exp + self.p as i64 - 1;
        if adjusted < self.emin || adjusted >= self.emax || exp.max(ideal) >= self.etop() {
            return None;
        }
        // The quotient is below 10^PAIR, so the dividend fits four limbs and
        // its high half is below the divisor. A longer dividend scales the
        // divisor instead, which then has at most as many digits.
        let places = from.saturating_sub(to);
        // For a one-word divisor on AArch64 the normalized word kernel
        // wins at precisions 18 and 19. Two-word divisors still benefit
        // from computing a single quotient word.
        let single =
            self.p <= 17 || (self.p <= 19 && (!cfg!(target_arch = "aarch64") || b >> 64 != 0));
        let z = if single && from >= to {
            // Up to 19 quotient digits fit one word. The scaled dividend
            // then needs at most three limbs.
            if b >> 64 == 0 {
                let [lo, hi] = limbs::unpair(a * POW10[places]);
                let (q, r) = limbs::divide_word(lo, hi, b as u64);
                limbs::Quotient {
                    quotient: [q, 0],
                    rem: [r, 0],
                    divisor: [b as u64, 0],
                    shift: 0,
                }
            } else {
                let step = places.min(19);
                assign::short_quotient(a * POW10[places - step], b, limbs::TEN[step])
            }
        } else {
            let (m, d) = if from >= to {
                (mul_wide(limbs::unpair(a), &TEN[places]), b)
            } else {
                ((limbs::unpair(a), [0; 2]), b * POW10[to - from])
            };
            if d >> 64 == 0 {
                limbs::divide_by_word(m, d as u64)
            } else {
                limbs::divide(m, limbs::unpair(d))
            }
        };
        let lost = !is_zero(&z.rem);
        if !lost && from >= to {
            // Remove only the zeros added by scaling the dividend.
            let (q, zeros) = if self.p <= double::DIGITS {
                double::strip(z.quotient, places as i64)
            } else {
                limbs::strip_by_inverse(z.quotient, places as i64)
            };
            return Some(Decimal::raw(neg, Small(limbs::pair(q)), exp + zeros));
        }
        let mut q = limbs::pair(limbs::nearest(
            neg,
            z.quotient,
            z.rem,
            &z.divisor,
            lost,
            false,
            self.rounding,
        ));
        // Rounding 99...9 up gives a power of ten.
        if q == POW10[self.p] {
            q = POW10[self.p - 1];
            exp += 1;
        }
        self.flags |= Status::ROUNDED;
        if lost {
            self.flags |= Status::INEXACT;
        }
        Some(Decimal::raw(neg, Small(q), exp))
    }

    /// Round the product of two inline coefficients in two limbs.
    #[inline]
    fn product_pair(&mut self, neg: bool, a: u128, b: u128, exp: i64) -> Option<Decimal> {
        let m = limbs::mul::<2>(limbs::unpair(a), limbs::unpair(b));
        if is_zero(&m.1) {
            return None;
        }
        self.seal_pair(neg, m, exp)
    }

    /// Round a coefficient of at least 39 digits to at most 38 digits.
    #[inline]
    fn seal_pair(&mut self, neg: bool, m: limbs::Pair<2>, exp: i64) -> Option<Decimal> {
        use double::{CUT, DIGITS, TEN};
        let len = digits(m, TEN);
        let places = len - self.p;
        let adjusted = exp + len as i64 - 1;
        let rounded_exp = exp + places as i64;
        if adjusted < self.emin || adjusted >= self.emax || rounded_exp >= self.etop() {
            return None;
        }
        if places > PAIR {
            // The wider rounding kernel can reuse the exact product.
            let ([a, b], [c, d]) = m;
            return self.seal(neg, ([a, b, c, d], [0; 4]), exp, false);
        }
        let mut exp = rounded_exp;
        let (mut q, rem, divisor) = match CUT.get(places) {
            Some(t) if self.p <= DIGITS => {
                let (q, rem) = split(m, t);
                (q, rem, &t.divisor)
            }
            t => {
                let t = t.unwrap_or_else(|| &PRODUCT_CUTS[places - CUT.len()]);
                let (q, rem) = split_product(m, t);
                (q, rem, &t.divisor)
            }
        };
        self.flags |= Status::ROUNDED;
        if !is_zero(&rem) {
            self.flags |= Status::INEXACT;
            q = limbs::nearest(neg, q, rem, divisor, true, true, self.rounding);
            if q == TEN[self.p].0 {
                q = TEN[self.p - 1].0;
                exp += 1;
            }
        }
        Some(Decimal::raw(neg, Small(limbs::pair(q)), exp))
    }

    /// Round the exact difference of the inline dot banks before converting
    /// to decimal limbs. Six binary limbs hold at most 116 decimal digits.
    pub(crate) fn finish_dot_limbs(&mut self, neg: bool, words: [u64; 6], exp: i64) -> Decimal {
        let [a, b, c, d, e, f] = words;
        if c | d | e | f == 0 {
            return self.finish(Decimal::raw(neg, Small(limbs::pair([a, b])), exp), false);
        }
        if self.short() {
            let z = if self.p <= PAIR && e | f == 0 {
                self.seal_pair(neg, ([a, b], [c, d]), exp)
            } else {
                self.seal(neg, ([a, b, c, d], [e, f, 0, 0]), exp, false)
            };
            if let Some(z) = z {
                return z;
            }
        }
        self.finish(Decimal::raw(neg, crate::coeff::leaf(&words), exp), false)
    }

    /// Divide nonzero numbers with the scaling of the general path.
    pub(crate) fn quotient_limbs(&mut self, x: &Decimal, y: &Decimal) -> Option<Decimal> {
        if !self.short() {
            return None;
        }
        let (a, b) = (x.coeff.quad()?, y.coeff.quad()?);
        let len = |m| digits((m, [0; 4]), TEN);
        // The scaled dividend has p + 1 more digits than the divisor, at
        // most 141. The quotient has p + 1 or p + 2.
        let (more, fewer) = (self.p + 1 + len(b), len(a));
        let shift = more as i64 - fewer as i64;
        let places = shift.unsigned_abs() as usize;
        let (dividend, divisor) = if shift >= 0 {
            (mul_wide(a, &TEN[places]), b)
        } else {
            // The divisor grows to at most 69 digits.
            ((a, [0; 4]), mul_wide(b, &TEN[places]).0)
        };
        let limbs::Quotient {
            mut quotient, rem, ..
        } = limbs::divide(dividend, divisor);
        let sticky = !is_zero(&rem);
        let mut exp = x.exp - y.exp - shift;
        if !sticky && shift > 0 {
            // Only the zeros introduced by the scaling can go.
            exp += strip(&mut quotient, places) as i64;
        }
        self.seal(x.neg ^ y.neg, (quotient, [0; 4]), exp, sticky)
    }
}

#[cfg(test)]
mod tests {
    use super::{Context, Decimal, Rounding, Status};

    #[test]
    fn fused_pair_rounding_flags() -> Result<(), crate::InvalidContext> {
        let mut ctx = Context::new(34)?;
        let n = 10i128.pow(33);
        let x = Decimal::new(n, 0);
        let full_exponent = Decimal::new(n, -33);
        let tiny = Decimal::new(1, 100);
        for (z, d, expected, flags) in [
            (&full_exponent, None, 2 * n, Status::ROUNDED),
            (&x, Some(&x), 2 * n, Status::ROUNDED),
            (&tiny, None, n, Status::ROUNDED | Status::INEXACT),
        ] {
            let result = ctx.fused_pair(&x, &x, z, d, false).unwrap();
            assert_eq!(result.mantissa(), Some(expected as u128));
            assert_eq!(result.exponent(), 33);
            assert_eq!(ctx.clear_status(), flags);
        }
        Ok(())
    }

    #[test]
    fn fused_pair_declines_without_changing_flags() -> Result<(), crate::InvalidContext> {
        let mut ctx = Context::new(34)?
            .with_exponents(-100, 100)?
            .with_clamp(true);
        ctx.raise(Status::DIVISION_BY_ZERO);
        let n = 10i128.pow(33);
        let a = Decimal::new(n + 1, 0);
        let b = Decimal::new(n - 1, 0);
        let c = Decimal::new(n, 0);
        let too_wide = Decimal::new(10 * n, 0);
        let tiny = Decimal::new(n + 1, 169);
        let at_maximum = Decimal::new(n + 1, -34);
        for (x, z) in [
            (&too_wide, &c),
            (&a, &Decimal::ZERO),
            (&tiny, &Decimal::new(n, 169)),
            (&at_maximum, &Decimal::new(n, -34)),
        ] {
            assert!(ctx.fused_pair(x, &b, z, None, false).is_none());
            assert_eq!(ctx.status(), Status::DIVISION_BY_ZERO);
        }
        assert!(ctx.fused_pair(&a, &b, &c, Some(&too_wide), false).is_none());
        // The residual is -1E+68, above the clamped quantum limit.
        let a_high = Decimal::new(n + 1, -68);
        let c_high = Decimal::new(n, -68);
        assert!(
            ctx.fused_pair(&a_high, &b, &c_high, Some(&c), true)
                .is_none()
        );
        assert_eq!(ctx.status(), Status::DIVISION_BY_ZERO);
        for mut ctx in [Context::new(33)?, Context::new(35)?, Context::UNLIMITED] {
            assert!(ctx.fused_pair(&a, &b, &c, Some(&c), true).is_none());
            assert_eq!(ctx.status(), Status::EMPTY);
        }
        Ok(())
    }

    #[test]
    fn fused_pair_cancellation_preserves_sign_and_quantum() -> Result<(), crate::InvalidContext> {
        let n = 10i128.pow(33);
        let b = Decimal::new(n, 0);
        let d = Decimal::new(n + 1, 0);
        for mode in [Rounding::HalfEven, Rounding::Floor] {
            let mut ctx = Context::new(34)?
                .with_exponents(-50, 50)?
                .with_clamp(true)
                .with_rounding(mode);
            for (exponent, expected, flags) in [
                (-84, -83, Status::CLAMPED),
                (-83, -83, Status::EMPTY),
                (17, 17, Status::EMPTY),
                (18, 17, Status::CLAMPED),
            ] {
                let a = Decimal::new(n, -exponent);
                let summand = Decimal::new(-n, -exponent - 33);
                let c = Decimal::new(n / 10, -exponent - 1);
                for (b, c, d) in [(&b, &summand, None), (&d, &c, Some(&d))] {
                    let zero = ctx.fused_pair(&a, b, c, d, d.is_some()).unwrap();
                    assert!(zero.is_zero());
                    assert_eq!(zero.is_sign_negative(), mode == Rounding::Floor);
                    assert_eq!(zero.exponent(), expected);
                    assert_eq!(ctx.clear_status(), flags);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn exact_quotients_stay_in_two_limbs() -> Result<(), crate::InvalidContext> {
        // The denominator becomes a power of two only after cancellation.
        for p in 35..=38 {
            let mut ctx = Context::new(p)?;
            let q = ctx
                .quotient_pair(&Decimal::from(3), &Decimal::from(6))
                .unwrap();
            assert_eq!(q, Decimal::new(5, 1));
            assert_eq!(q.exponent(), -1);
            assert!(ctx.status().is_empty());
        }
        Ok(())
    }

    #[test]
    fn equal_coefficients_still_clamp() -> Result<(), crate::InvalidContext> {
        let mut ctx = Context::new(34)?.with_exponents(-33, 33)?.with_clamp(true);
        let n = 10i128.pow(33) + 1;
        let q = ctx
            .quotient_pair(&Decimal::new(-n, -2), &Decimal::new(n, 0))
            .unwrap();
        assert_eq!(q, Decimal::from(-100));
        assert_eq!(q.exponent(), 0);
        assert_eq!(ctx.status(), Status::CLAMPED);
        Ok(())
    }
}

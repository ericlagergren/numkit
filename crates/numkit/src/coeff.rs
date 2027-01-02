//! Unsigned magnitudes shared by finite decimals and NaN diagnostics.
//!
//! Small holds every value through u128::MAX. Large stores base-10¹⁹ words
//! least significant first and requires a nonzero high word. Repack after
//! shrinking so equality and size checks can rely on the variant. The bridge
//! handles binary integers at the edges of the decimal word algorithms.

use alloc::{
    string::{String, ToString},
    vec::Vec,
};
use core::{cmp::Ordering, fmt::Write};

use num_bigint::BigUint;
use num_integer::Integer;
use num_traits::ToPrimitive;

#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, Global};

mod bridge;
#[cfg(has_allocator_api)]
pub(crate) use bridge::{export_bytes, import_words};
pub(crate) use bridge::{import, leaf};
mod ntt;
#[cfg_attr(has_allocator_api, clippy::msrv = "1.100.0")]
mod radix;
pub use radix::Scratch;
#[cfg(feature = "apd")]
pub(crate) mod uint;
pub(crate) mod wide;
mod words;
use self::{
    Coeff::{Large, Small},
    radix::{BASE, LimbScratch},
};
use crate::bounded::compact::{POW10, compact_digits};

/// Keep the common case entirely on the stack. Large always exceeds u128::MAX.
#[derive(Clone)]
pub(crate) enum Coeff<#[cfg(has_allocator_api)] A: Allocator = Global> {
    /// An inline coefficient, including zero.
    Small(u128),
    /// Canonical little-endian base-10^19 limbs with nonzero top word.
    /// The magnitude always exceeds u128::MAX.
    #[cfg(not(has_allocator_api))]
    Large(Vec<u64>),
    /// Canonical promoted limbs in the selected allocator.
    #[cfg(has_allocator_api)]
    Large(Vec<u64, A>),
}

/// Completed column quotient, with its adjustment to the Decimal exponent.
pub(crate) enum ColumnQuotient {
    /// A certified inexact result after applying the context's rounding mode.
    Rounded {
        /// The normalized dividend is smaller than the divisor.
        less: bool,
        /// Rounding increased the adjusted exponent.
        carry: bool,
    },
    /// A verified scalar result found before allocating the destination.
    Scalar {
        /// Magnitude of the exact coefficient.
        word: u64,
        /// Decimal places retained through the preferred exponent.
        places: u8,
    },
    /// The verified coefficient at the nearest usable preferred exponent.
    Exact {
        /// The power of ten by which the raw ratio was scaled.
        places: i64,
    },
}

/// Square-free screen for nonterminating denominators.
const WHEEL: u64 = 3 * 7 * 11 * 13 * 17 * 19 * 23 * 29;

/// Whether the allocator can supply a coefficient of this many digits.
/// Exact results that need more storage than the machine has are reported
/// as a condition instead of aborting the process.
pub(crate) fn fits(digits: u64) -> bool {
    // A limb count can fit even when the digit offset passed to scale
    // would wrap on a 32-bit target.
    let Ok(digits) = usize::try_from(digits) else {
        return false;
    };
    // Skip the probe for less than a megabyte.
    digits < 1 << 21 || Vec::<u64>::new().try_reserve_exact(digits / 19 + 1).is_ok()
}

/// Compute 10^n for an exponent in the 256-bit interchange table.
pub(crate) fn quad_ten(n: usize) -> Option<BigUint> {
    crate::interchange::quad::TEN.get(n).map(|m| {
        let [a0, a1, a2, a3] = m.0;
        let [b0, b1, b2, b3] = m.1;
        let pair = |w: u64| [w as u32, (w >> 32) as u32];
        let ([l0, h0], [l1, h1], [l2, h2], [l3, h3]) = (pair(a0), pair(a1), pair(a2), pair(a3));
        if crate::limbs::is_zero(&m.1) {
            BigUint::from_slice(&[l0, h0, l1, h1, l2, h2, l3, h3])
        } else {
            let ([l4, h4], [l5, h5], [l6, h6], [l7, h7]) = (pair(b0), pair(b1), pair(b2), pair(b3));
            BigUint::from_slice(&[
                l0, h0, l1, h1, l2, h2, l3, h3, l4, h4, l5, h5, l6, h6, l7, h7,
            ])
        }
    })
}

/// Compute an exact power of ten for a bounded digit count.
pub(crate) fn ten(n: usize) -> BigUint {
    if let Some(&v) = POW10.get(n) {
        return v.into();
    }

    if let Some(v) = quad_ten(n) {
        return v;
    }

    // Avoid repeated general-purpose exponentiation by squaring for 2^n.
    num_traits::Pow::pow(BigUint::from(5u8), n) << n
}

/// Group numeric digits from the right. A full group fits one u64.
pub(crate) fn from_digits(digits: &[u8]) -> Option<Coeff> {
    let mut words = Vec::with_capacity(digits.len().div_ceil(19));
    for chunk in digits.rchunks(19) {
        let mut x = 0;
        for &d in chunk {
            if d > 9 {
                return None;
            }
            x = x * 10 + u64::from(d);
        }
        words.push(x);
    }
    Some(Coeff::pack(words))
}

/// Divide out as many factors of the base as the limit allows. Double the
/// power after each success and halve it once one fails, so the work
/// follows the factors present rather than the limit.
pub(crate) fn divide_out(
    n: &mut BigUint,
    limit: u64,
    mut power: impl FnMut(u64) -> BigUint,
) -> u64 {
    let (mut count, mut step, mut growing) = (0, 1, true);
    if *n == BigUint::ZERO {
        return 0;
    }
    while step > 0 {
        if step <= limit - count {
            let (q, r) = n.div_rem(&power(step));
            if r == BigUint::ZERO {
                *n = q;
                count += step;
                if growing {
                    step *= 2;
                    continue;
                }
            }
        }
        growing = false;
        step /= 2;
    }
    count
}

/// Remove factors of five and return their number.
pub(crate) fn fives(n: &mut BigUint, limit: u64) -> u64 {
    divide_out(n, limit, |k| num_traits::Pow::pow(BigUint::from(5u8), k))
}

/// An exact positive degree root, when the stored integer is a perfect power.
pub(crate) fn perfect_root(a: &BigUint, n: u64) -> Option<BigUint> {
    // Any other root is at least two.
    if n == 0 {
        return None;
    }
    if n == 1 || a <= &BigUint::ONE {
        return Some(a.clone());
    }
    if n >= a.bits() {
        return None;
    }
    let bits = a.bits().div_ceil(n);
    if n <= bits.max(32)
        && let Ok(degree) = u32::try_from(n)
    {
        let root = a.nth_root(degree);
        return (root.pow(degree) == *a).then_some(root);
    }
    // Search the root's bit-length bracket for large degrees, including
    // those beyond u32. Newton iteration can take more steps than the
    // number of bits in the root in this regime.
    let mut lo = BigUint::ONE << (bits - 1);
    let mut hi = BigUint::ONE << bits;
    while &hi - &lo > BigUint::ONE {
        let mid = (&lo + &hi) >> 1usize;
        match compare_power(&mid, n, a) {
            Ordering::Equal => return Some(mid),
            Ordering::Less => lo = mid,
            Ordering::Greater => hi = mid,
        }
    }
    (compare_power(&lo, n, a) == Ordering::Equal).then_some(lo)
}

/// Compare x^n with a without allocating an intermediate more than a bit
/// wider than a. For nonzero factors, bits(ab) ≥ bits(a) + bits(b) − 1.
fn compare_power(x: &BigUint, n: u64, a: &BigUint) -> Ordering {
    let mut value = x.clone();
    for bit in (0..n.ilog2()).rev() {
        if value.bits().saturating_mul(2) - 1 > a.bits() {
            return Ordering::Greater;
        }
        value = &value * &value;
        if n >> bit & 1 != 0 {
            if value.bits().saturating_add(x.bits()) - 1 > a.bits() {
                return Ordering::Greater;
            }
            value *= x;
        }
    }
    value.cmp(a)
}

/// Integer square root and whether it is exact, by Zimmermann's recursion.
/// The root of the leading half determines the next half by one division.
pub(crate) fn root(n: &BigUint) -> (BigUint, bool) {
    /// Root and remainder for a leading digit of at least a quarter of
    /// the radix, i.e. a bit length equal to `bits` or one less.
    fn parts(n: BigUint, bits: u64) -> (BigUint, BigUint) {
        if bits <= 128 {
            let m = n.to_u128().unwrap_or_default();
            let r = m.isqrt();
            return (r.into(), (m - r * r).into());
        }
        // Digits of l bits, with 4 l <= bits and an even leading part.
        let l = bits / 4;
        let mask = (BigUint::from(1u8) << l) - 1u8;
        let low = &n & &mask;
        let mid = (&n >> l) & &mask;
        let (s, r) = parts(n >> (2 * l), bits - 2 * l);
        let (q, u) = ((r << l) + mid).div_rem(&(&s << 1usize));
        let mut root = (s << l) + &q;
        let mut rest = (u << l) + low;
        let square = wide::square(&q);
        if rest < square {
            // One correction suffices for a normalized argument.
            rest += (&root << 1usize) - 1u8;
            root -= 1u8;
        }
        (root, rest - square)
    }
    let bits = n.bits();
    if bits == 0 {
        return (BigUint::ZERO, true);
    }
    // An even shift to an even length halves exactly in the root.
    let shift = bits & 1;
    let wide = bits + shift;
    // Pad so that every level splits into whole digits.
    let mut size = wide;
    let mut pad = 0;
    if size > 128 {
        let target = size.next_multiple_of(8);
        pad = target - size;
        size = target;
    }
    // An exact root of the padded square ends in half the padding.
    let (root, rest) = parts(n << pad, size);
    (root >> (pad / 2), rest == BigUint::ZERO)
}

impl From<BigUint> for Coeff {
    fn from(n: BigUint) -> Self {
        match n.to_u128() {
            Some(v) => Small(v),
            None => import(&n),
        }
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator> core::fmt::Debug for allocated!(A, Coeff) {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Small(x) => f.debug_tuple("Small").field(x).finish(),
            Large(x) => f.debug_tuple("Large").field(x).finish(),
        }
    }
}

impl PartialEq for Coeff {
    fn eq(&self, b: &Self) -> bool {
        match (self, b) {
            (Small(x), Small(y)) => x == y,
            (Large(x), Large(y)) => x == y,
            _ => false,
        }
    }
}
impl Eq for Coeff {}

impl Ord for Coeff {
    fn cmp(&self, b: &Self) -> Ordering {
        self.compare(b)
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator> allocated!(A, Coeff) {
    /// Compare the canonical limbs independently of where they live.
    pub(crate) fn compare<#[cfg(has_allocator_api)] B: Allocator>(
        &self,
        b: &allocated!(B, Coeff),
    ) -> Ordering {
        match (self, b) {
            (Small(x), Small(y)) => x.cmp(y),
            (Large(x), Large(y)) => x
                .len()
                .cmp(&y.len())
                .then_with(|| x.iter().rev().cmp(y.iter().rev())),
            (Small(_), _) => Ordering::Less,
            _ => Ordering::Greater,
        }
    }
}

impl PartialOrd for Coeff {
    fn partial_cmp(&self, b: &Self) -> Option<Ordering> {
        Some(self.cmp(b))
    }
}

impl Coeff {
    /// Read decimal digits using ordinary global storage.
    #[cfg(feature = "apr")]
    pub fn from_text(s: &[u8], count: usize) -> Option<Self> {
        Self::read_text(
            s,
            count,
            #[cfg(has_allocator_api)]
            Global,
        )
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Coeff) {
    /// Round upward in the coefficient's own allocator, including u128 overflow.
    pub(crate) fn increment_in(&mut self, #[cfg(has_allocator_api)] allocator: &A) {
        match self {
            Large(words) => radix::increment(words),
            Small(n) if *n < u128::MAX => *n += 1,
            Small(_) => {
                let mut words = vec_in!(3, allocator.clone());
                words.extend_from_slice(self.words(&mut [0; 3]));
                radix::increment(&mut words);
                *self = Large(words);
            }
        }
    }

    /// Canonicalize at every arithmetic boundary, including a three-word
    /// coefficient that fits in 128 bits after cancellation.
    pub(crate) fn pack(mut words: allocated!(A, Vec, u64)) -> Self {
        let mut result = Self::pack_reusing(&mut words);
        if let Large(words) = &mut result
            && words.capacity() / 4 > words.len()
        {
            words.shrink_to_fit();
        }
        result
    }

    /// Leave the vector with the caller when the value fits inline.
    pub(crate) fn pack_reusing(words: &mut allocated!(A, Vec, u64)) -> Self {
        while words.last() == Some(&0) {
            words.pop();
        }
        if words.len() <= 3
            && let Some(x) = words.iter().rev().try_fold(0u128, |x, &y| {
                x.checked_mul(BASE as u128)?.checked_add(y as u128)
            })
        {
            return Small(x);
        }
        let empty = vec_in!(0, words.allocator().clone());
        Large(core::mem::replace(words, empty))
    }

    /// Read decimal digits into storage owned by the caller.
    pub(crate) fn read_text(
        s: &[u8],
        count: usize,
        #[cfg(has_allocator_api)] allocator: A,
    ) -> Option<Self> {
        let mut words = vec_in!(count.div_ceil(19), allocator);
        // Only the leading word can be short.
        let mut room = (count + 18) % 19 + 1;
        let mut word = 0u64;
        for mut part in s.split(|&b| b == b'.') {
            while !part.is_empty() {
                let (head, rest) = part.split_at(part.len().min(room).min(16));
                let n = crate::literal::parse::sixteen(crate::literal::parse::load(head))?;
                word = word * 10u64.pow(head.len() as u32) + n;
                room -= head.len();
                if room == 0 {
                    words.push(word);
                    (word, room) = (0, 19);
                }
                part = rest;
            }
        }
        words.reverse();
        Some(Self::pack(words))
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator> allocated!(A, Coeff) {
    /// Borrow promoted limbs or unpack an inline magnitude into a local buffer.
    pub(crate) const fn words<'a>(&'a self, buf: &'a mut [u64]) -> &'a [u64] {
        match self {
            Large(w) => w.as_slice(),
            Small(x) => {
                let mut v = *x;
                let mut count = 0;
                while let [slot, ..] = buf.split_at_mut(count).1 {
                    *slot = (v % BASE as u128) as u64;
                    count += 1;
                    v /= BASE as u128;
                    if v == 0 {
                        break;
                    }
                }
                buf.split_at(count).0
            }
        }
    }

    /// Export only for consumers of a binary integer.
    pub fn big(&self) -> BigUint {
        match self {
            Small(n) => (*n).into(),
            Large(w) => bridge::export(w),
        }
    }

    /// Render exactly 19 digits for every word below the top one.
    pub fn decimal_string(&self) -> String {
        let w = match self {
            Small(n) => return n.to_string(),
            Large(w) => w,
        };
        let mut s = String::with_capacity(self.digits());
        if let Some((top, rest)) = w.split_last() {
            let _ = write!(s, "{top}");
            for x in rest.iter().rev() {
                let mut digits = [0; 19];
                crate::literal::format::put(&mut digits, *x);
                s.push_str(core::str::from_utf8(&digits).unwrap_or_default());
            }
        }
        s
    }

    /// Numeric digits for callers that require an owned buffer.
    pub fn decimal_digits(&self) -> Vec<u8> {
        let mut digits = alloc::vec![0; self.digits()];
        if let Small(n) = self
            && let Ok(word) = u64::try_from(*n)
        {
            Self::unpack_digits(word, &mut digits);
            return digits;
        }
        for (out, &word) in digits.rchunks_mut(19).zip(self.words(&mut [0; 3])) {
            Self::unpack_digits(word, out);
        }
        digits
    }

    /// Fill a word from the right, preserving leading zeros on lower words.
    #[inline]
    fn unpack_digits(mut word: u64, out: &mut [u8]) {
        /// Numeric tens and units for each two-digit residue.
        const PAIRS: [[u8; 2]; 100] = {
            let mut table = [[0; 2]; 100];
            let mut i = 0;
            while i < 100 {
                #[expect(clippy::indexing_slicing, reason = "bounded by the loop condition")]
                {
                    table[i] = [(i / 10) as u8, (i % 10) as u8];
                }
                i += 1;
            }
            table
        };
        let mut pairs = out.rchunks_exact_mut(2);
        for pair in &mut pairs {
            #[expect(clippy::indexing_slicing, reason = "a remainder modulo 100")]
            pair.copy_from_slice(&PAIRS[(word % 100) as usize]);
            word /= 100;
        }
        if let [first] = pairs.into_remainder() {
            *first = word as u8;
        }
    }

    /// Keep the full word decoder out of the per-digit loop.
    #[inline(never)]
    fn digit_block(&self, block: usize, digits: &mut [u8; 19]) {
        let mut buf = [0; 3];
        let word = self.words(&mut buf).get(block).copied().unwrap_or_default();
        Self::unpack_digits(word, digits);
    }

    /// Decode just the current word. A new word is loaded on a change
    /// of block in either direction, including alternating next/back.
    #[inline]
    pub(crate) fn iter_digits(
        &self,
        len: usize,
    ) -> impl DoubleEndedIterator<Item = u8> + ExactSizeIterator + core::iter::FusedIterator + Clone + '_
    {
        let mut block = usize::MAX;
        let mut digits = [0; 19];
        (0..len).rev().map(move |i| {
            // A short prefix of an inline value needs just one word.
            if let Small(n) = self
                && *n <= u64::MAX as u128
            {
                #[expect(clippy::indexing_slicing, reason = "a u64 has at most 20 digits")]
                return (*n as u64 / crate::limbs::TEN[i] % 10) as u8;
            }
            if i / 19 != block {
                block = i / 19;
                self.digit_block(block, &mut digits);
            }
            #[expect(clippy::indexing_slicing, reason = "the offset modulo 19 is in 0..19")]
            digits[18 - i % 19]
        })
    }

    /// Return the decimal length, counting zero as one digit.
    #[cfg_attr(not(debug_assertions), inline(always))]
    pub const fn digits(&self) -> usize {
        match self {
            Small(v) => compact_digits(*v),
            Large(w) => {
                19 * (w.len() - 1)
                    + compact_digits(match w.as_slice() {
                        [.., n] => *n as u128,
                        [] => 0,
                    })
            }
        }
    }

    /// Test parity without allocating a copy of the coefficient.
    pub const fn odd(&self) -> bool {
        match self {
            Small(n) => *n & 1 == 1,
            Large(n) => matches!(n.as_slice(), [w, ..] if *w & 1 == 1),
        }
    }

    /// Return the units digit used for parity and 05UP rounding.
    pub const fn last(&self) -> u8 {
        match self {
            Small(n) => (*n % 10) as u8,
            Large(n) => match n.as_slice() {
                [w, ..] => (*w % 10) as u8,
                [] => 0,
            },
        }
    }

    /// Digit at a zero-based offset from the units digit.
    pub const fn digit(&self, i: usize) -> u8 {
        let mut buf = [0; 3];
        let a = self.words(&mut buf);
        if i / 19 >= a.len() {
            return 0;
        }
        let [digit, ..] = a.split_at(i / 19).1 else {
            return 0;
        };
        (*digit / 10u64.pow((i % 19) as u32) % 10) as u8
    }

    /// Count removable zeros without copying the coefficient.
    pub const fn trailing(&self) -> usize {
        if matches!(self, Small(0)) {
            return 0;
        }
        radix::trailing(self.words(&mut [0; 3]), usize::MAX)
    }
}

impl Coeff {
    /// Multiply by ten to the given power, promoting on overflow.
    pub fn scale(&self, n: usize) -> Self {
        if n == 0 || *self == Small(0) {
            return self.clone();
        }
        if let Small(x) = self
            && let Some(z) = POW10.get(n).and_then(|k| x.checked_mul(*k))
        {
            return Small(z);
        }
        #[cfg(feature = "apd")]
        if matches!(self, Small(_))
            && let Some(z) = self.scale_limbs(n)
        {
            return z;
        }
        radix::scale(self.words(&mut [0; 3]), n)
    }

    /// Add one unit to the magnitude, promoting on overflow.
    pub(crate) fn increment(&mut self) {
        self.increment_in(
            #[cfg(has_allocator_api)]
            &Global,
        );
    }

    /// Add magnitudes without rounding.
    #[inline]
    pub fn add(&self, b: &Self) -> Self {
        if let (Small(x), Small(y)) = (self, b)
            && let Some(z) = x.checked_add(*y)
        {
            return Small(z);
        }
        self.add_words(b)
    }

    /// Add beyond one native integer, outside the caller's short path.
    #[inline(never)]
    fn add_words(&self, b: &Self) -> Self {
        radix::sum::<false>(self.words(&mut [0; 3]), b.words(&mut [0; 3]))
    }

    /// Subtract a magnitude no greater than the receiver.
    pub fn sub(&self, b: &Self) -> Self {
        if let (Small(x), Small(y)) = (self, b) {
            return Small(x - y);
        }
        radix::sum::<true>(self.words(&mut [0; 3]), b.words(&mut [0; 3]))
    }

    /// Multiply exactly, preserving the compact representation of zero.
    pub fn mul(&self, b: &Self) -> Self {
        self.mul_with(b, &mut LimbScratch::default())
    }

    /// Borrow scratch for the promoted product only.
    fn mul_with(&self, b: &Self, scratch: &mut LimbScratch) -> Self {
        if let (Small(x), Small(y)) = (self, b)
            && let Some(z) = x.checked_mul(*y)
        {
            return Small(z);
        }
        if *self == Small(0) || *b == Small(0) {
            return Small(0);
        }
        radix::multiply(self.words(&mut [0; 3]), b.words(&mut [0; 3]), scratch)
    }

    /// Exact square when the operation already establishes equal factors.
    pub(crate) fn square(&self) -> Self {
        self.square_with(&mut LimbScratch::default())
    }

    /// Borrow scratch for the promoted square only.
    fn square_with(&self, scratch: &mut LimbScratch) -> Self {
        if let Small(x) = self
            && let Some(z) = x.checked_mul(*x)
        {
            return Small(z);
        }
        radix::square(self.words(&mut [0; 3]), scratch)
    }

    /// Exponentiation by squaring using the same product dispatch as Decimal.
    fn pow_word(p: u8, n: usize) -> Self {
        Small(p as u128).pow(n)
    }

    /// Exact integer power, including x^0 = 1.
    pub(crate) fn pow(&self, mut n: usize) -> Self {
        if n == 2 {
            return self.square();
        }
        let mut result = Small(1);
        let mut power = self.clone();
        while n > 0 {
            if n & 1 == 1 {
                result = if result == Small(1) {
                    power.clone()
                } else {
                    result.mul(&power)
                };
            }
            n >>= 1;
            if n > 0 {
                power = power.square();
            }
        }
        result
    }

    /// Keep the low decimal places without constructing the divisor.
    pub(crate) fn low(&self, places: usize) -> Self {
        if places == 0 {
            return Small(0);
        }
        if places >= self.digits() {
            return self.clone();
        }
        if let Small(x) = self {
            return Small(x % 10u128.pow(places as u32));
        }
        let mut buf = [0; 3];
        let (whole, tail) = self.words(&mut buf).split_at(places / 19);
        let mut digits = whole.to_vec();
        if !places.is_multiple_of(19)
            && let Some(&next) = tail.first()
        {
            digits.push(next % 10u64.pow((places % 19) as u32));
        }
        Self::pack(digits)
    }

    /// Compute self * 10^shift mod 2d, retaining quotient parity for ties.
    /// No aligned value or explicit power at the scale of shift is built.
    pub(crate) fn shifted_residue(&self, d: &Self, mut shift: u64) -> Self {
        let modulus = d.add(d);
        let mut result = self.div_rem(&modulus).1;
        let mut scratch = LimbScratch::default();
        let mut factor = Small(10);
        while shift > 0 && result != Small(0) {
            if shift & 1 != 0 {
                let product = result.mul_with(&factor, &mut scratch);
                result = scratch.reduce(product, &modulus);
            }
            shift >>= 1;
            if shift != 0 {
                let square = factor.square_with(&mut scratch);
                factor = scratch.reduce(square, &modulus);
            }
        }
        result
    }

    /// Remove up to limit factors of p (2 or 5) from a positive integer.
    /// The low word determines the first 19 factors. For larger valuations
    /// multiply by (10/p)^step and count decimal zeros. Capping that count at
    /// step gives exactly min(step,v_p(n)), even when both primes divide n.
    fn remove_prime(&mut self, p: u8, limit: usize) -> usize {
        if limit == 0 || !self.last().is_multiple_of(p) || *self == Small(0) {
            return 0;
        }
        let mut word = self.words(&mut [0; 3]).first().copied().unwrap_or_default();
        let mut count = 0;
        let mut divisor = 1u128;
        while count < limit && count < 19 && word.is_multiple_of(p as u64) {
            word /= p as u64;
            divisor *= p as u128;
            count += 1;
        }
        *self = self.div_rem(&Small(divisor)).0;
        if count < 19 {
            return count;
        }
        let other = 10 / p;
        let mut step = 38;
        let mut factor = Self::pow_word(other, step);
        while count < limit && self.last().is_multiple_of(p) {
            if step > limit - count {
                step = limit - count;
                factor = Self::pow_word(other, step);
            }
            let scaled = self.mul(&factor);
            let take = scaled.trailing().min(step);
            if take < step {
                *self = self
                    .mul(&Self::pow_word(other, take))
                    .discard(take as i64, false)
                    .0;
                return count + take;
            }
            *self = scaled.discard(step as i64, false).0;
            count += step;
            if count < limit && self.last().is_multiple_of(p) && step <= (limit - count) / 2 {
                factor = factor.square();
                step *= 2;
            }
        }
        count
    }

    /// Residue modulo the product of all primes below 30 except 2 and 5.
    /// The modulus is below 2^30, so the Horner step fits a u64.
    const fn small_residue(&self) -> u64 {
        let mut buf = [0; 3];
        let words = self.words(&mut buf);
        let mut i = words.len();
        let mut r = 0;
        while i != 0 {
            i -= 1;
            let Some(&w) = words.split_at(i).1.first() else {
                break;
            };
            r = (r * (BASE % WHEEL) + w % WHEEL) % WHEEL;
        }
        r
    }

    /// Return the exact quotient coefficient and required decimal places.
    /// Check the coprime part before applying the precision limit.
    #[cfg(feature = "apd")]
    pub(crate) fn exact_ratio(
        &self,
        den: &Self,
    ) -> Result<(Self, usize), crate::ExactDivisionError> {
        // A terminating ratio has den | self*10^k. Every common factor
        // of den and WHEEL must therefore divide self. Passing this cheap
        // screen is only necessary. The exact test still follows.
        if self < den && (den.last().is_multiple_of(2) || den.last().is_multiple_of(5)) {
            let g = den.small_residue().gcd(&WHEEL);
            if g != 1 && !self.small_residue().is_multiple_of(g) {
                return Err(crate::ExactDivisionError::NonTerminating);
            }
        }
        let mut d = den.clone();
        let common = d.strip(usize::MAX);
        let mut twos = common + d.remove_prime(2, usize::MAX);
        let mut fives = common + d.remove_prime(5, usize::MAX);
        let mut a = if d == Small(1) {
            self.clone()
        } else {
            let (q, r) = self.div_rem(&d);
            if r != Small(0) {
                return Err(crate::ExactDivisionError::NonTerminating);
            }
            q
        };
        let canceled = a.strip(twos.min(fives));
        twos -= canceled;
        fives -= canceled;
        twos -= a.remove_prime(2, twos);
        fives -= a.remove_prime(5, fives);
        let k = twos.max(fives);
        // The remaining factors already occur in the supplied denominator.
        // Fractional places are not the number of coefficient digits.
        if twos < k {
            a = a.mul(&Self::pow_word(2, k - twos));
        }
        if fives < k {
            a = a.mul(&Self::pow_word(5, k - fives));
        }
        Ok((a, k))
    }

    /// Try an exact quotient without allocating the requested precision.
    /// After common factors cancel, a finite decimal denominator has only
    /// twos and fives. The binary case can use a shift instead of a gcd.
    pub fn terminating(&self, d: u128) -> Option<(Self, u32)> {
        if d == 0 {
            return None;
        }
        let k = d.trailing_zeros();
        if !d.is_power_of_two() {
            let Small(n) = self else { return None };
            if (*n).is_multiple_of(d) {
                return Some((Small(n / d), 0));
            }
            if !d.is_multiple_of(5) {
                return None;
            }
            // A finite expansion needs the part of the divisor coprime to ten
            // to divide the numerator. Few do, so test it before the gcd.
            let mut rest = d >> k;
            while rest.is_multiple_of(5) {
                rest /= 5;
            }
            if !(*n).is_multiple_of(rest) {
                return None;
            }
            let (numerator, denominator, _) = crate::cancel::cancel(*n, d);
            let twos = denominator.trailing_zeros();
            let mut odd = denominator >> twos;
            let mut fives = 0;
            while odd.is_multiple_of(5) {
                odd /= 5;
                fives += 1;
            }
            debug_assert_eq!(odd, 1);
            let places = twos.max(fives);
            let factor = 5u128
                .checked_pow(places - fives)?
                .checked_mul(1u128 << (places - twos))?;
            return Some((Small(numerator.checked_mul(factor)?), places));
        }
        match self {
            Small(n) => {
                let common = n.trailing_zeros().min(k);
                let shift = k - common;
                let m = (n >> common).checked_mul(5u128.checked_pow(shift)?)?;
                Some((Small(m), shift))
            }
            Large(_) => {
                // 10^k / 2^k is integral. Strip only the extra places.
                let (mut q, r) = self.scale(k as usize).div_rem(&Small(d));
                debug_assert_eq!(r, Small(0));
                let removed = q.strip(k as usize);
                Some((q, k - removed as u32))
            }
        }
    }

    /// Certify an inexact floor quotient after applying a signed decimal shift.
    /// Truncating the magnitudes to leading words gives x in [a,a+1)
    /// and y in [b,b+1), in their respective units. For positive x,y,
    /// a/(b+1) < x/y < (a+1)/b. A common integer part proves the
    /// quotient and a nonzero remainder, without reading either low tail.
    pub(crate) fn inexact_prefix(&self, divisor: &Self, shift: i64, digits: usize) -> Option<Self> {
        let (Large(x), Large(y)) = (self, divisor) else {
            return None;
        };
        Scratch::new().inexact_prefix(&mut Vec::new(), x, y, shift, digits)
    }

    /// Generate the quotient in chunks when multiplying by 10^n would
    /// overflow u128. Each remainder is strictly smaller than the divisor.
    pub fn scaled_div(&self, b: &Self, n: usize) -> (Self, Self) {
        if let (Small(a), Small(d)) = (self, b) {
            if let Some(v) = POW10.get(n).and_then(|k| a.checked_mul(*k)) {
                return (Small(v / d), Small(v % d));
            }
            if n <= 76 && *d < POW10[37] {
                let block = 38 - b.digits();
                let (mut q, mut r) = (*a / d, *a % d);
                let mut left = n;
                while left > 0 {
                    let step = left.min(block);
                    let Some(&k) = POW10.get(step) else { break };
                    let Some(v) = r.checked_mul(k) else { break };
                    let Some(next) = q.checked_mul(k).and_then(|x| x.checked_add(v / d)) else {
                        break;
                    };
                    q = next;
                    r = v % d;
                    left -= step;
                }
                if left == 0 {
                    return (Small(q), Small(r));
                }
            }
        }
        if n == 0 {
            return self.div_rem(b);
        }
        self.scale(n).div_rem(b)
    }

    /// Integer square root and whether it is exact.
    pub fn sqrt(&self) -> (Self, bool) {
        let (s, r) = self.sqrt_rem();
        (s, r == Small(0))
    }

    /// Root and remainder entirely in decimal words. For T=B^k, split
    /// n=(s²+r)T²+mT+l. Choosing k=floor((len−1)/4) guarantees s>=T.
    /// If rT+m=2sq+t then q<=T and n=(sT+q)²+tT+l−q².
    /// A negative residual needs exactly one decrement since q²<=T².
    fn sqrt_rem(&self) -> (Self, Self) {
        let words = match self {
            Small(n) => {
                let s = n.isqrt();
                return (Small(s), Small(n - s * s));
            }
            Large(w) => w,
        };
        let k = (words.len() - 1) / 4;
        if k == 0 {
            let (s, r) = radix::root_leaf(words);
            return (Small(s), Small(r));
        }
        let (lo, rest) = words.split_at(k);
        let (mid, hi) = rest.split_at(k);
        let (s, r) = Self::pack(hi.to_vec()).sqrt_rem();
        let (q, t) = r.append(mid).div_rem(&s.add(&s));
        let root = s.scale(19 * k).add(&q);
        let pos = t.append(lo);
        let neg = q.square();
        if pos < neg {
            let adjusted = root.sub(&Small(1));
            let delta = root.add(&adjusted);
            (adjusted, delta.sub(&neg.sub(&pos)))
        } else {
            (root, pos.sub(&neg))
        }
    }

    /// Concatenate an exact-width low part, including its high zero words.
    fn append(&self, lo: &[u64]) -> Self {
        let mut w = lo.to_vec();
        w.extend_from_slice(self.words(&mut [0; 3]));
        Self::pack(w)
    }

    /// Keep about the requested number of leading digits, at least that
    /// many when more were present, cutting a multiple of the given step.
    /// Return the places cut and whether they were nonzero.
    pub fn leading(&self, keep: usize, step: usize) -> Option<(Self, usize, bool)> {
        // Cutting a few digits would cost more than it saves.
        let Large(_) = self else { return None };
        let digits = self.digits();
        if digits < keep.saturating_mul(2) {
            return None;
        }
        let cut = (digits - keep) / step * step;
        let (q, lost, _) = self.discard_known(cut as i64, false, digits as i64);
        Some((q, cut, lost))
    }

    /// Divide by a positive magnitude, returning quotient and remainder.
    pub fn div_rem(&self, b: &Self) -> (Self, Self) {
        if let (Small(x), Small(y)) = (self, b) {
            return (Small(x / y), Small(x % y));
        }
        radix::quotient(self.words(&mut [0; 3]), b.words(&mut [0; 3]))
    }

    /// Remove decimal places, retaining just enough information to round once.
    pub fn discard(&self, n: i64, sticky: bool) -> (Self, bool, Ordering) {
        self.discard_known(n, sticky, self.digits() as i64)
    }

    /// As `discard`, with a known digit count. The cut must be nonnegative.
    pub fn discard_known(&self, n: i64, sticky: bool, digits: i64) -> (Self, bool, Ordering) {
        if n == 0 {
            return (self.clone(), sticky, Ordering::Less);
        }
        if n > digits {
            return (Small(0), sticky || *self != Small(0), Ordering::Less);
        }
        let (q, nonzero, half) = match (self, POW10.get(n as usize)) {
            (Small(x), Some(&d)) => {
                let r = x % d;
                (Small(x / d), r != 0, r.cmp(&(d / 2)))
            }
            #[cfg(feature = "apd")]
            (Small(_), None) if n <= 39 => self
                .cut_limbs(n as usize, digits as usize)
                .unwrap_or_else(|| radix::discard(self.words(&mut [0; 3]), n as usize)),
            _ => radix::discard(self.words(&mut [0; 3]), n as usize),
        };
        (q, nonzero || sticky, half.then(sticky.cmp(&false)))
    }

    /// Remove at most the requested number of trailing zeros and return the
    /// count.
    pub fn strip(&mut self, limit: usize) -> usize {
        if *self == Small(0) {
            return 0;
        }
        match self {
            Small(n) => {
                let most = i64::try_from(limit).unwrap_or(i64::MAX);
                let (q, i) =
                    crate::limbs::strip_by_inverse::<2>([*n as u64, (*n >> 64) as u64], most);
                *n = u128::from(q[1]) << 64 | u128::from(q[0]);
                i as usize
            }
            Large(n) => {
                let count = radix::trailing(n, limit);
                if count != 0 {
                    *self = radix::discard(n, count).0;
                }
                count
            }
        }
    }
}

#[cfg(has_allocator_api)]
impl<A: Allocator + Clone> Coeff<A> {
    /// Reuse a promoted destination and keep the original allocator on a spill.
    pub(crate) fn copy_in<B: Allocator>(&mut self, other: &Coeff<B>, allocator: &A) {
        match (self, other) {
            (Large(out), Large(src)) => {
                // Keep the old coefficient valid if allocator growth unwinds.
                out.reserve(src.len().saturating_sub(out.len()));
                out.clear();
                out.extend_from_slice(src);
            }
            (dst, Large(src)) => {
                let mut out = Vec::with_capacity_in(src.len(), allocator.clone());
                out.extend_from_slice(src);
                *dst = Large(out);
            }
            (dst, Small(n)) => *dst = Small(*n),
        }
    }
}

#[cfg(test)]
mod tests {
    use alloc::{vec, vec::Vec};
    use core::cmp::Ordering;

    use super::{BigUint, Coeff, Small, fives, from_digits, perfect_root, root, ten};

    /// Decimal length on either side of a power and after binary conversion.
    #[test]
    fn power_comparison() {
        for n in (39..400).chain([1023, 1024, 4095, 10_007, 65_535]) {
            let t = ten(n);
            for (v, want) in [
                (&t - 1u8, Ordering::Less),
                (t.clone(), Ordering::Equal),
                (&t + 1u8, Ordering::Greater),
                (&t - (&t >> 90), Ordering::Less),
                (&t + (&t >> 90), Ordering::Greater),
                (&t * 9u8, Ordering::Greater),
                (&t / 9u8, Ordering::Less),
            ] {
                let digits = n + usize::from(want != Ordering::Less);
                assert_eq!(Coeff::from(v).digits(), digits);
            }
        }
    }

    #[test]
    fn high_degree_perfect_roots() {
        let base = BigUint::from(11u8);
        let power = base.pow(4097);
        assert_eq!(perfect_root(&power, 4097), Some(base));
        assert_eq!(perfect_root(&(&power - 1u8), 4097), None);
        assert_eq!(perfect_root(&(&power + 1u8), 4097), None);
        assert_eq!(perfect_root(&power, u64::from(u32::MAX) + 1), None);
    }

    /// The defining inequality, near squares and at every length.
    #[test]
    fn integer_roots() {
        let mut n = BigUint::from(3u8);
        for i in 0..700u32 {
            n = (&n * &n + i) % (BigUint::from(1u8) << (i + 1)) + (BigUint::from(1u8) << i);
            for v in [n.clone(), &n * &n, &n * &n - 1u8, &n * &n + 1u8] {
                let (r, exact) = root(&v);
                assert_eq!(&r * &r == v, exact);
                assert!(&r * &r <= v, "{v}");
                assert!((&r + 1u8) * (&r + 1u8) > v, "{v}");
            }
        }
        for bits in [4095, 4096, 4097, 20_000] {
            let ones: BigUint = (BigUint::from(1u8) << bits) - 1u8;
            assert_eq!(root(&(&ones * &ones)), (ones.clone(), true));
            assert_eq!(root(&(&ones * &ones - 1u8)), (&ones - 1u8, false));
            assert_eq!(root(&ones).0, ones.sqrt());
        }
    }

    #[test]
    fn maximal_strip_limit() {
        let mut x = Coeff::from(ten(175));
        assert_eq!(x.strip(usize::MAX), 175);
        assert_eq!(x, Small(1));
    }

    /// The least power of ten that makes a quotient integral, for divisors
    /// with every mix of twos, fives and a factor coprime to ten.
    #[test]
    fn terminating_matches_scaled_remainder() {
        let mut seed = 40487u64;
        let mut sample = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            u128::from(seed)
        };
        for rest in [1u128, 3, 7, 49, 1_000_000_007, (1 << 61) - 1] {
            for fives in 1..=20 {
                for twos in [0, 1, 2, 7, 19] {
                    let d = (rest * 5u128.pow(fives)) << twos;
                    let near = [0, 1, rest - 1, rest, 3 * rest, d - 1, d, d + rest];
                    for n in near.into_iter().chain([sample(), rest * sample()]) {
                        // The divisor has at most 20 factors of each prime.
                        let want = (0..=20u32).find_map(|k| {
                            let m = BigUint::from(n) * ten(k as usize);
                            (&m % d == BigUint::ZERO).then(|| (m / d, k))
                        });
                        let want = want.and_then(|(q, k)| Some((Small(q.try_into().ok()?), k)));
                        assert_eq!(Small(n).terminating(d), want, "{n} / {d}");
                    }
                }
            }
        }
    }

    /// Quotient, inexactness and midpoint against the defining division.
    #[test]
    fn discard_matches_division() {
        for n in [39usize, 40, 63, 64, 65, 128, 200] {
            let d = ten(n);
            let half = &d >> 1usize;
            for q in [0u32, 1, 7, 1_000_000_007] {
                let base = &d * q;
                for r in [
                    BigUint::ZERO,
                    1u8.into(),
                    BigUint::from(1u8) << (n - 1),
                    &half - 1u8,
                    half.clone(),
                    &half + 1u8,
                    &d - 1u8,
                ] {
                    let c = Coeff::from(&base + &r);
                    for sticky in [false, true] {
                        let got = c.discard(n as i64, sticky);
                        let side = (&r << 1usize).cmp(&d).then(sticky.cmp(&false));
                        let inexact = sticky || r != BigUint::ZERO;
                        assert_eq!((&got.0, got.1), (&Coeff::from(BigUint::from(q)), inexact));
                        if inexact {
                            assert_eq!(got.2, side, "{n} {q} {r}");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn long_roots_match_long_division() {
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        for bits in [8192usize, 8193, 9000, 16_384, 20_001, 65_537] {
            // Ones, a single bit and mixed bits, each around a square.
            let mut mixed = BigUint::from(1u8);
            while mixed.bits() < bits as u64 {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                mixed = (mixed << 64usize) + x;
            }
            let one = BigUint::from(1u8);
            for q in [&one << bits, (&one << bits) - 1u8, mixed] {
                let square = &q * &q;
                assert_eq!(root(&square), (q.clone(), true));
                assert_eq!(root(&(&square - 1u8)), (&q - 1u8, false));
                assert_eq!(root(&(&square + 1u8)), (q.clone(), false));
                // The last integer below the next square, and an odd length.
                assert_eq!(root(&(&square + (&q << 1usize))), (q.clone(), false));
                let odd = (&square << 1usize) + 1u8;
                assert_eq!(root(&odd).0, odd.sqrt());
            }
        }
    }

    #[test]
    fn split_digits_match_direct_conversion() {
        let digits: Vec<u8> = (0..40_000u32).map(|i| (i * i / 7 % 10) as u8).collect();
        for n in [1, 2, 2047, 2048, 2049, 4095, 4096, 4097, 6144, 8193, 40_000] {
            for s in [digits.get(..n).unwrap(), &vec![9; n], &vec![0; n]] {
                assert_eq!(
                    from_digits(s).map(|x| x.big()),
                    BigUint::from_radix_be(s, 10),
                    "{n}"
                );
            }
        }
        assert_eq!(
            from_digits(&[]).map(|x| x.big()),
            BigUint::from_radix_be(&[], 10)
        );
        assert_eq!(from_digits(&[1, 10]), None);
    }

    #[test]
    fn factors_stop_at_the_limit() {
        for count in [0u32, 1, 2, 3, 4, 7, 100, 129] {
            for limit in [0u64, 1, 2, 5, 64, 100, u64::MAX] {
                let mut n = BigUint::from(5u8).pow(count) * 7u8;
                let taken = fives(&mut n, limit);
                assert_eq!(taken, limit.min(count.into()));
                assert_eq!(n, BigUint::from(5u8).pow(count - taken as u32) * 7u8);
            }
        }
        let mut zero = BigUint::ZERO;
        assert_eq!(fives(&mut zero, u64::MAX), 0);
    }

    #[test]
    fn strip_across_multiple_limbs() {
        let mut n = Coeff::from(BigUint::from(10u8).pow(150) * 8u8);
        assert_eq!(n.strip(73), 73);
        assert_eq!(n, Coeff::from(ten(77) * 8u8));
        assert_eq!(n.strip(100), 77);
        assert_eq!(n, Small(8));
    }
}

#[cfg(test)]
#[cfg(feature = "apd")]
mod check;

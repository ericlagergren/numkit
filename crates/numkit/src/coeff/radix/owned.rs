//! Kernels that consume a promoted coefficient. Preserve the allocation
//! while the result stays promoted, subject to the usual packing policy.

mod columns;
mod fma;
mod high;

use alloc::vec::Vec;

use super::{
    Coeff, LimbScratch, SHIFTS, add, len, long, short, split, sub, update, update_in, write_product,
};
#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, Global};
use crate::limbs::TEN;

/// Pack a short quotient without allocating a result vector.
fn inline_words(words: &[u64]) -> Option<u128> {
    words.iter().rev().try_fold(0u128, |q, &word| {
        q.checked_mul(super::B)?.checked_add(u128::from(word))
    })
}

/// Multiply by 10^places, moving high words before overwriting low ones.
fn scale<#[cfg(has_allocator_api)] A: Allocator + Clone>(
    a: &mut allocated!(A, Vec, u64),
    places: usize,
) {
    let count = places / 19;
    if count != 0 {
        let n = a.len();
        if n + count > a.capacity() {
            // Growing and then shifting would copy every word twice.
            let extra = usize::from(!places.is_multiple_of(19));
            let mut out = vec_in!(n + count + extra, a.allocator().clone());
            out.resize(count, 0);
            out.extend_from_slice(a);
            *a = out;
        } else {
            a.resize(n + count, 0);
            a.copy_within(..n, count);
            a[..count].fill(0);
        }
    }
    let factor = TEN[places % 19];
    if factor != 1 {
        multiply_word(a, factor);
    }
}

/// A single row can overwrite each input immediately after reading it.
fn multiply_word<#[cfg(has_allocator_api)] A: Allocator + Clone>(
    a: &mut allocated!(A, Vec, u64),
    factor: u64,
) {
    let mut carry = 0;
    for x in &mut *a {
        // Split independent products first. Only the cheaper decimal
        // addition depends on the preceding word.
        let (high, low) = split(*x as u128 * factor as u128);
        let (word, over) = add(low, carry, false);
        *x = word;
        carry = high + u64::from(over);
    }
    if carry != 0 {
        a.push(carry);
    }
}

/// Add or subtract b times a decimal power. Feed the scaled digits
/// directly into the sum, including a possible high word.
fn combine<const SUB: bool>(
    #[cfg(has_allocator_api)] a: &mut Vec<u64, impl Allocator>,
    #[cfg(not(has_allocator_api))] a: &mut Vec<u64>,
    b: &[u64],
    places: usize,
) -> bool {
    let count = places / 19;
    let n = count + b.len();
    if n > a.len() {
        a.resize(n, 0);
    }
    if places.is_multiple_of(19) {
        return update::<SUB>(&mut a[count..], b);
    }
    let mut high = 0;
    let mut carry = false;
    let factor = TEN[places % 19] as u128;
    for (slot, &word) in a[count..].iter_mut().zip(b) {
        let (next, low) = split(word as u128 * factor + high as u128);
        high = next;
        (*slot, carry) = if SUB {
            sub(*slot, low, carry)
        } else {
            add(*slot, low, carry)
        };
    }
    if high == 0 {
        return update_in::<SUB>(&mut a[n..], &[], carry);
    }
    if n == a.len() {
        a.push(0);
    }
    update_in::<SUB>(&mut a[n..], &[high], carry)
}

/// Number of words occupied after a decimal shift, including a partial word.
fn shifted_words(words: &[u64], places: usize) -> Option<usize> {
    let extra = words
        .last()
        .is_some_and(|&top| top >= TEN[19 - places % 19]);
    words
        .len()
        .checked_add(places / 19)?
        .checked_add(usize::from(extra))
}

/// Allow a possible carry on growth, but accept just the aligned width if
/// the allocator cannot supply the spare word.
fn reserve_alignment<#[cfg(has_allocator_api)] A: Allocator>(
    words: &mut allocated!(A, Vec, u64),
    width: usize,
    carry: bool,
) -> Option<()> {
    let additional = width - words.len();
    if carry && words.try_reserve_exact(additional + 1).is_ok() {
        return Some(());
    }
    words.try_reserve_exact(additional).ok()
}

/// Discard low digits in place, reading each neighbor before writing it.
/// The caller retains at least one digit. Report a nonzero discarded tail.
fn truncate<#[cfg(has_allocator_api)] A: Allocator + Clone>(
    a: &mut allocated!(A, Vec, u64),
    places: usize,
) -> bool {
    let count = places / 19;
    let mut lost = false;
    if count != 0 {
        lost = a[..count].iter().any(|&v| v != 0);
        a.copy_within(count.., 0);
        a.truncate(a.len() - count);
    }
    if !places.is_multiple_of(19) {
        let shift = SHIFTS[places % 19];
        let mut q = shift.quotient(a[0]);
        lost |= q * shift.divisor != a[0];
        for i in 1..a.len() {
            let next = a[i];
            let high = shift.quotient(next);
            a[i - 1] = shift.join(q, next, high);
            q = high;
        }
        let last = a.len() - 1;
        a[last] = q;
        a.truncate(len(a));
    }
    lost
}

impl Coeff {
    /// Exact coefficient for m × 2^e after finite_parts has cancelled
    /// common factors. Negative e contributes 5^(-e) at decimal exponent e.
    pub(crate) fn float_coefficient(m: u64, e: i32) -> Self {
        debug_assert!(m < 1 << 53);
        let mut k = e.unsigned_abs();
        let (base, chunk) = if e >= 0 {
            if e <= 128 - 53 {
                return Self::Small(u128::from(m) << e);
            }
            (2u64, 63)
        } else {
            // 5^56 exceeds u128, even for a one-bit significand.
            if k <= 55
                && let Some(n) = 5u128.pow(k).checked_mul(u128::from(m))
            {
                return Self::Small(n);
            }
            (5u64, 27)
        };

        // Both 2^63 and 5^27 are below the decimal radix. Each
        // multiplication can add at most one word to the final buffer.
        let mut words = Vec::with_capacity(1 + k.div_ceil(chunk) as usize);
        words.push(m);
        let factor = base.pow(chunk);
        while k >= chunk {
            multiply_word(&mut words, factor);
            k -= chunk;
        }
        if k != 0 {
            multiply_word(&mut words, base.pow(k));
        }
        Self::pack(words)
    }

    /// Align and combine two magnitudes. A final borrow leaves the
    /// complement of the result in a, so reverse its sign and negate it.
    pub(crate) fn accumulate(mut a: Vec<u64>, b: &Self, gap: i64, subtract: bool) -> (Self, bool) {
        Self::accumulate_into(&mut a, b, gap, subtract)
    }

    /// Keep temporary words available even when the sum cancels.
    fn accumulate_into(a: &mut Vec<u64>, b: &Self, gap: i64, subtract: bool) -> (Self, bool) {
        Self::combine_words(a, b.words(&mut [0; 3]), gap, subtract)
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Coeff) {
    /// Combine coefficients of up to three words and acquire the result
    /// buffer only if the exact magnitude cannot fit inline.
    pub(crate) fn sum_stack_words(
        a: &[u64],
        b: &[u64],
        subtract: bool,
        destination: impl FnOnce() -> allocated!(A, Vec, u64),
    ) -> Option<(Self, bool)> {
        let reversed = subtract && (a.len() < b.len() || (a.len() == b.len() && super::less(a, b)));
        let (a, b) = if reversed || a.len() < b.len() {
            (b, a)
        } else {
            (a, b)
        };
        let mut words = [0; 4];
        let n = a.len();
        words[..n].copy_from_slice(a);
        if subtract {
            let borrow = update::<true>(&mut words[..n], b);
            debug_assert!(!borrow);
        } else {
            words[n] = u64::from(update::<false>(&mut words[..n], b));
        }
        let words = &words[..len(&words)];
        let result = if let Some(q) = inline_words(words) {
            Self::Small(q)
        } else {
            let mut out = destination();
            out.try_reserve_exact(words.len()).ok()?;
            out.extend_from_slice(words);
            Self::Large(out)
        };
        Some((result, reversed))
    }

    /// Reserve the alignment in the result's allocator before writing words.
    pub(crate) fn try_combine_words(
        a: &mut allocated!(A, Vec, u64),
        b: &[u64],
        gap: i64,
        subtract: bool,
    ) -> Option<(Self, bool)> {
        let left_zero = a.as_slice() == [0];
        let right_zero = b == [0];
        let mut left = if gap > 0 && !left_zero {
            usize::try_from(gap).ok()?
        } else {
            0
        };
        let right = if gap < 0 && !right_zero {
            usize::try_from(gap.unsigned_abs()).ok()?
        } else {
            0
        };
        let width = shifted_words(a, left)?.max(shifted_words(b, right)?);
        if width > a.capacity() {
            let carry = !subtract
                && !left_zero
                && !right_zero
                && left / 19 < b.len()
                && right / 19 < a.len();
            if left >= 19 {
                // Copy the old magnitude directly to its shifted position.
                let mut words = vec_in!(0, a.allocator().clone());
                reserve_alignment(&mut words, width, carry)?;
                words.resize(left / 19, 0);
                words.extend_from_slice(a);
                *a = words;
                left %= 19;
            } else {
                reserve_alignment(a, width, carry)?;
            }
        }
        if left != 0 {
            scale(a, left);
        }
        let (reversed, carry) = Self::combine_aligned(a, b, right, subtract);
        if carry {
            a.try_reserve_exact(1).ok()?;
            a.push(1);
        }
        Some((Self::pack_reusing(a), reversed))
    }

    /// Combine borrowed digits with the output buffer and report a sign reversal.
    pub(crate) fn combine_words(
        a: &mut allocated!(A, Vec, u64),
        b: &[u64],
        gap: i64,
        subtract: bool,
    ) -> (Self, bool) {
        if gap > 0 && a.as_slice() != [0] {
            scale(a, gap as usize);
        }
        let (reversed, carry) = Self::combine_aligned(a, b, (-gap).max(0) as usize, subtract);
        if carry {
            a.push(1);
        }
        (Self::pack_reusing(a), reversed)
    }

    /// Combine magnitudes after alignment, returning reversal and carry.
    fn combine_aligned(
        a: &mut allocated!(A, Vec, u64),
        b: &[u64],
        places: usize,
        subtract: bool,
    ) -> (bool, bool) {
        if b == [0] {
            return (false, false);
        }
        if subtract {
            let borrow = combine::<true>(a, b, places);
            if borrow {
                let mut c = false;
                for digit in &mut *a {
                    (*digit, c) = sub(0, *digit, c);
                }
            }
            (borrow, false)
        } else {
            (false, combine::<false>(a, b, places))
        }
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Coeff) {
    /// Preserve the left operand as the product buffer. Wider kernels
    /// require disjoint inputs, so save the original row before writing.
    pub(crate) fn product_owned(a: &mut allocated!(A, Vec, u64), b: &[u64]) {
        if let &[word] = b {
            multiply_word(a, word);
            return;
        }
        let mut scratch = LimbScratch(vec_in!(0, a.allocator().clone()));
        if a.capacity() < a.len() + b.len() {
            let mut words = vec_in!(a.len() + b.len(), a.allocator().clone());
            words.resize(a.len() + b.len(), 0);
            write_product(&mut words, a, b, &mut scratch);
            words.truncate(len(&words));
            *a = words;
            return;
        }
        let mut local = [0; 16];
        let saved;
        let left = if a.len() <= local.len() {
            let row = &mut local[..a.len()];
            row.copy_from_slice(a);
            &*row
        } else {
            saved = a.clone();
            saved.as_slice()
        };
        a.clear();
        a.resize(left.len() + b.len(), 0);
        write_product(a, left, b, &mut scratch);
        a.truncate(len(a));
    }

    /// The default 16-digit division needs 17 or 18 quotient digits.
    /// The scaled dividend is at most one word longer than the divisor,
    /// so the quotient and the extra leading zero fit in two words.
    pub(crate) fn quotient_owned(
        a: &mut allocated!(A, Vec, u64),
        v: &[u64],
        shift: i64,
    ) -> (u128, bool) {
        let mut sticky = false;
        if shift < 0 {
            sticky = truncate(a, (-shift) as usize);
        } else {
            scale(a, shift as usize);
        }
        let mut q = [0; 2];
        if let &[word] = v {
            sticky |= short(a, word, &mut q) != 0;
        } else {
            let n = a.len() - v.len() + 1;
            long(a, v, &mut q[..n]);
            sticky |= len(&a[..v.len()]) != 0;
        }
        debug_assert_eq!(q[1], 0);
        (q[0] as u128, sticky)
    }

    /// Align the dividend in its own storage and reduce in place.
    pub(crate) fn remainder_owned(a: &mut allocated!(A, Vec, u64), b: &[u64], gap: i64) -> Self {
        let mut scaled;
        let v = if gap < 0 {
            scaled = vec_in!(
                b.len() + (-gap as usize).div_ceil(19),
                a.allocator().clone()
            );
            scaled.extend_from_slice(b);
            scale(&mut scaled, (-gap) as usize);
            scaled.as_slice()
        } else {
            scale(a, gap as usize);
            b
        };
        if a.len() >= v.len() {
            let n = a.len() - v.len() + 1;
            if v.len() >= 2 && n <= 2 {
                long(a, v, &mut [0; 2][..n]);
            } else {
                let mut scratch = LimbScratch(vec_in!(0, a.allocator().clone()));
                scratch.reduce_in_place(a, v);
            }
            a.truncate(v.len());
        }
        Self::pack_reusing(a)
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Coeff) {
    /// Scale the owned buffer in place, promoting an inline value only when necessary.
    pub(crate) fn scale_owned(
        self,
        places: usize,
        #[cfg(has_allocator_api)] allocator: &A,
    ) -> Self {
        if places == 0 || matches!(self, Self::Small(0)) {
            return self;
        }
        let mut words = match self {
            Self::Large(w) => w,
            Self::Small(n) => {
                if places <= 38
                    && let Some(scaled) = n.checked_mul(10u128.pow(places as u32))
                {
                    return Self::Small(scaled);
                }
                let mut w = vec_in!(places / 19 + 4, allocator.clone());
                w.extend_from_slice(self.words(&mut [0; 3]));
                w
            }
        };
        scale(&mut words, places);
        Self::Large(words)
    }

    /// Largest p-digit coefficient for a finite overflow result.
    pub(crate) fn nines(p: usize, #[cfg(has_allocator_api)] allocator: &A) -> Self {
        if p <= 38 {
            return Self::Small(10u128.pow(p as u32) - 1);
        }
        let mut words = vec_in!(p.div_ceil(19), allocator.clone());
        words.resize(p / 19, super::BASE - 1);
        if !p.is_multiple_of(19) {
            words.push(TEN[p % 19] - 1);
        }
        Self::Large(words)
    }

    /// The result already owns its coefficient. Classify the tail before
    /// overwriting it in place.
    pub(crate) fn discard_owned(
        self,
        cut: i64,
        sticky: bool,
        digits: i64,
    ) -> (Self, bool, core::cmp::Ordering) {
        use core::cmp::Ordering;
        if cut == 0 {
            return (self, sticky, Ordering::Less);
        }
        let mut a = match self {
            Self::Large(a) => a,
            Self::Small(n) => {
                // Even u128::MAX is less than half of 10^39.
                if cut > 38 {
                    return (Self::Small(0), sticky || n != 0, Ordering::Less);
                }
                let d = crate::bounded::compact::POW10[cut as usize];
                let r = n % d;
                return (
                    Self::Small(n / d),
                    sticky || r != 0,
                    r.cmp(&(d / 2)).then(sticky.cmp(&false)),
                );
            }
        };
        if cut > digits {
            return (Self::Small(0), true, Ordering::Less);
        }
        let (lost, half) = super::discarded(&a, cut as usize);
        truncate(&mut a, cut as usize);
        let q = Self::pack_reusing(&mut a);
        (q, lost || sticky, half.then(sticky.cmp(&false)))
    }
}

/// Reusable temporary storage for decimal arithmetic.
///
/// Pass the same scratch buffers to [`mul_into_with_scratch`](crate::Context::mul_into_with_scratch),
/// [`fma_into_with_scratch`](crate::Context::fma_into_with_scratch),
/// [`div_into_with_scratch`](crate::Context::div_into_with_scratch) or
/// [`rem_into_with_scratch`](crate::Context::rem_into_with_scratch).
/// Each result borrows only its destination.
///
/// ```
/// # #[cfg(feature = "apd")] {
/// use numkit::{Context, Decimal, Scratch};
///
/// let mut ctx = Context::new(100)?;
/// let mut scratch = Scratch::new();
/// let mut out = Decimal::ZERO;
/// let mut other = Decimal::ZERO;
/// let three = Decimal::from(3);
/// let third = ctx.div_into_with_scratch(&mut out, &Decimal::ONE, &three, &mut scratch);
/// ctx.mul_into_with_scratch(&mut other, third, &three, &mut scratch);
/// assert!(other < Decimal::ONE);
/// # }
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// Repeated large Barrett divisions can retain up to 768 KiB for one
/// divisor and its reciprocal. Large multiplications can separately retain
/// up to 768 KiB for three root tables, in addition to temporary storage.
/// Dropping `Scratch` releases its buffers to their allocator.
/// Conversions, fallback arithmetic and the result itself may still allocate
/// through the global allocator.
pub struct Scratch<#[cfg(has_allocator_api)] A: Allocator = Global> {
    /// One-shot destinations do not retain precomputation.
    retain: bool,
    /// Canonical base-10^19 divisor followed by floor(B^(2m)/d).
    prepared: allocated!(A, Vec, u64),
    /// Three immutable prime tables between growth steps.
    roots: allocated!(A, Vec, u64),
    /// Scaled dividend or modulus.
    temp: allocated!(A, Vec, u64),
    /// Recursive multiplication and division scratch.
    scratch: allocated!(A, LimbScratch),
}

impl<#[cfg(has_allocator_api)] A: Allocator> core::fmt::Debug for allocated!(A, Scratch) {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("Scratch")
            .field("roots_capacity", &self.roots.capacity())
            .field("prepared_capacity", &self.prepared.capacity())
            .field("temp_capacity", &self.temp.capacity())
            .field("scratch_capacity", &self.scratch.0.capacity())
            .finish()
    }
}

impl Default for Scratch {
    fn default() -> Self {
        Self::new()
    }
}

impl Scratch {
    /// Create empty scratch buffers. Storage grows on demand.
    pub const fn new() -> Self {
        Self {
            retain: true,
            roots: Vec::new(),
            prepared: Vec::new(),
            temp: Vec::new(),
            scratch: LimbScratch(Vec::new()),
        }
    }
}

#[cfg(has_allocator_api)]
impl<A: Allocator + Clone> Scratch<A> {
    /// Use `allocator` for all temporary buffers. Available since Rust 1.100.
    /// Pass a shared reference to borrow an arena without cloning the arena.
    pub fn new_in(allocator: A) -> Self {
        Self {
            retain: true,
            roots: Vec::new_in(allocator.clone()),
            prepared: Vec::new_in(allocator.clone()),
            temp: Vec::new_in(allocator.clone()),
            scratch: LimbScratch(Vec::new_in(allocator)),
        }
    }

    /// The allocator used for temporary storage.
    pub fn allocator(&self) -> &A {
        self.temp.allocator()
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Scratch) {
    /// Disable retention on temporary workspaces used inside one-shot APIs.
    pub(crate) const fn transient(mut self) -> Self {
        self.retain = false;
        self
    }

    /// Reuse a plan only for a product already eligible for the transform.
    fn plan(&mut self, m: usize, n: usize, square: bool) -> bool {
        use super::ntt::{MAX_PLAN, packed, prefix, prepare};

        let balanced = m == n;
        let n = m.min(n);
        let native = if balanced { prefix(n) } else { n };
        let use_transform = if square {
            super::square::use_transform(native)
        } else {
            super::use_transform(n)
        };
        if !self.retain || !use_transform {
            return false;
        }
        let length = if !square && balanced && packed::preferred(n, native) {
            packed::length(n)
        } else {
            super::transform_len(native)
        };
        if length > MAX_PLAN {
            return false;
        }
        if self.roots.len() < 3 * length {
            let mut roots = vec_in!(3 * length, self.temp.allocator().clone());
            roots.resize(3 * length, 0);
            prepare(&mut roots);
            self.roots = roots;
        }
        true
    }

    /// Compute a product using only the temporary allocator.
    fn temp_product(&mut self, a: &[u64], b: &[u64]) {
        self.temp.clear();
        self.temp.resize(a.len() + b.len(), 0);
        let planned = self.plan(a.len(), b.len(), super::square::same_operands(a, b));
        super::write_planned(
            &mut self.temp,
            a,
            b,
            &mut self.scratch,
            if planned { &self.roots } else { &[] },
        );
    }

    /// Keep a product that will round inline in scratch, including one
    /// explicit guard digit. Discard only digits below that guard.
    pub(crate) fn short_product(
        &mut self,
        a: &[u64],
        b: &[u64],
        keep: usize,
    ) -> (u128, usize, bool) {
        debug_assert!((1..=38).contains(&keep));
        self.temp_product(a, b);
        self.temp.truncate(len(&self.temp));
        let n = self.temp.len();
        // Both inputs are nonzero, so the leading limb has a logarithm.
        let digits = 19 * (n - 1) + 1 + self.temp[n - 1].ilog10() as usize;
        let drop = digits.saturating_sub(keep);
        let sticky = drop != 0 && truncate(&mut self.temp, drop);
        let coefficient = self
            .temp
            .iter()
            .rev()
            .fold(0u128, |n, &d| n * super::B + u128::from(d));
        (coefficient, drop, sticky)
    }

    /// Write the product directly into the result allocator, independently of scratch.
    pub(crate) fn write_mul<#[cfg(has_allocator_api)] D: Allocator>(
        &mut self,
        words: &mut allocated!(D, Vec, u64),
        a: &[u64],
        b: &[u64],
    ) {
        words.clear();
        words.resize(a.len() + b.len(), 0);
        let planned = self.plan(a.len(), b.len(), super::square::same_operands(a, b));
        super::write_planned(
            words,
            a,
            b,
            &mut self.scratch,
            if planned { &self.roots } else { &[] },
        );
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Scratch) {
    /// Certify the floor and a nonzero tail with one leading division.
    pub(crate) fn inexact_prefix<#[cfg(has_allocator_api)] D: Allocator + Clone>(
        &mut self,
        out: &mut allocated!(D, Vec, u64),
        a: &[u64],
        b: &[u64],
        shift: i64,
        digits: usize,
    ) -> Option<allocated!(D, Coeff)> {
        let keep = digits.div_ceil(19) + 3;
        if a.len().min(b.len()) / 2 < keep {
            return None;
        }
        let shift = shift + 19 * (a.len() as i64 - b.len() as i64);
        let x = &a[a.len() - keep..];
        let y = &b[b.len() - keep..];
        self.temp.clear();
        self.temp.extend_from_slice(x);
        let places = shift.max(0) as usize;
        if shift < 0 {
            truncate(&mut self.temp, (-shift) as usize);
        } else {
            scale(&mut self.temp, places);
        }
        let k = self.temp.len().checked_sub(keep)?;
        if k >= keep {
            return None;
        }
        let (q, work) = self
            .scratch
            .words(keep + super::division_space(k, keep))
            .split_at_mut(keep);
        q.fill(0);
        super::divide_many(&mut self.temp, y, &mut q[..=k], work);

        // Write the scaled ratio as (q*y + r + e)/(y + f), where
        // 0 <= f < 1 and 0 <= e < T = 10^places. A negative shift
        // truncates x first, so the entire numerator error is below 1.
        // If r >= q and r + T <= y then 0 < r + e - q*f < y + f.
        // For q = 0, positivity follows from the nonzero dividend.
        let r = &mut self.temp[..keep];
        if super::less(r, q)
            || update::<false>(&mut r[places / 19..], &[TEN[places % 19]])
            || super::less(y, r)
        {
            return None;
        }
        let words = &q[..len(q)];
        if let Some(v) = inline_words(words) {
            return Some(Coeff::Small(v));
        }
        out.clear();
        out.extend_from_slice(words);
        Some(Coeff::pack_reusing(out))
    }

    /// Scale the dividend in scratch and write a guarded quotient directly to
    /// the destination. Report sticky digits and any exact zeros removed.
    pub(crate) fn write_quotient<#[cfg(has_allocator_api)] D: Allocator + Clone>(
        &mut self,
        out: &mut allocated!(D, Vec, u64),
        a: &[u64],
        d: &[u64],
        shift: i64,
    ) -> (allocated!(D, Coeff), bool, usize) {
        self.temp.clear();
        let (mut sticky, discarded) = if shift < 0 {
            let places = (-shift) as usize;
            let (discarded, retained) = a.split_at(places / 19);
            self.temp.extend_from_slice(retained);
            (truncate(&mut self.temp, places % 19), discarded)
        } else {
            self.temp.extend_from_slice(a);
            scale(&mut self.temp, shift as usize);
            (false, &[][..])
        };
        let k = self.temp.len() - d.len();
        let mut small = [0; 3];
        let words = if k < small.len() {
            &mut small[..=k]
        } else {
            out.resize(k + 1, 0);
            out.as_mut_slice()
        };
        if let &[word] = d {
            sticky |= short(&self.temp, word, words) != 0;
        } else {
            let m = d.len();
            let space = super::division_space(k, m);
            // One full window can use a cached inverse. The higher
            // threshold only pays for constructing a new one. Include
            // every coefficient word, even low zeros, in the cache key.
            let size = 2 * m + 2;
            let hit = k >= m && self.prepared.len() == size && self.prepared[..m] == *d;
            if self.retain
                && m <= (768 * 1024 / 8 - 2) / 2
                && (hit || super::use_inverse(self.temp.len(), m))
            {
                // On a hit, division_space can describe a smaller recursive
                // workspace. The original inversion already reserved this size.
                let s = self.scratch.words(super::inverse::space(m) - (m + 2));
                if !hit {
                    self.prepared.clear();
                    if self.prepared.capacity() < size {
                        self.prepared = vec_in!(size, self.temp.allocator().clone());
                    }
                    self.prepared.resize(size, 0);
                    super::inverse::invert(d, &mut self.prepared[m..], s);
                    self.prepared[..m].copy_from_slice(d);
                }
                super::inverse::windows(&mut self.temp, d, words, Some(&self.prepared[m..]), s);
                sticky |= len(&self.temp[..m]) != 0;
            } else {
                sticky |= super::divide_sticky(&mut self.temp, d, words, self.scratch.words(space));
            }
        }
        // The remainder of a / (d × 10^places) is the truncated
        // dividend's remainder × 10^places plus the discarded digits.
        sticky = sticky || discarded.iter().any(|&word| word != 0);
        if k < small.len() {
            if let Some(mut q) = inline_words(&small) {
                let mut removed = 0;
                if !sticky {
                    while removed < shift && q.is_multiple_of(10) {
                        q /= 10;
                        removed += 1;
                    }
                }
                return (Coeff::Small(q), sticky, removed as usize);
            }
            // Strip the extra scale before moving an exact quotient out of
            // the stack buffer. Its reduced coefficient may fit inline.
            let mut words = small.as_slice();
            let mut removed = 0;
            let mut reduced;
            if !sticky && shift > 0 {
                removed = super::trailing(words, shift as usize);
                words = &words[removed / 19..];
                if !removed.is_multiple_of(19) {
                    reduced = [0; 3];
                    SHIFTS[removed % 19].apply(words, &mut reduced);
                    words = &reduced[..words.len()];
                }
                if removed != 0
                    && let Some(q) = inline_words(words)
                {
                    return (Coeff::Small(q), false, removed);
                }
            }
            out.clear();
            out.extend_from_slice(words);
            return (Coeff::pack_reusing(out), sticky, removed);
        }
        if !sticky && shift > 0 {
            out.truncate(len(out));
            let zeros = super::trailing(out, shift as usize);
            truncate(out, zeros);
            return (Coeff::pack_reusing(out), sticky, zeros);
        }
        (Coeff::pack_reusing(out), sticky, 0)
    }

    /// Compute a × 10^gap mod b without materializing the exponent gap.
    /// Each bit squares the accumulated power of ten and optionally appends
    /// a decimal zero. Only the final reduction needs the dividend.
    pub(crate) fn shifted_remainder<#[cfg(has_allocator_api)] D: Allocator + Clone>(
        &mut self,
        out: &mut allocated!(D, Vec, u64),
        a: &[u64],
        b: &[u64],
        gap: u64,
    ) -> allocated!(D, Coeff) {
        out.clear();
        out.push(1);
        for bit in (0..gap.ilog2() + 1).rev() {
            self.temp.clear();
            self.temp.resize(2 * out.len(), 0);
            write_product(&mut self.temp, out, out, &mut self.scratch);
            self.temp.truncate(len(&self.temp));
            if gap >> bit & 1 != 0 {
                multiply_word(&mut self.temp, 10);
            }
            if self.temp.len() >= b.len() {
                self.scratch.reduce_in_place(&mut self.temp, b);
                self.temp.truncate(b.len());
            }
            let n = len(&self.temp);
            if n == 0 {
                return Coeff::Small(0);
            }
            out.clear();
            out.extend_from_slice(&self.temp[..n]);
        }
        self.temp.clear();
        self.temp.resize(a.len() + out.len(), 0);
        write_product(&mut self.temp, a, out, &mut self.scratch);
        if self.temp.len() >= b.len() {
            self.scratch.reduce_in_place(&mut self.temp, b);
            self.temp.truncate(b.len());
        }
        out.clear();
        out.extend_from_slice(&self.temp);
        Coeff::pack_reusing(out)
    }

    /// Leave the remainder in the result allocator. The quotient length
    /// determines whether an integer quotient fits the context precision.
    pub(crate) fn write_remainder<#[cfg(has_allocator_api)] D: Allocator + Clone>(
        &mut self,
        out: &mut allocated!(D, Vec, u64),
        a: &[u64],
        b: &[u64],
        gap: i64,
    ) -> (allocated!(D, Coeff), usize) {
        out.clear();
        out.extend_from_slice(a);
        let mut d = b;
        let mut digits = 1;
        if gap < 0 {
            self.temp.clear();
            self.temp.extend_from_slice(d);
            scale(&mut self.temp, (-gap) as usize);
            d = &self.temp;
        } else {
            scale(out, gap as usize);
        }
        if out.len() >= d.len() {
            let q = self.scratch.reduce_in_place(out, d);
            let n = len(q);
            if n != 0 {
                digits = 19 * (n - 1) + q[n - 1].ilog10() as usize + 1;
            }
            out.truncate(d.len());
        }
        (Coeff::pack_reusing(out), digits)
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, LimbScratch) {
    /// Overwrite the low divisor-width words with the remainder.
    fn reduce_in_place(&mut self, out: &mut [u64], d: &[u64]) -> &[u64] {
        let k = out.len() - d.len();
        let space = if d.len() == 1 {
            0
        } else {
            super::division_space(k, d.len())
        };
        let (q, s) = self.words(k + 1 + space).split_at_mut(k + 1);
        if let &[word] = d {
            out[0] = short(out, word, q);
        } else {
            super::divide_many(out, d, q, s);
        }
        q
    }
}

/// A larger table must serve smaller transforms and survive oversized
/// operations without an unbounded allocation or a change in its stride.
#[test]
fn plan_retention() {
    let mut s = Scratch::new();
    assert!(!s.plan(32, 32, false));
    assert!(s.roots.is_empty());
    // Reuse the same stride for a packed cyclic plan and a native plan.
    let packed = 863;
    let native = 576;
    assert!(super::ntt::packed::preferred(packed, packed));
    assert!(!super::ntt::packed::preferred(native, native));
    assert!(s.plan(packed, packed, false));
    assert_eq!(s.roots.len(), 3 * 2048);
    let small = s.roots.as_ptr();
    assert!(s.plan(native, native, false));
    assert_eq!(s.roots.as_ptr(), small);
    assert!(s.plan(16384, 16384, false));
    assert_eq!(s.roots.len(), 3 * super::ntt::MAX_PLAN);
    let ptr = s.roots.as_ptr();
    assert!(s.plan(20485, 20485, false));
    assert!(!s.plan(20700, 20700, false));
    assert!(s.plan(1024, 3072, false));
    assert!(!s.plan(20485, 20485, true));
    assert!(s.plan(1024, 1024, true));
    assert_eq!(s.roots.as_ptr(), ptr);
    assert_eq!(s.roots.len(), 3 * super::ntt::MAX_PLAN);
    let mut once = Scratch::new().transient();
    assert!(!once.plan(1024, 3072, false));
    assert!(once.roots.is_empty());
}

#[test]
fn guarded_quotient_keeps_only_the_retained_dividend_words() {
    let mut dividend = alloc::vec![0; 257];
    let mut scratch = Scratch::new();
    let mut out = Vec::new();
    let shift = -(19 * 256 + 1);
    // The three nonzero remainders occur in a discarded word, a partial
    // word, and the retained dividend's division, respectively.
    for (head, tail, sticky) in [
        (200, 0, false),
        (200, 1, true),
        (201, 0, true),
        (210, 0, true),
    ] {
        dividend[256] = head;
        dividend[0] = tail;
        let result = scratch.write_quotient(&mut out, &dividend, &[2], shift);
        assert_eq!(result, (Coeff::Small(10), sticky, 0));
        assert!(scratch.temp.capacity() < dividend.len());
    }
}

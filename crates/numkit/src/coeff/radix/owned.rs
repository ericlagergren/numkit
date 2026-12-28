//! Kernels that consume a promoted coefficient. Preserve the allocation
//! while the result stays promoted, subject to the usual packing policy.

use alloc::vec::Vec;

use super::{
    Coeff, LimbScratch, SHIFTS, add, len, long, short, split, sub, update, update_in, write_product,
};
#[cfg(has_allocator_api)]
use crate::allocator::{Allocator, Global};
use crate::limbs::TEN;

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

/// Discard low digits in place, reading each neighbor before writing it.
/// The caller retains at least one digit. Report a nonzero discarded tail.
fn truncate<#[cfg(has_allocator_api)] A: Allocator + Clone>(
    a: &mut allocated!(A, Vec, u64),
    places: usize,
) -> bool {
    let count = places / 19;
    let mut lost = a[..count].iter().any(|&v| v != 0);
    a.copy_within(count.., 0);
    a.truncate(a.len() - count);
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
        if b == [0] {
            return (Self::pack_reusing(a), false);
        }
        let places = (-gap).max(0) as usize;
        let reversed = if subtract {
            let borrow = combine::<true>(a, b, places);
            if borrow {
                let mut c = false;
                for digit in &mut *a {
                    (*digit, c) = sub(0, *digit, c);
                }
            }
            borrow
        } else {
            if combine::<false>(a, b, places) {
                a.push(1);
            }
            false
        };
        (Self::pack_reusing(a), reversed)
    }
}

impl Coeff {
    /// Preserve the left operand as the product buffer. Wider kernels
    /// require disjoint inputs, so save the original row before writing.
    pub(crate) fn product_owned(mut a: Vec<u64>, b: &Self) -> Self {
        let mut buf = [0; 3];
        let b = b.words(&mut buf);
        if let &[word] = b {
            multiply_word(&mut a, word);
            return Self::pack(a);
        }
        if a.capacity() < a.len() + b.len() {
            // Growth already requires new storage. Read the old row
            // directly instead of making a second copy of it.
            return super::multiply(&a, b, &mut LimbScratch::default());
        }
        let mut local = [0; 16];
        let saved;
        let left = if a.len() <= local.len() {
            let row = &mut local[..a.len()];
            row.copy_from_slice(&a);
            &*row
        } else {
            saved = a.clone();
            saved.as_slice()
        };
        a.clear();
        a.resize(left.len() + b.len(), 0);
        write_product(&mut a, left, b, &mut LimbScratch::default());
        Self::pack(a)
    }

    /// The default 16-digit division needs 17 or 18 quotient digits.
    /// The scaled dividend is at most one word longer than the divisor,
    /// so the quotient and the extra leading zero fit in two words.
    pub(crate) fn quotient_owned(mut a: Vec<u64>, b: &Self, shift: i64) -> (Self, bool) {
        let mut sticky = false;
        if shift < 0 {
            sticky = truncate(&mut a, (-shift) as usize);
        } else {
            scale(&mut a, shift as usize);
        }
        let mut buf = [0; 3];
        let v = b.words(&mut buf);
        let mut q = [0; 2];
        if let &[word] = v {
            sticky |= short(&a, word, &mut q) != 0;
        } else {
            let n = a.len() - v.len() + 1;
            long(&mut a, v, &mut q[..n]);
            sticky |= len(&a[..v.len()]) != 0;
        }
        debug_assert_eq!(q[1], 0);
        (Self::Small(q[0] as u128), sticky)
    }

    /// Align the dividend in its own storage and reduce in place.
    pub(crate) fn remainder_owned(mut a: Vec<u64>, b: &Self, gap: i64) -> Self {
        let scaled;
        let modulus = if gap < 0 {
            scaled = b.scale((-gap) as usize);
            &scaled
        } else {
            scale(&mut a, gap as usize);
            b
        };
        // For nearby widths, the discarded quotient fits on the stack.
        let mut buf = [0; 3];
        let v = modulus.words(&mut buf);
        if a.len() < v.len() {
            return Self::Large(a);
        }
        let n = a.len() - v.len() + 1;
        if v.len() >= 2 && n <= 2 {
            long(&mut a, v, &mut [0; 2][..n]);
            a.truncate(v.len());
            return Self::pack(a);
        }
        LimbScratch::default().reduce(Self::Large(a), modulus)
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
/// # Ok::<(), numkit::InvalidContext>(())
/// ```
///
/// Dropping `Scratch` releases its buffers to their allocator.
/// Conversions, fallback arithmetic and the result itself may still allocate
/// through the global allocator.
pub struct Scratch<#[cfg(has_allocator_api)] A: Allocator = Global> {
    /// Scaled dividend or modulus.
    temp: allocated!(A, Vec, u64),
    /// Recursive multiplication and division scratch.
    scratch: allocated!(A, LimbScratch),
}

impl<#[cfg(has_allocator_api)] A: Allocator> core::fmt::Debug for allocated!(A, Scratch) {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("Scratch")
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
            temp: Vec::new(),
            scratch: LimbScratch(Vec::new()),
        }
    }
}

#[cfg(has_allocator_api)]
impl<A: Allocator + Clone> Scratch<A> {
    /// Use `allocator` for both temporary buffers. Available since Rust 1.100.
    /// Pass a shared reference to borrow an arena without cloning the arena.
    pub fn new_in(allocator: A) -> Self {
        Self {
            temp: Vec::new_in(allocator.clone()),
            scratch: LimbScratch(Vec::new_in(allocator)),
        }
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
        self.temp.clear();
        self.temp.resize(a.len() + b.len(), 0);
        write_product(&mut self.temp, a, b, &mut self.scratch);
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

    /// The allocator used for temporary storage.
    pub fn allocator(&self) -> &A {
        self.temp.allocator()
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Scratch) {
    /// Write the product directly into the result allocator, independently of scratch.
    pub(crate) fn write_mul<#[cfg(has_allocator_api)] D: Allocator>(
        &mut self,
        words: &mut allocated!(D, Vec, u64),
        a: &[u64],
        b: &[u64],
    ) {
        words.clear();
        words.resize(a.len() + b.len(), 0);
        write_product(words, a, b, &mut self.scratch);
    }
}

/// Global storage that can be transferred to the resulting decimal.
#[derive(Default)]
pub(crate) struct Destination {
    /// Reuse the previous coefficient until the new result takes ownership.
    pub(crate) words: Vec<u64>,
}

impl Destination {
    /// Copy the coefficient into the destination without cloning its Vec.
    pub(crate) fn copy(&mut self, a: &Coeff) -> Coeff {
        match a {
            Coeff::Small(n) => Coeff::Small(*n),
            Coeff::Large(v) => {
                self.words.clone_from(v);
                Coeff::Large(core::mem::take(&mut self.words))
            }
        }
    }

    /// Combine nonzero and zero magnitudes at the preferred exponent.
    pub(crate) fn sum(&mut self, a: &Coeff, b: &Coeff, gap: i64, subtract: bool) -> (Coeff, bool) {
        self.words.clear();
        self.words.extend_from_slice(a.words(&mut [0; 3]));
        Coeff::accumulate_into(&mut self.words, b, gap, subtract)
    }

    /// Multiply into the destination coefficient.
    pub(crate) fn product<#[cfg(has_allocator_api)] A: Allocator + Clone>(
        &mut self,
        work: &mut allocated!(A, Scratch),
        a: &Coeff,
        b: &Coeff,
    ) -> Coeff {
        self.multiply(work, a, b);
        Coeff::pack_reusing(&mut self.words)
    }

    /// Add directly into a nonzero product without first packing it.
    pub(crate) fn fused<#[cfg(has_allocator_api)] A: Allocator + Clone>(
        &mut self,
        work: &mut allocated!(A, Scratch),
        a: &Coeff,
        b: &Coeff,
        c: &Coeff,
        gap: i64,
        subtract: bool,
    ) -> (Coeff, bool) {
        self.multiply(work, a, b);
        self.words.truncate(len(&self.words));
        Coeff::accumulate_into(&mut self.words, c, gap, subtract)
    }

    /// Leave the full product in words, including any leading zero.
    fn multiply<#[cfg(has_allocator_api)] A: Allocator + Clone>(
        &mut self,
        work: &mut allocated!(A, Scratch),
        a: &Coeff,
        b: &Coeff,
    ) {
        let (mut left, mut right) = ([0; 3], [0; 3]);
        let (a, b) = (a.words(&mut left), b.words(&mut right));
        work.write_mul(&mut self.words, a, b);
    }

    /// Generate a guarded quotient. A negative shift truncates the
    /// dividend before division, so its low digits also contribute sticky.
    pub(crate) fn quotient<#[cfg(has_allocator_api)] A: Allocator + Clone>(
        &mut self,
        work: &mut allocated!(A, Scratch),
        a: &Coeff,
        b: &Coeff,
        shift: i64,
    ) -> (Coeff, bool, usize) {
        work.write_quotient(
            &mut self.words,
            a.words(&mut [0; 3]),
            b.words(&mut [0; 3]),
            shift,
        )
    }

    /// Compute the truncating remainder when the quotient is known to fit.
    pub(crate) fn remainder<#[cfg(has_allocator_api)] A: Allocator + Clone>(
        &mut self,
        work: &mut allocated!(A, Scratch),
        a: &Coeff,
        b: &Coeff,
        gap: i64,
    ) -> Coeff {
        work.write_remainder(
            &mut self.words,
            a.words(&mut [0; 3]),
            b.words(&mut [0; 3]),
            gap,
        )
        .0
    }
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Scratch) {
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
        self.temp.extend_from_slice(a);
        let mut sticky = false;
        if shift < 0 {
            sticky = truncate(&mut self.temp, (-shift) as usize);
        } else {
            scale(&mut self.temp, shift as usize);
        }
        let k = self.temp.len() - d.len();
        out.resize(k + 1, 0);
        if let &[word] = d {
            sticky |= short(&self.temp, word, out) != 0;
        } else {
            let s = self.scratch.words(super::division_space(k, d.len()));
            super::divide_many(&mut self.temp, d, out, s);
            sticky |= len(&self.temp[..d.len()]) != 0;
        }
        if !sticky && shift > 0 {
            out.truncate(len(out));
            let zeros = super::trailing(out, shift as usize);
            truncate(out, zeros);
            return (Coeff::pack_reusing(out), sticky, zeros);
        }
        (Coeff::pack_reusing(out), sticky, 0)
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
            let k = out.len() - d.len();
            let space = if d.len() == 1 {
                0
            } else {
                super::division_space(k, d.len())
            };
            let (q, s) = self.scratch.words(k + 1 + space).split_at_mut(k + 1);
            if let &[word] = d {
                out[0] = short(out, word, q);
            } else {
                super::divide_many(out, d, q, s);
            }
            let n = len(q);
            if n != 0 {
                digits = 19 * (n - 1) + q[n - 1].ilog10() as usize + 1;
            }
            out.truncate(d.len());
        }
        (Coeff::pack_reusing(out), digits)
    }
}

//! Certify a signed FMA from an exact product prefix and a clipped addend.

#[cfg(has_allocator_api)]
use super::Allocator;
use super::{Coeff, SHIFTS, Scratch, TEN, Vec, inline_words, len};
use crate::coeff::radix::BASE;

/// Information about the part of the addend below the product prefix.
#[derive(Clone, Copy)]
enum AddendTail<'a> {
    /// The addend lies on the product prefix's grid.
    Zero,
    /// At least one discarded digit is nonzero.
    Nonzero,
    /// Inspect whole discarded words only if they can resolve the rounding.
    Deferred(&'a [u64]),
}

/// Clip at a decimal position using only the surviving words. A wholly
/// discarded nonzero input yields canonical `[0]` and a known nonzero tail.
fn clip<'a, #[cfg(has_allocator_api)] A: Allocator>(
    words: &'a [u64],
    cut: u64,
    stack: &'a mut [u64; 8],
    temp: &'a mut allocated!(A, Vec, u64),
) -> Option<(&'a [u64], AddendTail<'a>)> {
    let Some(whole) = usize::try_from(cut / 19).ok().filter(|&n| n < words.len()) else {
        return Some((&[0], AddendTail::Nonzero));
    };
    let (low, head) = words.split_at(whole);
    let places = (cut % 19) as usize;
    let (head, partial) = if places == 0 {
        (head, 0)
    } else {
        let out = if let Some(slice) = stack.get_mut(..head.len()) {
            slice
        } else {
            if temp.len() < head.len() {
                temp.try_reserve_exact(head.len() - temp.len()).ok()?;
                temp.resize(head.len(), 0);
            }
            temp.get_mut(..head.len())?
        };
        let rem = SHIFTS.get(places)?.apply(head, out);
        (
            out.get(..len(out))
                .filter(|s| !s.is_empty())
                .unwrap_or(&[0]),
            rem,
        )
    };
    let tail = if partial != 0 || low.first().is_some_and(|&word| word != 0) {
        AddendTail::Nonzero
    } else if low.is_empty() {
        AddendTail::Zero
    } else {
        AddendTail::Deferred(low)
    };
    Some((head, tail))
}

/// Test whether the sum in prefix units has a sufficient rounding witness.
/// The signed prefix was combined exactly, then reflected if negative.
fn guard_tail(
    cut: usize,
    low_word: u64,
    product_tail: bool,
    addend_tail: AddendTail<'_>,
    subtract: bool,
    reversed: bool,
) -> Option<bool> {
    let p = u64::from(product_tail);
    let z = u64::from(!matches!(addend_tail, AddendTail::Zero));
    // Each nonzero discarded part is strictly between zero and one.
    let (below, above) = if subtract { (z, p) } else { (0, p + z) };
    let (below, above) = if reversed {
        (above, below)
    } else {
        (below, above)
    };
    if below == 0
        && above <= 1
        && (above == 0 || product_tail || matches!(addend_tail, AddendTail::Nonzero))
    {
        return Some(above != 0);
    }

    // A half-unit at the precision cut divides B up to one word. For
    // larger cuts use B, which divides every rounding boundary. If the
    // interval stays strictly inside this cell, it has fixed sign, digit
    // count, last retained digit, midpoint comparison and inexactness.
    // The same holds at a coarser Etiny cut. Round the prefix itself as
    // an interior representative, with no extra sticky bit.
    let step = if cut > 19 {
        BASE
    } else {
        5 * TEN.get(cut - 1)?
    };
    let rem = low_word % step;
    if rem > 0 && rem >= below && rem + above <= step {
        return Some(false);
    }

    if let AddendTail::Deferred(words) = addend_tail {
        let tail = if words.iter().any(|&word| word != 0) {
            AddendTail::Nonzero
        } else {
            AddendTail::Zero
        };
        return guard_tail(cut, low_word, product_tail, tail, subtract, reversed);
    }
    None
}

impl<#[cfg(has_allocator_api)] A: Allocator + Clone> allocated!(A, Scratch) {
    /// Certify `a*b ± z*10^gap` before handing a rounding witness to the
    /// caller. The stage stays in the scratch allocator through a retry.
    pub(crate) fn high_fma(
        &mut self,
        a: &[u64],
        b: &[u64],
        precision: usize,
        addend: (&[u64], i64, bool),
        finish: impl FnOnce(&allocated!(A, Coeff), i64, bool, bool) -> Option<()>,
    ) -> Option<()> {
        let (z, gap, subtract) = addend;
        // An inline leading product needs extra digits for the signed
        // residual. The wide kernel already leaves whole guard words.
        let request = if precision < 38 {
            precision + 3
        } else {
            precision
        };
        let h = request.div_ceil(19);
        let longer = a.len().max(b.len());
        if longer < 12 || longer < h || a.len() + b.len() < h + 8 {
            return None;
        }
        let prefix = h > super::high::DIAGONAL_LIMIT;
        if prefix {
            let keep = h + 3;
            if longer / 2 < keep {
                return None;
            }
            let width = a.len().min(keep) + b.len().min(keep);
            self.temp
                .try_reserve_exact(width.saturating_sub(self.temp.len()))
                .ok()?;
        }

        #[cfg(has_allocator_api)]
        let alloc = self.temp.allocator().clone();
        let empty = || vec_in!(0, alloc.clone());
        // The column kernel does not need temp, so reuse its allocation.
        // The prefix kernel needs temp for the recursive product itself.
        let mut words = if prefix {
            empty()
        } else {
            core::mem::replace(&mut self.temp, empty())
        };
        let result = (|| {
            words.clear();
            if request >= 38 {
                words.try_reserve_exact(h + 2).ok()?;
            }
            let (q, drop, product_tail) =
                self.high_product(a, b, request, || core::mem::replace(&mut words, empty()))?;
            let gap = gap.checked_sub(drop)?;
            let mut stack = [0; 8];
            let temp = if prefix {
                &mut self.temp
            } else {
                &mut self.scratch.0
            };
            let (z, tail) = if gap < 0 {
                clip(z, gap.unsigned_abs(), &mut stack, temp)?
            } else {
                (z, AddendTail::Zero)
            };
            let shift = gap.max(0);
            let (magnitude, reversed) = if let Coeff::Small(left) = &q
                && shift <= 38
                && z.len() <= 3
                && let Some(right) =
                    inline_words(z).and_then(|n| n.checked_mul(10u128.pow(shift as u32)))
                && let Some(m) = if subtract {
                    Some(left.abs_diff(right))
                } else {
                    left.checked_add(right)
                } {
                (Coeff::Small(m), subtract && *left < right)
            } else {
                match q {
                    Coeff::Large(w) => words = w,
                    Coeff::Small(_) => {
                        let mut buf = [0; 3];
                        let seed = q.words(&mut buf);
                        words.try_reserve_exact(seed.len()).ok()?;
                        words.extend_from_slice(seed);
                    }
                }
                Coeff::try_combine_words(&mut words, z, -shift, subtract)?
            };
            let cut = magnitude.digits().saturating_sub(precision);
            let result = if cut != 0 {
                let low = *magnitude.words(&mut [0; 3]).first()?;
                guard_tail(cut, low, product_tail, tail, subtract, reversed)
                    .and_then(|sticky| finish(&magnitude, drop, reversed, sticky))
            } else {
                None
            };
            if let Coeff::Large(w) = magnitude {
                words = w;
            }
            result
        })();
        if !prefix {
            self.temp = words;
        }
        result
    }
}

#[cfg(test)]
mod tests {
    //! Verify successful proofs, zero clipping and deferred low words.

    use super::{AddendTail, BASE, Scratch, clip, guard_tail};

    #[test]
    fn clipping_keeps_zero_canonical_and_detects_sparse_tails() {
        let mut stack = [0; 8];
        let mut temp = Vec::new();
        for cut in [5, 19, u64::MAX] {
            let clipped = clip(&[123], cut, &mut stack, &mut temp);
            assert!(matches!(clipped, Some((&[0], AddendTail::Nonzero))));
        }
        let clipped = clip(&[0, 0, 246], 39, &mut stack, &mut temp);
        assert!(matches!(clipped, Some((&[24], AddendTail::Nonzero))));
        let clipped = clip(&[0, 0, 240], 39, &mut stack, &mut temp);
        assert!(matches!(
            clipped,
            Some((&[24], AddendTail::Deferred(&[0, 0])))
        ));
        assert_eq!(
            guard_tail(1, 5, false, AddendTail::Deferred(&[0, 0]), true, false),
            Some(false)
        );
        assert_eq!(
            guard_tail(1, 5, false, AddendTail::Deferred(&[0, 1]), true, false),
            None
        );
    }

    #[test]
    fn wide_guard_proofs_do_not_commit_ambiguous_results() {
        let mut scratch = Scratch::new();
        let a = [BASE / 3; 42];
        let b = [BASE / 7; 42];
        let mut seen = false;
        assert!(
            scratch
                .high_fma(
                    &a,
                    &b,
                    512,
                    (&[2], -2000, true),
                    |q, drop, reversed, sticky| {
                        seen = true;
                        assert!(q.digits() > 512 && drop > 0 && !reversed && !sticky);
                        Some(())
                    }
                )
                .is_some()
        );
        assert!(seen);
        let pointer = scratch.temp.as_ptr();
        let mut a = [0; 42];
        let [.., high] = &mut a;
        *high = 1;
        assert!(
            scratch
                .high_fma(&a, &[1], 512, (&a, 0, true), |_, _, _, _| {
                    seen = false;
                    Some(())
                })
                .is_none()
        );
        assert!(seen);
        assert_eq!(scratch.temp.as_ptr(), pointer);
    }
}

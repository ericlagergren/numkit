//! Private Linux test adapter. Use GMP for ownership and binary interchange.
//! The MPZ path uses numkit scale-zero arithmetic, not the BigInt re-export
//! as an arithmetic engine. No Rust allocation crosses the C boundary.
use numkit::{BigFixed, BigInt, BigUint, Fixed256, Rational, Rounding};
use std::{ffi::c_void, slice};

type Small = Fixed256<0>;
type Large = BigFixed<0>;
type Store = unsafe extern "C" fn(*mut c_void, *const u64, usize, bool);

/// Read-only unsigned magnitude with separate sign. Empty means zero.
#[derive(Clone, Copy)]
#[repr(C)]
struct Input {
    words: *const u64,
    size: i32,
}

impl Input {
    // SAFETY invariant for this private type: C keeps the inputs live and
    // immutable until the callback, which can reallocate an aliased input.
    fn words(&self) -> &[u64] {
        if self.size == 0 {
            return &[];
        }
        // SAFETY: C supplies exactly abs(size) significant, initialized limbs.
        unsafe { slice::from_raw_parts(self.words, self.size.unsigned_abs() as usize) }
    }

    fn small(&self) -> Option<Small> {
        let limbs = self.words();
        let mut raw = [0; 4];
        raw.get_mut(..limbs.len())?.copy_from_slice(limbs);
        let x = Small::from_raw(raw);
        if x.is_sign_negative() {
            return None;
        }
        if self.size < 0 {
            x.checked_neg().ok()
        } else {
            Some(x)
        }
    }

    fn magnitude(&self) -> BigUint {
        let mut n = BigUint::default();
        n.assign_from_slice(
            &self
                .words()
                .iter()
                .flat_map(|&v| [v as u32, (v >> 32) as u32])
                .collect::<Vec<_>>(),
        );
        n
    }

    fn integer(&self) -> BigInt {
        let x = BigInt::from(self.magnitude());
        if self.size < 0 { -x } else { x }
    }
}

fn quotient_mode(op: u8) -> Rounding {
    match op {
        b'f' => Rounding::Floor,
        b'c' => Rounding::Ceiling,
        b't' => Rounding::Down,
        _ => unreachable!(),
    }
}

fn fixed(op: u8, a: Small, b: Small) -> Option<Small> {
    match op {
        b'+' => a.checked_add(b),
        b'-' => a.checked_sub(b),
        b'*' => a.checked_mul(b, Rounding::Down),
        _ => a.checked_div(b, quotient_mode(op)),
    }
    .ok()
}

// A failed operation aborts this test. Never return a fabricated result or
// retry the arithmetic with GMP. extern "C" prevents unwinding into FLINT.
#[unsafe(no_mangle)]
unsafe extern "C" fn nk_integer(op: u8, out: *mut c_void, x: Input, y: Input, store: Store) {
    if let (Some(a), Some(b)) = (x.small(), y.small())
        && let Some(z) = fixed(op, a, b)
    {
        let neg = z.is_sign_negative();
        // MIN's unsigned magnitude already has the right bit pattern.
        let raw = if neg { z.checked_neg().unwrap_or(z) } else { z }.raw();
        let n = raw.iter().rposition(|&v| v != 0).map_or(0, |i| i + 1);
        // SAFETY: synchronous C callback copies the magnitude before return.
        unsafe { store(out, raw.as_ptr(), n, neg) };
        return;
    }
    let a = Large::from_raw(x.integer()).expect("integer operand");
    let b = Large::from_raw(y.integer()).expect("integer operand");
    let z = match op {
        b'+' => a.checked_add(&b),
        b'-' => a.checked_sub(&b),
        b'*' => a.checked_mul_exact(&b),
        _ => a.checked_div(&b, quotient_mode(op)),
    }
    .expect("integer range or invalid quotient")
    .raw();
    let raw = z.magnitude().to_u64_digits();
    // SAFETY: inputs have been copied and the output remains live.
    unsafe { store(out, raw.as_ptr(), raw.len(), z < BigInt::default()) };
}

#[repr(C)]
struct Fraction {
    num: Input,
    den: Input,
}

impl Fraction {
    fn ratio(&self) -> Rational {
        let n = self.num.integer();
        Rational::from_ratio(if self.den.size < 0 { -n } else { n }, self.den.magnitude())
            .expect("zero denominator")
    }
}

#[unsafe(no_mangle)]
unsafe extern "C" fn nk_rational(
    op: u8,
    num: *mut c_void,
    den: *mut c_void,
    x: Fraction,
    y: Fraction,
    store: Store,
) {
    let a = x.ratio();
    let q = match op {
        b'+' => a + y.ratio(),
        b'-' => a - y.ratio(),
        b'*' => a * y.ratio(),
        b'/' => a.checked_div(&y.ratio()).expect("division by zero"),
        b'=' => a,
        _ => unreachable!(),
    };
    let n: Vec<_> = q.numerator_limbs().collect();
    let d: Vec<_> = q.denominator_limbs().collect();
    // SAFETY: q owns both components, including when the destination aliases x or y.
    unsafe {
        store(num, n.as_ptr(), n.len(), q.is_sign_negative());
        store(den, d.as_ptr(), d.len(), false);
    }
}

// Work from low to high as required by the mpn overlap contract. Two
// unsigned words times one word plus carry and accumulator fit in 192
// bits. The sign-extended third word encodes the outgoing carry/borrow.
#[unsafe(no_mangle)]
unsafe extern "C" fn nk_limbs(
    op: u8,
    out: *mut u64,
    a: *const u64,
    b: *const u64,
    n: usize,
    scalar: u64,
) -> u64 {
    let mut carry = 0;
    for i in (0..n).step_by(2) {
        let count = (n - i).min(2);
        let read = |src: *const u64| {
            let mut v = [0; 4];
            // SAFETY: the mpn inputs contain n initialized limbs. Copy to
            // local storage before writing an in-place output.
            unsafe { std::ptr::copy_nonoverlapping(src.add(i), v.as_mut_ptr(), count) };
            Small::from_raw(v)
        };
        let x = read(a);
        let c = Small::from_i128(carry as i128);
        let sub = matches!(op, b'-' | b's');
        let (lhs, rhs) = match op {
            b'+' | b'-' => (x, read(b)),
            b'*' | b'a' | b's' => {
                let product = x
                    .checked_mul(Small::from_i128(scalar as i128), Rounding::Down)
                    .unwrap();
                (if op == b'*' { Small::ZERO } else { read(out) }, product)
            }
            _ => unreachable!(),
        };
        let term = rhs.checked_add(c).unwrap();
        let words = if sub {
            lhs.checked_sub(term)
        } else {
            lhs.checked_add(term)
        }
        .unwrap()
        .raw();
        carry = if sub {
            words[count].wrapping_neg()
        } else {
            words[count]
        };
        // SAFETY: the caller provides n writable limbs. Neither source
        // retains a Rust reference across this copy.
        unsafe { std::ptr::copy_nonoverlapping(words.as_ptr(), out.add(i), count) };
    }
    carry
}

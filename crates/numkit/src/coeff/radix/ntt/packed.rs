//! Exact two-prime convolution of equal-width base-10^19 operands.
use super::{P, Q, mont, pow, scaled, sub, table, window};
use crate::limbs::TEN;

/// Decimal places per packed digit.
const DIGITS: usize = 16;
/// Base of the temporary packed coefficients.
const RADIX: u128 = TEN[DIGITS] as u128;
/// Combined range of the two transform primes.
const MODULUS: u128 = P as u128 * Q as u128;
/// Inverse of P modulo Q in Montgomery form.
const INV_P: u64 = scaled(pow(P, Q - 2, Q), Q);

/// Each unwrapped coefficient contains at most this many products of digits.
const MAX_PACKED: usize = ((MODULUS - 1) / ((RADIX - 1) * (RADIX - 1))) as usize;
/// Largest native width that packs into MAX_PACKED digits.
const LIMIT: usize = MAX_PACKED * DIGITS / 19;
const _: () = assert!(MAX_PACKED * 2 <= 1 << 19);

/// Number of packed digits covering a full native input.
const fn words(n: usize) -> usize {
    (19 * n).div_ceil(DIGITS)
}

/// A cyclic overhang of at most N/2 needs a padded transform of at most N.
/// Its own repair can shorten it further. Both reuse the main buffers.
const fn transform_len(m: usize) -> usize {
    let n = m.next_power_of_two();
    if 2 * m - n <= n / 2 { n } else { 2 * n }
}

/// The bound on `n` also keeps the larger padded transform within 2^19.
pub(in crate::coeff::radix) const fn length(n: usize) -> usize {
    debug_assert!(n > 0 && n <= LIMIT);
    transform_len(words(n))
}

/// Each prime pays for the same butterflies. Include all the repair
/// lengths and leave a wider main transform to the native radix kernel.
pub(in crate::coeff::radix) const fn preferred(n: usize, native: usize) -> bool {
    if n > LIMIT {
        return false;
    }
    let len = super::super::transform_len(native);
    if length(n) > len {
        return false;
    }
    let mut native_work = len * len.ilog2() as usize;
    if 2 * native > len {
        let repair = (2 * (2 * native - len)).next_power_of_two();
        native_work += repair * repair.ilog2() as usize;
    }
    let mut packed_work = 0;
    let mut m = words(n);
    loop {
        let size = transform_len(m);
        packed_work += size * size.ilog2() as usize;
        if 2 * m <= size {
            break;
        }
        m = 2 * m - size;
    }
    2 * packed_work < 3 * native_work
}

/// Packed factors and two residue vectors, followed by reusable spectra.
/// A one-shot operation also streams both prime tables through one buffer.
pub(in crate::coeff::radix) const fn workspace<const SQUARE: bool>(
    n: usize,
    planned: bool,
) -> usize {
    let factors = if SQUARE { 1 } else { 2 };
    (4 + factors) * words(n) + (factors + (!planned) as usize) * length(n)
}

/// Repack the entire input width, including a possible zero leading word.
const fn pack(out: &mut [u64], a: &[u64]) {
    let mut value = 0;
    let mut digits = 0;
    let mut pos = 0;
    let mut i = 0;
    while i < a.len() {
        value += a[i] as u128 * TEN[digits] as u128;
        digits += 19;
        while digits >= DIGITS {
            out[pos] = (value % RADIX) as u64;
            value /= RADIX;
            digits -= DIGITS;
            pos += 1;
        }
        i += 1;
    }
    if digits != 0 {
        out[pos] = value as u64;
    }
}

/// Write every residue, or the upper half when recovering a wrapped suffix.
const fn residues<const M: u64, const SQUARE: bool, const HIGH: bool>(
    out: &mut [u64],
    a: &[u64],
    b: &[u64],
    x: &mut [u64],
    y: &mut [u64],
    roots: &[u64],
) {
    let m = a.len();
    let n = transform_len(m);
    let first = if HIGH { m } else { 0 };
    let x = x.split_at_mut(n).0;
    let y = if SQUARE { y } else { y.split_at_mut(n).0 };
    if 2 * m <= n {
        window::<M, SQUARE>(out, first, a, b, x, y, roots);
        return;
    }
    let h = 2 * m - n;
    let (low, high) = out.split_at_mut(n - first);
    window::<M, SQUARE>(low, first, a, b, x, y, roots);
    // Only indices below h can alias. C[n..2m] comes from the top h
    // words of both factors, beginning at degree h in that subproduct.
    // In a suffix call first=m>=h, so the low part is already unwrapped.
    residues::<M, SQUARE, true>(high, a.split_at(m - h).1, b.split_at(m - h).1, x, y, roots);
    if !HIGH {
        let mut i = 0;
        while i < h {
            low[i] = sub::<M>(low[i], high[i]);
            i += 1;
        }
    }
}

/// Combine the residues, carry in base 10^16 and repack to base 10^19.
const fn reconstruct(z: &mut [u64], p: &[u64], q: &[u64]) {
    let mut carry = 0;
    let mut value = 0;
    let mut digits = 0;
    let mut pos = 0;
    let mut i = 0;
    while i < p.len() {
        let t = mont::<Q>(sub::<Q>(q[i], p[i]), INV_P);
        // Coefficient < PQ, and the incoming carry is at most m*(RADIX-1).
        let v = p[i] as u128 + P as u128 * t as u128 + carry;
        carry = v / RADIX;
        value += (v % RADIX) * TEN[digits] as u128;
        digits += DIGITS;
        if digits >= 19 {
            let (high, low) = super::super::split(value);
            if pos < z.len() {
                z[pos] = low;
            } else {
                debug_assert!(low == 0);
            }
            value = high as u128;
            digits -= 19;
            pos += 1;
        }
        i += 1;
    }
    debug_assert!(carry == 0 && value == 0 && pos >= z.len());
}

/// Fill the double-width output. Retained roots use the native three-prime
/// layout so division and unbalanced multiplication can share the tables.
pub(in crate::coeff::radix) const fn apply<const SQUARE: bool>(
    z: &mut [u64],
    a: &[u64],
    b: &[u64],
    roots: &[u64],
    s: &mut [u64],
) {
    let n = a.len();
    debug_assert!(b.len() == n && z.len() == 2 * n && n <= LIMIT);
    let m = words(n);
    let size = length(n);
    let (u, s) = s.split_at_mut(m);
    pack(u, a);
    let (v, s) = s.split_at_mut(if SQUARE { 0 } else { m });
    let v = if SQUARE {
        &*u
    } else {
        pack(v, b);
        &*v
    };
    let (p, s) = s.split_at_mut(2 * m);
    let (q, s) = s.split_at_mut(2 * m);
    let (x, s) = s.split_at_mut(size);
    let (y, s) = s.split_at_mut(if SQUARE { 0 } else { size });
    if roots.is_empty() {
        let r = s.split_at_mut(size).0;
        table::<P, 3>(r);
        residues::<P, SQUARE, false>(p, u, v, x, y, r);
        table::<Q, 19>(r);
        residues::<Q, SQUARE, false>(q, u, v, x, y, r);
    } else {
        residues::<P, SQUARE, false>(p, u, v, x, y, roots);
        residues::<Q, SQUARE, false>(q, u, v, x, y, roots.split_at(roots.len() / 3).1);
    }
    reconstruct(z, p, q);
}

#[cfg(test)]
mod tests {
    use alloc::vec;

    use num_bigint::BigUint;

    use super::{DIGITS, LIMIT, RADIX, apply, length, transform_len, words, workspace};
    use crate::coeff::radix::{BASE, ntt};

    #[test]
    fn const_nested_repair() {
        const N: usize = 58;
        const OUT: [u64; 2 * N] = {
            let a = [BASE - 1; N];
            let mut z = [u64::MAX; 2 * N];
            let mut work = [u64::MAX; workspace::<true>(N, false)];
            apply::<true>(&mut z, &a, &a, &[], &mut work);
            z
        };
        // The length-128 transform wraps a suffix whose length-16
        // transform wraps again. This still gives (BASE^N - 1)^2.
        let h = 2 * words(N) - length(N);
        assert_eq!(length(N), 128);
        assert_eq!(transform_len(h), 16);
        assert_eq!(transform_len(2 * h - 16), 8);
        let mut expected = [0; 2 * N];
        expected[0] = 1;
        expected[N] = BASE - 2;
        expected[N + 1..].fill(BASE - 1);
        assert_eq!(OUT, expected);
    }

    #[test]
    fn packed_limit() {
        let max_digit = RADIX - 1;
        assert!(words(LIMIT) as u128 * max_digit * max_digit < super::MODULUS);
        assert!(words(LIMIT + 1) as u128 * max_digit * max_digit >= super::MODULUS);
        assert!(!super::preferred(LIMIT + 1, LIMIT + 1));
        assert_eq!(words(DIGITS), 19);
    }

    #[test]
    fn packed_products_with_dirty_workspace() {
        fn check<const SQUARE: bool>(a: &[u64], b: &[u64], roots: &[u64], expected: &BigUint) {
            let mut z = vec![u64::MAX; 2 * a.len()];
            let need = workspace::<SQUARE>(a.len(), !roots.is_empty());
            let mut work = vec![u64::MAX; need + 2];
            apply::<SQUARE>(&mut z, a, b, roots, &mut work[1..1 + need]);
            assert_eq!((work[0], work[need + 1]), (u64::MAX, u64::MAX));
            assert!(z.iter().all(|&digit| digit < BASE));
            assert_eq!(&value(&z), expected, "width {}, square {SQUARE}", a.len());
        }

        fn value(words: &[u64]) -> BigUint {
            words.iter().rev().fold(BigUint::ZERO, |v, &w| v * BASE + w)
        }

        let mut roots = vec![0; 3 * 8192];
        ntt::prepare(&mut roots);
        let mut seed = 0x22dd_c69d_bb58_19c9_u64;
        for n in [
            1, 15, 16, 17, 58, 539, 540, 862, 863, 960, 1077, 1078, 1086, 1285, 2049,
        ] {
            let mut a = vec![BASE - 1; n];
            let mut b = vec![BASE - 1; n];
            b[0] -= 1;
            for pattern in 0..3 {
                if pattern == 1 {
                    for word in a.iter_mut().chain(b.iter_mut()) {
                        seed ^= seed << 13;
                        seed ^= seed >> 7;
                        seed ^= seed << 17;
                        *word = seed % BASE;
                    }
                }
                if pattern == 2 {
                    a.fill(0);
                    b.fill(0);
                    a[0] = 1;
                    b[n / 2] = BASE - 1;
                }
                let aa = value(&a);
                let ab = &aa * value(&b);
                let aa = aa.pow(2);
                for table in [&[][..], &roots] {
                    check::<false>(&a, &b, table, &ab);
                    check::<true>(&a, &a, table, &aa);
                }
            }
        }
    }
}

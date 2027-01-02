//! Prime arithmetic and radix-2 transform stages shared by both bases.
//! All three primes are 1 modulo 2^32, with P < Q < R < 2^62.
#![expect(
    clippy::indexing_slicing,
    reason = "each butterfly uses disjoint half-rows and a stage-sized root slice"
)]

/// Smallest transform prime, with generator 3.
pub(super) const P: u64 = 4_611_685_606_110_527_489;
/// Middle transform prime, with generator 19.
pub(super) const Q: u64 = 4_611_685_692_009_873_409;
/// Largest transform prime, with generator 3.
pub(super) const R: u64 = 4_611_685_941_117_976_577;
/// Maximum factor length certified for the transform.
pub(super) const LIMIT: usize = 1 << 26;

/// Power modulo p.
pub(super) const fn pow(mut x: u64, mut k: u64, p: u64) -> u64 {
    let mut y = 1;
    while k > 0 {
        if k & 1 != 0 {
            y = (y as u128 * x as u128 % p as u128) as u64;
        }
        x = (x as u128 * x as u128 % p as u128) as u64;
        k >>= 1;
    }
    y
}
/// Convert to Montgomery form.
pub(super) const fn scaled(x: u64, p: u64) -> u64 {
    (((x as u128) << 64) % p as u128) as u64
}
#[inline(always)]
/// Subtract one modulus if needed.
pub(super) const fn red<const M: u64>(x: u64) -> u64 {
    if x >= M { x - M } else { x }
}
#[inline(always)]
/// Difference of two canonical residues.
pub(super) const fn sub<const M: u64>(x: u64, y: u64) -> u64 {
    let (z, c) = x.overflowing_sub(y);
    if c { z.wrapping_add(M) } else { z }
}
/// Canonical Montgomery product for inputs with x*y < 4*M^2.
#[inline(always)]
pub(super) const fn mont<const M: u64>(x: u64, y: u64) -> u64 {
    red::<M>(mont_lazy::<M>(x, y))
}

/// Montgomery product below 2*M. Write W = 2^64 and t = x*y.
/// For t < 4*M^2 < W*M, adding the correction gives a multiple of W
/// below 2*W*M. The sum fits in u128 since M < W/4.
#[inline(always)]
const fn mont_lazy<const M: u64>(x: u64, y: u64) -> u64 {
    let t = x as u128 * y as u128;
    // (M-2)*M = -1 modulo W for these primes.
    let m = (t as u64).wrapping_mul(M - 2);
    ((t + m as u128 * M as u128) >> 64) as u64
}

/// Reduce once modulo 2*M.
#[inline(always)]
const fn red_twice<const M: u64>(x: u64) -> u64 {
    if x >= 2 * M { x - 2 * M } else { x }
}

/// Table[h..2h] stores the Montgomery-scaled powers of the order-2h root.
pub(super) const fn table<const M: u64, const G: u64>(w: &mut [u64]) {
    let n = w.len();
    let mut h = n / 2;
    let root = scaled(pow(G, (M - 1) / n as u64, M), M);
    w[h] = const { scaled(1, M) };
    let mut i = 1;
    while i < h {
        w[h + i] = mont::<M>(w[h + i - 1], root);
        i += 1;
    }
    while h > 1 {
        h /= 2;
        i = 0;
        while i < h {
            w[h + i] = w[2 * h + 2 * i];
            i += 1;
        }
    }
}

/// The entire transform of a two-element array with canonical residues.
const fn pairs<const M: u64>(a: &mut [u64]) {
    let (rows, rest) = a.as_chunks_mut::<2>();
    debug_assert!(rest.is_empty());
    let mut i = 0;
    while i < rows.len() {
        let [x, y] = rows[i];
        rows[i] = [red::<M>(x + y), sub::<M>(x, y)];
        i += 1;
    }
}

/// Unit-twiddle stage for longer transforms. The inputs are below 2*M.
/// The inverse starts with outputs below 4*M. The forward transform
/// finishes by reducing the outputs to below 2*M.
const fn lazy_pairs<const M: u64, const BACK: bool>(a: &mut [u64]) {
    let (rows, rest) = a.as_chunks_mut::<2>();
    debug_assert!(rest.is_empty());
    let mut i = 0;
    while i < rows.len() {
        let [x, y] = rows[i];
        let (sum, diff) = (x + y, x + 2 * M - y);
        rows[i] = if BACK {
            [sum, diff]
        } else {
            [red_twice::<M>(sum), red_twice::<M>(diff)]
        };
        i += 1;
    }
}

/// DIF forward and DIT backward share roots. The latter computes the
/// positive-exponent transform, so the final read negates the index.
/// From length four, both take residues below 2*M. Forward stages keep
/// that bound, and inverse stages return residues below 4*M. Length two
/// takes and returns canonical residues in both directions.
pub(super) const fn transform<const M: u64, const BACK: bool>(a: &mut [u64], w: &[u64]) {
    let n = a.len();
    if n < 2 {
        return;
    }
    if n == 2 {
        pairs::<M>(a);
        return;
    }
    if BACK {
        lazy_pairs::<M, true>(a);
    }
    let mut h = if BACK { 2 } else { n / 2 };
    while h > 1 && h < n {
        let roots = w.split_at(h).1.split_at(h).0;
        let mut j = 0;
        while j < n {
            let row = a.split_at_mut(j).1.split_at_mut(2 * h).0;
            let (lo, hi) = row.split_at_mut(h);
            let mut i = 0;
            while i < h {
                let (x, y) = (lo[i], hi[i]);
                if BACK {
                    // Only the untwiddled input needs reduction. The
                    // product of y and the canonical root is below 4*M^2.
                    let x = red_twice::<M>(x);
                    let v = mont_lazy::<M>(y, roots[i]);
                    lo[i] = x + v;
                    hi[i] = x + 2 * M - v;
                } else {
                    lo[i] = red_twice::<M>(x + y);
                    hi[i] = mont_lazy::<M>(x + 2 * M - y, roots[i]);
                }
                i += 1;
            }
            j += 2 * h;
        }
        if BACK {
            h *= 2;
        } else {
            h /= 2;
        }
    }
    if !BACK {
        lazy_pairs::<M, false>(a);
    }
}

/// At length two the entire transform is the unit-twiddle stage.
/// Compare both directions with the original Montgomery butterflies.
#[test]
fn unit_twiddle() {
    fn check<const M: u64>() {
        let one = scaled(1, M);
        for x in [0, 1, M / 2, M - 1] {
            for y in [0, 1, M / 2, M - 1] {
                let mut forward = [x, y];
                let mut backward = forward;
                transform::<M, false>(&mut forward, &[0, one]);
                transform::<M, true>(&mut backward, &[0, one]);
                let v = mont::<M>(y, one);
                assert_eq!(forward, [red::<M>(x + y), mont::<M>(sub::<M>(x, y), one)]);
                assert_eq!(backward, [red::<M>(x + v), sub::<M>(x, v)]);
            }
        }
    }
    check::<P>();
    check::<Q>();
    check::<R>();
}

/// Compare with direct evaluation, starting from representatives on both
/// sides of the canonical boundary.
#[test]
fn redundant_transforms() {
    fn check<const M: u64, const G: u64>() {
        let edges = [0, 1, M - 1, M, M + 1, 2 * M - 2, 2 * M - 1];
        for n in [4usize, 8, 16, 64] {
            let mut w = vec![0; n];
            table::<M, G>(&mut w);
            for offset in 0..edges.len() {
                let input: Vec<_> = (0..n).map(|i| edges[(i + offset) % edges.len()]).collect();
                let mut work = input.clone();
                transform::<M, false>(&mut work, &w);
                for (i, &got) in work.iter().enumerate() {
                    let k = i.reverse_bits() >> (usize::BITS - n.ilog2());
                    let root = pow(G, (M - 1) / n as u64 * k as u64, M) as u128;
                    let expected = input
                        .iter()
                        .rev()
                        .fold(0u128, |a, &b| (a * root + u128::from(b)) % u128::from(M));
                    assert!(got < 2 * M);
                    assert_eq!(u128::from(got % M), expected, "M={M}, n={n}, k={k}");
                }
                transform::<M, true>(&mut work, &w);
                for (i, &got) in work.iter().enumerate() {
                    let j = i.wrapping_neg() & (n - 1);
                    let expected = u128::from(input[j]) * n as u128 % u128::from(M);
                    assert!(got < 4 * M);
                    assert_eq!(u128::from(got % M), expected, "M={M}, n={n}, i={i}");
                }
            }
        }
        // The extreme products represent pointwise multiplication and
        // final scaling of a redundant inverse residue, respectively.
        for (x, y) in [(2 * M - 1, 2 * M - 1), (4 * M - 1, M - 1)] {
            assert!(mont_lazy::<M>(x, y) < 2 * M);
            let got = mont::<M>(x, y);
            assert!(got < M);
            assert_eq!(
                u128::from(scaled(got, M)),
                u128::from(x) * u128::from(y) % u128::from(M)
            );
        }
    }
    check::<P, 3>();
    check::<Q, 19>();
    check::<R, 3>();
}

//! Benchmark-only adapter forcing numkit's three-prime binary transform.
use num_bigint::BigUint;

#[path = "../../src/coeff/wide/ntt.rs"]
mod transform;

// The carry convention expected by the shared reconstruction pass.
const fn split(x: u128) -> (u64, u64) {
    ((x >> 64) as u64, x as u64)
}

pub(super) fn multiply(a: &BigUint, b: &BigUint) -> BigUint {
    let mut x = a.to_u64_digits();
    let mut y = b.to_u64_digits();
    let width = x.len().max(y.len());
    assert!(!x.is_empty() && !y.is_empty() && width <= transform::LIMIT);
    // The shared limb kernel consumes two equal-width inputs.
    x.resize(width, 0);
    y.resize(width, 0);
    let words = 2 * width;
    let n = words.next_power_of_two();
    let mut out = vec![0; words];
    // Two residue vectors, two inputs and the root table.
    let mut scratch = vec![0; 2 * words + 3 * n];
    transform::multiply(&mut out, &x, &y, &mut scratch, n);
    BigUint::new(
        out.into_iter()
            .flat_map(|v| [v as u32, (v >> 32) as u32])
            .collect(),
    )
}

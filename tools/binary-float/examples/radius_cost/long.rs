//! Long products, checking endpoints on an exact common dyadic grid.

use num_bigint::BigInt;
use num_traits::ToPrimitive;

use super::{Ball, Binary, Chain, WIDTHS, exact, expand, sample};

impl Chain {
    // Complete chains use the stored factor and length only. Recompute
    // the moving center and local error at each step in both backends.
    fn compact_chain(&self) -> Ball {
        let mut result = Ball::point(self.cx.from_parts(&1.into(), 0).unwrap().value);
        for _ in 0..self.steps.len() {
            result = result.mul(&self.factor, self.cx).unwrap();
        }
        result
    }

    fn full_chain(&self) -> (Binary, Binary) {
        let mut center = self.cx.from_parts(&1.into(), 0).unwrap().value;
        let mut radius = self.up.from_parts(&0.into(), 0).unwrap().value;
        for _ in 0..self.steps.len() {
            let rounded = self.cx.mul(&center, &self.factor.midpoint).unwrap();
            let next = rounded.value;
            let error = if rounded.relation.is_eq() {
                self.up.from_parts(&0.into(), 0)
            } else {
                // The rounded positive product contributes half a spacing.
                let mut limbs = next.limbs();
                let index = limbs.len() - 1;
                let top = limbs.nth(index).unwrap();
                let leading = next.exponent() + 64 * index as i32 + 63 - top.leading_zeros() as i32;
                self.up.from_parts(&1.into(), leading - self.bits as i32)
            }
            .unwrap();
            debug_assert!(error.relation.is_eq());
            radius = self.full_step(&center, &radius, &error.value);
            center = next;
        }
        (center, radius)
    }
}

// Factor endpoints are (2047 * 2^29 ± 1) / 2^40, both positive.
// After n steps, compare the scaled bounds as integers in units of 2^(-40n).
struct Endpoints {
    lo: BigInt,
    hi: BigInt,
    places: u64,
}

impl Endpoints {
    fn new(length: u32) -> Self {
        let center = 2047u64 << 29;
        Self {
            lo: BigInt::from(center - 1).pow(length),
            hi: BigInt::from(center + 1).pow(length),
            places: 40 * u64::from(length),
        }
    }

    fn units(&self, x: &Binary) -> BigInt {
        let (n, d) = x.to_ratio();
        let shift = self.places.checked_sub(d.bits() - 1).unwrap();
        n << shift
    }

    fn verify(&self, chain: &Chain) -> [f64; 5] {
        let ball = chain.compact_chain();
        assert_eq!(ball, chain.result);
        assert_eq!(ball.radius, chain.compact());
        let (mid, full) = chain.full_chain();
        assert_eq!(mid, ball.midpoint);
        assert_eq!(full, chain.full());
        let compact = expand(chain.up, ball.radius);
        let center = self.units(&mid);
        let width = |r: &Binary| {
            let radius = self.units(r);
            assert!(&center - &radius <= self.lo && &center + &radius >= self.hi);
            radius << 1u32
        };
        let compact_width = width(&compact);
        let full_width = width(&full);
        let truth = &self.hi - &self.lo;
        assert!(compact_width >= full_width);
        // Floor the fractional excess at 10^-12 before displaying ppm.
        let ppm = |a: &BigInt, b: &BigInt| {
            let parts = (a - b) * 1_000_000_000_000u64 / b;
            parts.to_u64().unwrap() as f64 / 1e6
        };
        [
            2.0 * exact(&compact).to_f64().value(),
            2.0 * exact(&full).to_f64().value(),
            ppm(&compact_width, &truth),
            ppm(&full_width, &truth),
            ppm(&compact_width, &full_width),
        ]
    }
}

fn measure(chain: &Chain) -> [f64; 4] {
    let mut times = [[0.0; 4]; 9];
    for (i, row) in times.iter_mut().enumerate() {
        // Rotate the order of the four complete-chain samples.
        for j in 0..4 {
            let stage = (i + j) % 4;
            row[stage] = match stage {
                0 => sample(Chain::compact, chain),
                1 => sample(Chain::full, chain),
                2 => sample(Chain::compact_chain, chain),
                _ => sample(Chain::full_chain, chain),
            };
        }
    }
    [0, 1, 2, 3].map(|stage| {
        let mut samples = times.map(|row| row[stage]);
        samples.sort_unstable_by(f64::total_cmp);
        samples[4]
    })
}

pub(super) fn run(check_only: bool) {
    if !check_only {
        println!(
            "steps,bits,compact_width,full_width,compact_excess_ppm,full_excess_ppm,compact_vs_full_ppm,compact_update_ns,full_update_ns,compact_total_ns,full_total_ns"
        );
    }
    for n in [1024, 4096] {
        let endpoints = Endpoints::new(n);
        for bits in WIDTHS {
            let chain = Chain::new(bits, n as usize);
            let [cw, fw, ce, fe, gap] = endpoints.verify(&chain);
            if !check_only {
                let [cu, fu, ct, ft] = measure(&chain);
                println!(
                    "{n},{bits},{cw:.12e},{fw:.12e},{ce:.6},{fe:.6},{gap:.6},{cu:.1},{fu:.1},{ct:.1},{ft:.1}"
                );
            }
        }
    }
    eprintln!("Verified both chains and replayed radii against exact dyadic endpoints");
}

#[test]
fn check_long_chains() {
    run(true);
}

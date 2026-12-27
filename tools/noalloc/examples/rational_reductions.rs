//! Compare one sum, one product and one squared norm per independent
//! input pair from crates/comparison/rational/generate.py.
#[path = "../src/counter.rs"]
mod counter;

use std::{collections::BTreeMap, hint::black_box, io, time::Instant};

use numkit::{Rational, RationalDot, RationalProduct, RationalSum};

/// Median batch latency, with allocations counted during the same work.
/// Each repetition supplies fresh owned pairs outside the timed region.
fn measure(bits: u32, pairs: &[[Rational; 2]], name: &str, mut run: impl FnMut([Rational; 2])) {
    let mut samples = [(0u128, 0usize); 11];
    for sample in &mut samples {
        let inputs = pairs.to_vec();
        let before = counter::calls();
        let start = Instant::now();
        for pair in inputs {
            run(black_box(pair));
        }
        *sample = (start.elapsed().as_nanos(), counter::calls() - before);
    }
    samples.sort_unstable();
    let (ns, calls) = samples[5];
    let count = pairs.len() as f64;
    println!(
        "{bits},{name},{:.2},{:.2}",
        ns as f64 / count,
        calls as f64 / count
    );
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut groups: BTreeMap<u32, Vec<[Rational; 2]>> = BTreeMap::new();
    for line in io::stdin().lines() {
        let line = line?;
        let mut fields = line.split('\t');
        if fields.next() != Some("independent") {
            continue;
        }
        let bits = fields.next().ok_or("missing bit width")?.parse()?;
        let a = fields.next().ok_or("missing first term")?.parse()?;
        let b = fields.next().ok_or("missing second term")?.parse()?;
        groups.entry(bits).or_default().push([a, b]);
    }
    println!("bits,method,ns_per_pair,allocations_per_pair");
    for (bits, pairs) in groups {
        measure(bits, &pairs, "sum_owned", |pair| {
            let _ = black_box(pair.into_iter().sum::<Rational>());
        });
        measure(bits, &pairs, "sum_borrowed", |pair| {
            let _ = black_box(pair.iter().sum::<Rational>());
        });
        let mut sum = RationalSum::default();
        measure(bits, &pairs, "sum_reused", |pair| {
            sum.clear();
            for x in &pair {
                sum.push(x).unwrap();
            }
            black_box(sum.value());
        });
        measure(bits, &pairs, "product_owned", |pair| {
            let _ = black_box(pair.into_iter().product::<Rational>());
        });
        measure(bits, &pairs, "product_borrowed", |pair| {
            let _ = black_box(pair.iter().product::<Rational>());
        });
        let mut product = RationalProduct::default();
        measure(bits, &pairs, "product_reused", |pair| {
            product.clear();
            for x in &pair {
                product.push(x).unwrap();
            }
            black_box(product.value());
        });
        measure(bits, &pairs, "dot_owned", |pair| {
            let _ = black_box(pair.into_iter().map(|x| &x * &x).sum::<Rational>());
        });
        measure(bits, &pairs, "dot_borrowed", |pair| {
            let _ = black_box(pair.iter().map(|x| x * x).sum::<Rational>());
        });
        let mut dot = RationalDot::default();
        measure(bits, &pairs, "dot_reused", |pair| {
            dot.clear();
            dot.add_products(&pair, &pair).unwrap();
            black_box(dot.value());
        });
    }
    Ok(())
}

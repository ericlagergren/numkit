//! Reproducible simulation words and range mapping.

#[cfg(feature = "alloc")]
#[path = "sampling/continuous.rs"]
mod continuous;
#[cfg(feature = "alloc")]
#[path = "sampling/dirichlet.rs"]
mod dirichlet;
#[path = "sampling/discrete.rs"]
mod discrete;
#[cfg(feature = "alloc")]
#[path = "sampling/shapes.rs"]
mod shapes;

use numkit::{
    ConversionError::{DivisionByZero, Invalid, Range},
    Rational64,
    sampling::Pcg32,
};
type Test = Result<(), Box<dyn std::error::Error>>;

// The published PCG C demo with initstate=42 and initseq=54.
const WORDS: [u32; 6] = [
    0xa15c02b7, 0x7b47f409, 0xba1d3330, 0x83d2f293, 0xbfa4784b, 0xcbed606e,
];

#[test]
fn reference_and_boundary_streams() -> Test {
    const START: Result<Pcg32, numkit::ConversionError> = Pcg32::new(42, 54);
    let mut rng = START?;
    assert_eq!(rng.stream(), 54);
    for word in WORDS {
        assert_eq!(rng.next_u32(), word);
    }
    for (seed, stream, words) in [
        (0, 0, [0xe4c14788, 0x379c6516, 0x5c4ab3bb, 0x601d23e0]),
        (
            u64::MAX,
            u64::MAX / 2,
            [0x2675c047, 0x7779a837, 0xa145aa13, 0x5f6be726],
        ),
        (u64::MAX, 0, [0, 0xe4c14788, 0x379c6516, 0x5c4ab3bb]),
    ] {
        let mut rng = Pcg32::new(seed, stream)?;
        assert_eq!(rng.stream(), stream);
        for word in words {
            assert_eq!(rng.next_u32(), word);
        }
    }
    assert_eq!(Pcg32::new(0, 1 << 63), Err(Range));
    assert_eq!(Pcg32::new(0, u64::MAX), Err(Range));
    Ok(())
}

#[test]
fn word_order_and_partial_fills() -> Test {
    let start = Pcg32::new(42, 54)?;
    let mut rng = start.clone();
    assert_eq!(rng.next_u64(), 0x7b47f409_a15c02b7);
    let mut partial = [0; 3];
    rng.fill_bytes(&mut partial);
    assert_eq!(partial, [0x30, 0x33, 0x1d]);
    assert_eq!(rng.next_u32(), 0x83d2f293);

    let bytes = WORDS
        .into_iter()
        .flat_map(u32::to_le_bytes)
        .collect::<Vec<_>>();
    for n in 0..=bytes.len() {
        let mut actual = start.clone();
        let mut buf = vec![0; n];
        actual.fill_bytes(&mut buf);
        assert_eq!(&buf, &bytes[..n]);
        let mut expected = start.clone();
        expected.advance(u64::try_from(n.div_ceil(4))?);
        assert_eq!(actual, expected);
    }
    Ok(())
}

#[test]
fn advancement_counts_raw_words_including_wraparound() -> Test {
    for (seed, stream) in [(0, 0), (42, 54), (u64::MAX, u64::MAX / 2)] {
        let start = Pcg32::new(seed, stream)?;
        let mut repeated = start.clone();
        for count in 0..=4096 {
            let mut skipped = start.clone();
            skipped.advance(count);
            assert_eq!(skipped, repeated);
            let _ = repeated.next_u32();
        }
        let mut full = start.clone();
        full.advance(1 << 63);
        assert_ne!(full, start);
        full.advance(1 << 63);
        assert_eq!(full, start);
        full.advance(u64::MAX);
        let _ = full.next_u32();
        assert_eq!(full, start);
    }
    Ok(())
}

#[test]
fn exactly_reduced_unit_grid() -> Test {
    let mut samples = Pcg32::new(u64::MAX, 0)?;
    let mut words = samples.clone();
    for _ in 0..4096 {
        let expected = Rational64::new(i64::from(words.next_u32()), 1u64 << 32)?;
        let x = samples.unit();
        assert_eq!(x, expected);
        assert!(x >= Rational64::ZERO && x < Rational64::ONE);
    }
    assert_eq!(samples, words);
    Ok(())
}

#[test]
fn rejected_arguments_and_deterministic_probabilities() -> Test {
    let start = Pcg32::new(42, 54)?;
    let mut rng = start.clone();
    assert_eq!(rng.sample_below(0), Err(Invalid));
    assert_eq!(rng.bernoulli(0, 0), Err(DivisionByZero));
    assert_eq!(rng.bernoulli(1, 0), Err(DivisionByZero));
    assert_eq!(rng.bernoulli(2, 1), Err(Invalid));
    assert!(!rng.bernoulli(0, u32::MAX)?);
    assert!(rng.bernoulli(u32::MAX, u32::MAX)?);
    rng.fill_bytes(&mut []);
    assert_eq!(rng, start);
    assert_eq!(rng.sample_below(1)?, 0);
    let mut expected = start;
    expected.advance(1);
    assert_eq!(rng, expected);
    Ok(())
}

#[test]
fn all_scales_of_rejection_and_probability() -> Test {
    let mut rng = Pcg32::new(u64::MAX, 0)?;
    let mut words = rng.clone();
    let mut rejected = 0usize;
    for upper in (1..=256).chain([u32::MAX, 1 << 31, (1 << 31) + 1, (1 << 30) + 1, 999_999_937]) {
        let width = u64::from(upper);
        let accepted = ((1u64 << 32) / width) * width;
        for k in 0..128 {
            let residue = loop {
                let x = u64::from(words.next_u32());
                if (1u64 << 32) - x <= accepted {
                    break u32::try_from(x % width)?;
                }
                rejected += 1;
            };
            if k % 2 == 0 || upper == 1 {
                assert_eq!(rng.sample_below(upper)?, residue);
            } else {
                assert_eq!(rng.bernoulli(upper / 2, upper)?, residue < upper / 2);
            }
            assert_eq!(rng, words);
        }
    }
    assert!(rejected > 100);
    Ok(())
}

#[test]
fn scaled_byte_residues_exactly_balanced() {
    // For upper = m·2²⁴, rejection depends only on the high byte.
    // For each fixed suffix, count every accepted high-byte residue.
    for m in 1..=255u32 {
        let upper = m << 24;
        let threshold = upper.wrapping_neg() % upper;
        for suffix in [0, 1, 0xffffff] {
            let mut counts = vec![0; m as usize];
            for high in 0..=255u32 {
                let x = (high << 24) | suffix;
                if x >= threshold {
                    let residue = x % upper;
                    assert_eq!(residue & 0xffffff, suffix);
                    counts[(residue >> 24) as usize] += 1;
                }
            }
            assert!(counts.iter().all(|&k| k == 256 / m));
        }
    }
}

#[cfg(feature = "rand")]
#[test]
fn optional_rand_words_and_decimal_distributions() -> Test {
    use numkit::Bid64;
    use rand::{Rng, RngExt};
    let mut direct = Pcg32::new(42, 54)?;
    let mut via_rand = direct.clone();
    assert_eq!(Rng::next_u32(&mut via_rand), direct.next_u32());
    assert_eq!(Rng::next_u64(&mut via_rand), direct.next_u64());
    let mut left = [0; 7];
    let mut right = [0; 7];
    Rng::fill_bytes(&mut via_rand, &mut left);
    direct.fill_bytes(&mut right);
    assert_eq!(left, right);
    assert_eq!(direct, via_rand);
    for _ in 0..256 {
        let x: Bid64 = via_rand.random();
        let y: Rational64 = via_rand.random();
        assert!(x >= Bid64::ZERO && x < Bid64::ONE);
        assert!(y >= Rational64::ZERO && y < Rational64::ONE);
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[path = "sampling/multivariate.rs"]
mod multivariate;

#[cfg(feature = "alloc")]
#[path = "sampling/normal.rs"]
mod normal;

#[cfg(feature = "alloc")]
#[path = "sampling/wishart.rs"]
mod wishart;

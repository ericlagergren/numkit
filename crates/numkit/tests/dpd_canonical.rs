//! Native canonicalization must agree with decoding and re-encoding via BID.

use numkit::{Bid32, Bid64, Bid128, Dpd, Dpd32, Dpd64, Dpd128};

#[test]
fn every_declet_in_each_position() {
    macro_rules! check {
        ($bid:ty,$dpd:ty,$word:ty,$lanes:literal) => {{
            const TAIL: $word = (1 << (10 * $lanes)) - 1;
            const ALL_NINES: $dpd = <$dpd>::from_bits(TAIL).canonical();
            assert_eq!(ALL_NINES.to_bits(), (TAIL / 1023) * 255);
            for lane in 0..$lanes {
                let shift = 10 * lane;
                // Neighbors deliberately contain aliases, including the
                // decimal128 declet spanning the 64-bit word boundary.
                let others = TAIL ^ (1023 << shift);
                for d in 0..1024 {
                    let bits = <$dpd>::ZERO.to_bits() | others | (d << shift);
                    let x = <$dpd>::from_bits(bits);
                    let expected = <$bid>::from_dpd_bits(bits).to_dpd_bits();
                    assert_eq!(x.to_bits(), bits);
                    assert_eq!(x.canonical().to_bits(), expected);
                    assert_eq!(x.to_dpd_bits(), expected);
                    assert_eq!(<$dpd>::from_dpd_bits(bits).to_bits(), expected);
                    assert_eq!(Dpd(bits).canonical().0, expected);
                    assert!(x.canonical().is_canonical());
                }
            }
        }};
    }
    check!(Bid32, Dpd32, u32, 2);
    check!(Bid64, Dpd64, u64, 5);
    check!(Bid128, Dpd128, u128, 11);
}

#[test]
fn every_prefix_with_reserved_bits_and_aliases() {
    macro_rules! check {
        ($bid:ty,$dpd:ty,$word:ty) => {{
            let shift = <$word>::BITS - 6;
            for prefix in 0..64 {
                for tail in [0, (1 << (shift - 1)) - 1, (1 << shift) - 1] {
                    let bits: $word = (prefix << shift) | tail;
                    let x = <$dpd>::from_bits(bits);
                    let expected = <$bid>::from_dpd_bits(bits).to_dpd_bits();
                    assert_eq!(x.to_bits(), bits);
                    assert_eq!(x.is_canonical(), bits == expected);
                    assert_eq!(x.canonical().to_bits(), expected);
                    assert_eq!(x.canonical().is_signaling(), x.is_signaling());
                    assert_eq!((-x).to_bits(), bits ^ (1 << (<$word>::BITS - 1)));
                }
            }
        }};
    }
    check!(Bid32, Dpd32, u32);
    check!(Bid64, Dpd64, u64);
    check!(Bid128, Dpd128, u128);
}

#[test]
fn redundant_pairs_from_ieee_table() {
    // Table 3.3, all three digits high. Bits p and q are ignored, the
    // remaining low bits of 8/9 occupy r, u and y.
    for a in 0u32..8 {
        for b in 0u32..8 {
            let code = |x| 0x6eu32 | ((x & 4u32) << 5) | ((x & 2u32) << 3) | (x & 1u32);
            let digits = |x: u32| 888 + 100 * (x >> 2) + 10 * ((x >> 1) & 1) + (x & 1);
            let canonical = (code(a) << 10) | code(b);
            for extra in 0..16u32 {
                let raw = canonical | ((extra >> 2) << 18) | ((extra & 3) << 8);
                let x = Dpd32::from_bits(raw);
                assert_eq!(x.to_bits(), raw);
                assert_eq!(x.canonical().to_bits(), canonical);
                assert_eq!(x.to_bid_bits(), digits(a) * 1000 + digits(b));
                assert_eq!(x.is_canonical(), extra == 0);
            }
        }
    }
}

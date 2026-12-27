//! Rational inputs for fuzzing, shrinking and sampling a uniform unit grid.
//! The constructors perform the same reduction for every source of bits.

use ruint::aliases::U256;

#[cfg(feature = "alloc")]
use crate::{BigInt, BigUint, Rational};
use crate::{Fixed256, Rational32, Rational64, Rational128, Rational256};

/// A signed little-endian numerator and unsigned little-endian denominator.
type Pair<const N: usize> = ([u8; N], [u8; N]);

/// The class shrinks first. A zero seed gives zero, including when a
/// fuzzer runs out of bytes. Retain raw classes so every pair is reachable.
#[cfg(any(feature = "arbitrary", feature = "proptest"))]
#[expect(
    clippy::indexing_slicing,
    reason = "N is at least four and all offsets are inside the components"
)]
fn choices<const N: usize>((class, mut n, mut d): (u8, [u8; N], [u8; N])) -> Pair<N> {
    const { assert!(N >= 4) };
    match class % 16 {
        // Full-width inputs, including large relatively prime pairs.
        0..=5 => {}
        // Both components share at least half their bits as a power of two.
        6 | 7 => {
            n[..N / 2].fill(0);
            d[..N / 2].fill(0);
            d[N / 2] |= 1;
        }
        // Small components exercise the inline paths at every width.
        8 => {
            let sign = n[0] & 128 != 0;
            n[1..].fill(if sign { 255 } else { 0 });
            d[1..].fill(0);
        }
        9 => d.fill(0),
        10 => n.fill(0),
        11 => {
            n.fill(255);
            n[N - 1] = 127;
            d.fill(0);
        }
        12 | 13 => {
            n.fill(0);
            n[N - 1] = 128;
            d.fill(if class % 16 == 12 { 0 } else { 255 });
        }
        14 => {
            n.fill(0);
            n[0] = 1;
            d.fill(255);
        }
        // Neighboring positive components near one, always coprime.
        _ => {
            n[N - 1] &= 127;
            n[0] &= !1;
            d = n;
            d[0] |= 1;
        }
    }
    if d == [0; N] {
        d[0] = 1;
    }
    (n, d)
}

/// Exactly 2^(8N−1) equally spaced points, including zero and excluding
/// one. Removing one sign bit gives each grid index two preimages.
#[cfg(feature = "rand")]
#[expect(clippy::indexing_slicing, reason = "N is nonzero for all five widths")]
fn unit<const N: usize, R: ::rand::Rng + ?Sized>(rng: &mut R) -> Pair<N> {
    const { assert!(N > 0) };
    let mut n = [0; N];
    let mut d = [0; N];
    rng.fill_bytes(&mut n);
    n[N - 1] &= 127;
    d[N - 1] = 128;
    (n, d)
}

/// The denominator is nonzero, and reducing cannot enlarge either component.
macro_rules! generators {
    ($ty:ident,$size:literal,$convert:ident) => {
        #[cfg(feature = "arbitrary")]
        impl<'a> ::arbitrary::Arbitrary<'a> for $ty {
            fn arbitrary(u: &mut ::arbitrary::Unstructured<'a>) -> ::arbitrary::Result<Self> {
                Ok($convert(choices(u.arbitrary()?)))
            }

            fn size_hint(_: usize) -> (usize, Option<usize>) {
                let n = 1 + 2 * $size;
                (n, Some(n))
            }
        }

        #[cfg(feature = "proptest")]
        impl ::proptest::arbitrary::Arbitrary for $ty {
            type Parameters = ();
            type Strategy = ::proptest::arbitrary::Mapped<(u8, [u8; $size], [u8; $size]), Self>;

            fn arbitrary_with((): ()) -> Self::Strategy {
                use ::proptest::strategy::Strategy;
                ::proptest::arbitrary::any::<(u8, [u8; $size], [u8; $size])>()
                    .prop_map(|fields| $convert(choices(fields)))
            }
        }

        #[cfg(feature = "rand")]
        impl ::rand::distr::Distribution<$ty> for ::rand::distr::StandardUniform {
            fn sample<R: ::rand::Rng + ?Sized>(&self, rng: &mut R) -> $ty {
                $convert(unit(rng))
            }
        }
    };
}

/// Convert native signed and unsigned words from little-endian bytes.
macro_rules! native {
    ($ty:ident,$size:literal,$convert:ident,$i:ident,$u:ident) => {
        #[doc=concat!("Reduce a native pair to ", stringify!($ty), ".")]
        fn $convert((n, d): Pair<$size>) -> $ty {
            $ty::new($i::from_le_bytes(n), $u::from_le_bytes(d)).unwrap_or($ty::ZERO)
        }
        generators!($ty, $size, $convert);
    };
}

native!(Rational32, 4, small, i32, u32);
native!(Rational64, 8, medium, i64, u64);
native!(Rational128, 16, large, i128, u128);

/// Retain all bits of the two's-complement numerator.
fn wide((n, d): Pair<32>) -> Rational256 {
    let n = Fixed256::from_raw(U256::from_le_bytes(n).into_limbs());
    Rational256::new(n, U256::from_le_bytes(d).into_limbs()).unwrap_or(Rational256::ZERO)
}
generators!(Rational256, 32, wide);

/// Limit generated components to 512 bits, including the sign bit.
#[cfg(feature = "alloc")]
fn big((n, d): Pair<64>) -> Rational {
    Rational::from_ratio(BigInt::from_signed_bytes_le(&n), BigUint::from_bytes_le(&d))
        .unwrap_or(Rational::ZERO)
}
#[cfg(feature = "alloc")]
generators!(Rational, 64, big);

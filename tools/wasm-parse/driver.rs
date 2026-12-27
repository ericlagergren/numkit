//! Differential checks and paired timings inside a SIMD-enabled WebAssembly module.
#![cfg(target_arch = "wasm32")]
#![cfg_attr(not(feature = "count"), no_std)]
#![deny(unsafe_code)]

use core::{hint::black_box, str::from_utf8};

use numkit::{Bid128, Rounding};

#[cfg(not(feature = "count"))]
#[panic_handler]
fn panic(_: &core::panic::PanicInfo<'_>) -> ! {
    core::arch::wasm32::unreachable()
}

fn check(text: &str) {
    let mode = Rounding::HalfEven;
    let fast = Bid128::parse_round(text, mode).map(|(x, s)| (x.to_bits(), s));
    let scalar = Bid128::const_parse_round(text, mode).map(|(x, s)| (x.to_bits(), s));
    assert_eq!(fast, scalar);
}

fn digits(buf: &mut [u8], mut seed: u32) {
    for b in buf {
        seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
        *b = b'0' + ((seed >> 16) % 10) as u8;
    }
}

/// Test sign, point, length, alignment, invalid bytes and fallback syntax.
#[allow(unsafe_code)] // Unique, fixed WebAssembly export name.
#[unsafe(no_mangle)]
pub extern "C" fn verify() -> u32 {
    let mut count = 0;
    for offset in 0..16 {
        for n in 0..=40 {
            for sign in [None, Some(b'-'), Some(b'+')] {
                let mut buf = [0u8; 60];
                let pad = usize::from(sign.is_some());
                buf[offset] = sign.unwrap_or_default();
                let data = &mut buf[offset..offset + pad + n];
                digits(&mut data[pad..], (offset * 41 + n) as u32);
                check(from_utf8(data).unwrap());
                count += 1;
                for i in pad..data.len() {
                    let old = data[i];
                    for c in 0..=127 {
                        data[i] = c;
                        check(from_utf8(data).unwrap());
                        count += 1;
                    }
                    data[i] = b'.';
                    if i + 1 < data.len() {
                        let j = data.len() - 1;
                        let was = data[j];
                        data[j] = b'.';
                        check(from_utf8(data).unwrap());
                        count += 1;
                        data[j] = was;
                    }
                    data[i] = old;
                }
            }
        }
    }
    for s in [
        "-.1234567890123456",
        "123456789012345.6e-12",
        "1234567é",
        "0000000000−0000",
        "NaN1111111",
        "-Infinity",
        "-0.000000000000000000000000000",
    ] {
        check(s);
        count += 1;
    }
    count
}

/// Keep host transitions outside the timed loop. Black-box the input for
/// both paths to prevent folding a constant decimal at compile time.
#[allow(unsafe_code)] // Unique, fixed WebAssembly export name.
#[unsafe(no_mangle)]
pub extern "C" fn measure(n: usize, point: usize, rounds: u32, simd: bool) -> u64 {
    let mut data = [0u8; 40];
    let s = &mut data[..n];
    digits(s, 193);
    if point < n {
        s[point] = b'.';
    }
    let text = from_utf8(s).unwrap();
    let mut total = 0u64;
    for _ in 0..rounds {
        let value = if simd {
            Bid128::parse_round(black_box(text), Rounding::HalfEven)
        } else {
            Bid128::const_parse_round(black_box(text), Rounding::HalfEven)
        }
        .unwrap()
        .0
        .to_bits();
        total = total.wrapping_add(value as u64 ^ (value >> 64) as u64);
    }
    total
}

//! Storage experiment only. The 512-bit records implement no decimal arithmetic.
mod storage;

use numkit::{Fixed256, Scaled256};
use storage::compare;

// 36 MiB for the narrowest layout. Half as many 64-byte records fit.
const ROWS: usize = 18 * 65_536;

#[derive(Clone, Copy)]
struct Fixed512<const S: i16>([u64; 8]);

// Follow Scaled256's byte storage to avoid four bytes of tail padding.
#[derive(Clone, Copy)]
struct Scaled512 {
    words: [[u8; 8]; 8],
    scale: i32,
}

fn extend([a, b, c, d]: [u64; 4]) -> [u64; 8] {
    let high = (d as i64 >> 63) as u64;
    [a, b, c, d, high, high, high, high]
}

fn narrow(words: [u64; 8]) -> Option<[u64; 4]> {
    let [a, b, c, d, e, f, g, h] = words;
    let sign = (d as i64 >> 63) as u64;
    (e == sign && f == sign && g == sign && h == sign).then_some([a, b, c, d])
}

// Keep identifiable symbols for measuring the conversion code.
#[inline(never)]
fn widen_fixed<const S: i16>(x: Fixed256<S>) -> Fixed512<S> {
    Fixed512(extend(x.raw()))
}

#[inline(never)]
fn narrow_fixed<const S: i16>(x: Fixed512<S>) -> Option<Fixed256<S>> {
    narrow(x.0).map(Fixed256::from_raw)
}

#[inline(never)]
fn widen_scaled(x: Scaled256) -> Scaled512 {
    Scaled512 {
        words: extend(x.raw()).map(u64::to_ne_bytes),
        scale: x.scale(),
    }
}

#[inline(never)]
fn narrow_scaled(x: Scaled512) -> Option<Scaled256> {
    narrow(x.words.map(u64::from_ne_bytes)).map(|raw| Scaled256::new(raw, x.scale))
}

fn check() {
    type Unit = Fixed256<2>;
    for value in [
        Unit::MIN,
        Unit::from_i128(-1),
        Unit::ZERO,
        Unit::from_i128(1),
        Unit::MAX,
    ] {
        let wide = widen_fixed(value);
        let sign = if value.is_sign_negative() {
            u64::MAX
        } else {
            0
        };
        assert_eq!(&wide.0[..4], &value.raw());
        assert_eq!(wide.0[4..], [sign; 4]);
        assert_eq!(narrow_fixed(wide), Some(value));
        for index in 4..8 {
            let mut corrupted = wide;
            corrupted.0[index] ^= 1;
            assert!(narrow_fixed(corrupted).is_none());
        }
        for scale in [i32::MIN, -1, 0, 2, i32::MAX] {
            let x = Scaled256::new(value.raw(), scale);
            let y = widen_scaled(x);
            assert_eq!(y.words.map(u64::from_ne_bytes), wide.0);
            // Numeric equality ignores quantum, especially on zero.
            assert_eq!(
                narrow_scaled(y).map(|v| (v.raw(), v.scale())),
                Some((x.raw(), scale))
            );
        }
    }

    // The first coefficients outside the signed 256-bit range.
    let mut above = extend(Unit::MIN.raw());
    above[4..].fill(0);
    let mut below = extend(Unit::MAX.raw());
    below[4..].fill(u64::MAX);
    let mut minimum = [0; 8];
    minimum[7] = 1 << 63;
    for words in [above, below, minimum, minimum.map(|w| !w)] {
        assert!(narrow_fixed(Fixed512::<2>(words)).is_none());
        assert!(
            narrow_scaled(Scaled512 {
                words: words.map(u64::to_ne_bytes),
                scale: 2
            })
            .is_none()
        );
    }
}

// The independent Python integer oracle supplies eight little-endian limbs,
// a runtime scale and whether the signed coefficient fits in 256 bits.
fn oracle() {
    fn fixed<const S: i16>(words: [u64; 8], expected: Option<[u64; 4]>) {
        let result = narrow_fixed(Fixed512::<S>(words));
        assert_eq!(result.map(|n| n.raw()), expected);
        if let Some(x) = result {
            assert_eq!(widen_fixed(x).0, words);
        }
    }
    let mut rows = 0;
    for line in std::io::stdin().lines() {
        rows += 1;
        let line = line.unwrap();
        let mut fields = line.split_whitespace();
        let words = std::array::from_fn(|_| fields.next().unwrap().parse::<u64>().unwrap());
        let scale = fields.next().unwrap().parse::<i32>().unwrap();
        let fits = fields.next().unwrap().parse::<bool>().unwrap();
        assert!(fields.next().is_none());
        let expected = fits.then(|| words[..4].try_into().unwrap());
        fixed::<{ i16::MIN }>(words, expected);
        fixed::<{ i16::MAX }>(words, expected);
        let result = narrow_scaled(Scaled512 {
            words: words.map(u64::to_ne_bytes),
            scale,
        });
        assert_eq!(
            result.map(|n| (n.raw(), n.scale())),
            expected.map(|n| (n, scale))
        );
        if let Some(x) = result {
            let wide = widen_scaled(x);
            assert_eq!(
                (wide.words.map(u64::from_ne_bytes), wide.scale),
                (words, scale)
            );
        }
    }
    println!("{rows}");
}

// Observe the low word and sign at a fixed scale, plus the stored scale
// where it varies. The checksum intentionally does not read every byte.
fn main() {
    if std::env::args().nth(1).as_deref() == Some("--oracle") {
        return oracle();
    }
    check();
    for (name, bytes, alignment) in [
        (
            "fixed256",
            size_of::<Fixed256<2>>(),
            align_of::<Fixed256<2>>(),
        ),
        (
            "fixed512",
            size_of::<Fixed512<2>>(),
            align_of::<Fixed512<2>>(),
        ),
        ("scaled256", size_of::<Scaled256>(), align_of::<Scaled256>()),
        ("scaled512", size_of::<Scaled512>(), align_of::<Scaled512>()),
    ] {
        eprintln!("{name} {bytes} bytes, alignment {alignment}");
    }
    if std::env::args().any(|arg| arg == "--check") {
        return;
    }
    println!("scale,case,trial,left_rows,right_rows,left_ns_per_row,right_ns_per_row");
    let rows: Vec<Fixed256<2>> = (0..ROWS as u64)
        .map(|i| {
            let a = i.wrapping_mul(0x9e37_79b9_7f4a_7c15);
            Fixed256::from_raw([a, !a, a.rotate_left(17), a.rotate_right(7)])
        })
        .collect();
    compare(
        "fixed",
        &rows,
        widen_fixed,
        narrow_fixed,
        |x| x.raw()[0] ^ (x.raw()[3] >> 63),
        |x| x.0[0] ^ (x.0[7] >> 63),
    );
    let scaled: Vec<_> = rows
        .iter()
        .enumerate()
        .map(|(i, x)| Scaled256::new(x.raw(), (i % 9) as i32 - 4))
        .collect();
    compare(
        "runtime",
        &scaled,
        widen_scaled,
        narrow_scaled,
        |x| x.raw()[0] ^ (x.raw()[3] >> 63) ^ x.scale() as u64,
        |x| {
            u64::from_ne_bytes(x.words[0]) ^ (u64::from_ne_bytes(x.words[7]) >> 63) ^ x.scale as u64
        },
    );
}

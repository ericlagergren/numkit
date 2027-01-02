//! Offline fixtures from the independent writers in tools/interop.
use std::collections::BTreeSet;

use numkit::{
    ArrowDecimal, ByteOrder, ConversionError, DotNetDecimal, ParquetDecimal, ParquetStorage,
    Scaled256,
};

fn bytes(s: &str) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let (pairs, rest) = s.as_bytes().as_chunks::<2>();
    assert!(rest.is_empty());
    pairs
        .iter()
        .map(|pair| Ok(u8::from_str_radix(str::from_utf8(pair)?, 16)?))
        .collect()
}

#[test]
fn pyarrow_scalar_payloads() -> Result<(), Box<dyn std::error::Error>> {
    let mut seen = BTreeSet::new();
    for line in include_str!("support/columns.txt").lines() {
        let [w, p, s, c, a, b] = line.split_whitespace().collect::<Vec<_>>()[..] else {
            panic!("{line}")
        };
        let (w, p, s) = (w.parse::<u8>()?, p.parse()?, s.parse::<i32>()?);
        assert!(seen.insert((w, s, c)));
        let expected: Scaled256 = format!("{c}E{}", -s).parse()?;
        let mut out = vec![0xaa; usize::from(w)];
        for order in [ByteOrder::Little, ByteOrder::Big] {
            let codec = ArrowDecimal::new(w, p, s, order)?;
            let mut payload = bytes(a)?;
            if order == ByteOrder::Big {
                payload.reverse();
            }
            codec.write(&expected, &mut out)?;
            assert_eq!(out, payload, "{line}");
            let x = codec.read(&payload)?;
            assert_eq!((x.raw(), x.scale()), (expected.raw(), s));
        }
        if s < 0 {
            assert_eq!(b, "-");
            continue;
        }
        let storage = match w {
            4 => ParquetStorage::Int32,
            8 => ParquetStorage::Int64,
            _ => ParquetStorage::Fixed(w),
        };
        let codec = ParquetDecimal::new(storage, p, s.try_into()?)?;
        let payload = bytes(b)?;
        assert_eq!(codec.write(&expected, &mut out)?, payload);
        let x = codec.read(&payload)?;
        assert_eq!((x.raw(), x.scale()), (expected.raw(), s));
    }
    assert_eq!(seen.len(), 56);
    Ok(())
}

fn words(s: &str) -> Result<[u32; 4], Box<dyn std::error::Error>> {
    let mut fields = s.split(',');
    let mut bits = [0; 4];
    for word in &mut bits {
        *word = u32::from_str_radix(fields.next().ok_or("missing word")?, 16)?;
    }
    assert!(fields.next().is_none());
    Ok(bits)
}

#[test]
fn system_decimal() -> Result<(), Box<dyn std::error::Error>> {
    let mut seen = BTreeSet::new();
    for line in include_str!("support/dotnet.txt").lines() {
        let mut fields = line.split_whitespace();
        let a = words(fields.next().ok_or("missing operand")?)?;
        let b = words(fields.next().ok_or("missing operand")?)?;
        assert!(seen.insert((a, b)));
        let (x, y) = (DotNetDecimal::from_bits(a)?, DotNetDecimal::from_bits(b)?);
        assert_eq!((x.to_bits(), y.to_bits()), (a, b));
        assert_eq!(u32::from(x.scale()), (a[3] >> 16) & 255);
        assert_eq!(x.is_sign_negative(), a[3] >> 31 == 1);
        for (i, got) in [
            x.checked_add(y),
            x.checked_sub(y),
            x.checked_mul(y),
            x.checked_div(y),
            x.checked_rem(y),
        ]
        .into_iter()
        .enumerate()
        {
            // Arithmetic compares numerical values. GetBits checks representation independently.
            let expected = match fields.next().unwrap() {
                "range" => Err(ConversionError::Range),
                "zero" => Err(ConversionError::DivisionByZero),
                value => Ok(value.parse::<DotNetDecimal>()?),
            };
            assert_eq!(got, expected, "op {i}, {line}");
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(seen.len(), 29 * 2 * 3 * 3);
    for flags in [1, 1 << 24, 29 << 16, 0x7fff_ffff] {
        assert_eq!(
            DotNetDecimal::from_bits([0, 0, 0, flags]),
            Err(ConversionError::Invalid)
        );
    }
    Ok(())
}

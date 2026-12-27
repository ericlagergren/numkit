//! CBOR tag 4 and large signed mantissas.
use numkit::{
    ConversionError as Error, Scaled256 as D, read_cbor_decimal as read,
    write_cbor_decimal as write,
};

#[test]
fn decimal_fraction() -> Result<(), Error> {
    let mut buf = [0; 42];
    let freezing = [0xc4, 0x82, 0x21, 0x19, 0x6a, 0xb3];
    assert_eq!(write(&D::from_i128(27315, 2), &mut buf)?, freezing);
    assert_eq!(read(&freezing)?, D::from_i128(27315, 2));
    assert_eq!(
        write(&D::from_i128(-25, -1), &mut buf)?,
        [0xc4, 0x82, 1, 0x38, 24]
    );
    for x in [
        D::ZERO,
        D::MIN,
        D::MAX,
        D::from_i128(-1, i32::MAX),
        D::from_i128(0, i32::MIN),
        D::from_i128(1 << 64, 0),
        D::from_i128(-(1 << 64), 0),
        D::from_i128(-(1 << 64) - 1, 4),
    ] {
        let bytes = write(&x, &mut buf)?;
        let y = read(bytes)?;
        assert_eq!((x.raw(), x.scale()), (y.raw(), y.scale()));
        for n in 0..bytes.len() {
            assert!(read(&bytes[..n]).is_err());
        }
    }
    let mut short = [0xaa; 41];
    assert_eq!(write(&D::MIN, &mut short), Err(Error::Invalid));
    assert_eq!(short, [0xaa; 41]);
    Ok(())
}
#[test]
fn malformed() {
    for bytes in [
        &[0xc5, 0x82, 0, 0][..],
        &[0xc4, 0x81, 0],
        &[0xc4, 0x82, 0, 0, 0],
        &[0xc4, 0x82, 0, 0xc2, 0x41],
        &[0xc4, 0x82, 0xc2, 0x40, 0],
        &[0xc4, 0x9f, 0, 0, 0xff],
    ] {
        assert!(read(bytes).is_err());
    }
    let mut large = vec![0xc4, 0x82, 0, 0xc2, 0x58, 32, 0x80];
    large.resize(38, 0);
    assert_eq!(read(&large), Err(Error::Range));
}

/// RFC 8949 sections 3.4.3, 3.4.4 and 4.1. The major type 1 argument is -1-n.
#[test]
fn preferred_widths_and_nonpreferred_input() -> Result<(), Error> {
    let mut out = [0xa5; 42];
    for (arg, n) in [
        (23u128, 0usize),
        (24, 1),
        (255, 1),
        (256, 2),
        (65535, 2),
        (65536, 4),
        (u32::MAX.into(), 4),
        (1 << 32, 8),
        (u64::MAX.into(), 8),
        (1 << 64, 9),
    ] {
        for neg in [false, true] {
            let x = D::from_i128(if neg { -1 - arg as i128 } else { arg as i128 }, 0);
            let mut expected = vec![0xc4, 0x82, 0];
            if n == 9 {
                expected.extend([if neg { 0xc3 } else { 0xc2 }, 0x49]);
            } else {
                expected.push(
                    (if neg { 0x20 } else { 0 })
                        | if n == 0 {
                            arg as u8
                        } else {
                            24 + n.ilog2() as u8
                        },
                );
            }
            expected.extend_from_slice(&arg.to_be_bytes()[16 - n..]);
            assert_eq!(write(&x, &mut out)?, expected);
            assert_eq!(read(&expected)?, x);
            for size in 0..expected.len() {
                out.fill(0xa5);
                assert_eq!(write(&x, &mut out[..size]), Err(Error::Invalid));
                assert_eq!(out, [0xa5; 42]);
            }
        }
    }
    let x = read(&[0xd8, 4, 0x98, 2, 0x38, 1, 0x19, 0, 1])?;
    assert_eq!((x.raw(), x.scale()), ([1, 0, 0, 0], 2));
    assert_eq!(write(&x, &mut out)?, [0xc4, 0x82, 0x21, 1]);
    Ok(())
}

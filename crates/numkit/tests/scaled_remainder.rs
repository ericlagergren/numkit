//! Align the two coefficients exactly in an independent 1024-bit reference.
use numkit::{ConversionError, DecimalFixed, Scaled128, Scaled256};
use ruint::aliases::U1024;

fn check<T: DecimalFixed + core::fmt::Debug>(
    parse: impl Fn(&str) -> Result<T, ConversionError>,
    a: U1024,
    b: U1024,
    last_gap: i32,
) -> Result<(), ConversionError> {
    // Cover every tabulated power and the first gap past the table.
    for gap in 0..=last_gap {
        // At most 77 + 155 decimal digits, below the 1024-bit limit.
        let scale = U1024::from(10).pow(U1024::from(gap));
        for d in [b, U1024::ONE] {
            let aligned = d * scale;
            for left in ["", "-"] {
                for right in ["", "-"] {
                    let x = parse(&format!("{left}{a}e-{gap}"))?;
                    let y = parse(&format!("{right}{d}"))?;
                    for (p, q, sign, rem) in [(x, y, left, a % aligned), (y, x, right, aligned % a)]
                    {
                        let sign = if rem == U1024::ZERO { "" } else { sign };
                        let want = parse(&format!("{sign}{rem}e-{gap}"))?;
                        let got = p.try_rem(&q)?;
                        assert_eq!((got, got.scale()), (want, gap), "{p:?} % {q:?}");
                    }
                }
            }
        }
    }
    Ok(())
}

// At gaps 41 and 79 the aligned divisor's low 256 or 512 bits equal
// the dividend. Truncating there would incorrectly return zero.
#[test]
fn scaled128() -> Result<(), ConversionError> {
    check(
        Scaled128::parse_quantum,
        U1024::from(111_640_776_459_647_778_038_511_153_295_128_526_848_u128),
        U1024::from(123_897_535_483_928_329_103_220_953_959_296_061_403_u128),
        78,
    )
}

#[test]
fn scaled256() -> Result<(), ConversionError> {
    check(
        Scaled256::parse_quantum,
        "43719141896756825993741609012396218932423533629632829656331660556880811393024"
            .parse()
            .map_err(|_| ConversionError::Invalid)?,
        "41564204582822051008679477494438122995186034043836419470943040475537468493228"
            .parse()
            .map_err(|_| ConversionError::Invalid)?,
        155,
    )
}

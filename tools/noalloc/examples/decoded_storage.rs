//! Decoded BID storage and classification. Arithmetic still uses BID.
#[path = "../src/counter.rs"]
mod counter;
#[path = "storage/reuse.rs"]
mod reuse;
mod storage;

use numkit::{Bid32, Bid64, Bid128, Rounding, Status};
use storage::compare;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
enum Kind {
    Finite,
    Infinity,
    Quiet,
    Signaling,
}

// A scan classifies signs, special values and finite quantum exponents.
// Each side consumes exactly the same metadata from the same input order.
fn key((negative, kind, exponent): (bool, Kind, i16)) -> u64 {
    (kind as u64) << 17 | (negative as u64) << 16 | exponent as u16 as u64
}

fn words() -> impl Iterator<Item = u128> {
    let mut state = 435_u128;
    std::iter::from_fn(move || {
        state ^= state << 23;
        state ^= state >> 17;
        state ^= state << 26;
        Some(state)
    })
}

macro_rules! format_pair {
    ($fast:ident, $bid:ident, $bits:ty, $shift:expr) => {
        #[repr(C)]
        #[derive(Clone, Copy)]
        struct $fast {
            coefficient: $bits,
            exponent: i16,
            kind: Kind,
            negative: bool,
        }

        impl $fast {
            const LOW: i64 = $bid::EMIN - ($bid::DIGITS as i64 - 1);
            const HIGH: i64 = $bid::EMAX - ($bid::DIGITS as i64 - 1);
            const STEERING: $bits = 3 << (<$bits>::BITS - 3);
            const HIGH_BIT: $bits = 1 << $shift;

            fn metadata(x: $bid) -> (bool, Kind, i16) {
                let (kind, exponent) = if x.is_finite() {
                    (Kind::Finite, x.exponent() as i16)
                } else if x.is_infinite() {
                    (Kind::Infinity, 0)
                } else if x.is_signaling() {
                    (Kind::Signaling, 0)
                } else {
                    (Kind::Quiet, 0)
                };
                (x.is_sign_negative(), kind, exponent)
            }

            // The steering bits move the exponent down two places and
            // replace three high coefficient bits with an implicit 100.
            #[inline(never)]
            fn unpack(x: $bid) -> Self {
                let (negative, kind, exponent) = Self::metadata(x);
                let bits = x.to_bits();
                let coefficient = if kind == Kind::Finite {
                    let c = if bits & Self::STEERING == Self::STEERING {
                        Self::HIGH_BIT | (bits & ((Self::HIGH_BIT >> 2) - 1))
                    } else {
                        bits & (Self::HIGH_BIT - 1)
                    };
                    if c > $bid::MAX_COEFFICIENT { 0 } else { c }
                } else {
                    x.payload().unwrap_or(0)
                };
                Self {
                    coefficient,
                    exponent,
                    kind,
                    negative,
                }
            }

            #[inline(never)]
            fn pack(self) -> $bid {
                let c = self.coefficient;
                let bits = match self.kind {
                    Kind::Infinity => $bid::INFINITY.to_bits(),
                    Kind::Quiet => $bid::NAN.to_bits() | c,
                    Kind::Signaling => $bid::SNAN.to_bits() | c,
                    Kind::Finite => {
                        let e = (i64::from(self.exponent) - Self::LOW) as $bits;
                        if c < Self::HIGH_BIT {
                            (e << $shift) | c
                        } else {
                            Self::STEERING | (e << ($shift - 2)) | (c - Self::HIGH_BIT)
                        }
                    }
                };
                $bid::from_bits(bits).with_sign(self.negative)
            }

            fn check() -> Result<(), Box<dyn std::error::Error>> {
                const {
                    assert!($fast::LOW >= i16::MIN as i64 && $fast::HIGH <= i16::MAX as i64);
                }
                // Exercise both coefficient encodings where steering is needed.
                for exponent in Self::LOW..=Self::HIGH {
                    for coefficient in [0, $bid::MAX_COEFFICIENT] {
                        let x = Self {
                            negative: true,
                            kind: Kind::Finite,
                            coefficient,
                            exponent: exponent as i16,
                        }
                        .pack();
                        assert!(x.is_canonical() && x.is_sign_negative());
                        assert_eq!(x.exponent(), exponent);
                        assert_eq!(Self::unpack(x).coefficient, coefficient);
                    }
                }
                let zero: $bid = "-0.000".parse()?;
                let trailing: $bid = "1.2300".parse()?;
                let quiet = $bid::NAN.with_payload($bid::MAX_PAYLOAD)?.with_sign(true);
                let signaling = $bid::SNAN.with_payload(37)?.with_sign(true);
                let bad =
                    $bid::from_bits(Self::STEERING | ((Self::HIGH_BIT >> 2) - 1)).with_sign(true);
                let bad_nan = $bid::from_bits($bid::NAN.to_bits() | ($bid::MAX_PAYLOAD + 1));
                assert!(!bad.is_canonical() && !bad_nan.is_canonical());
                assert_eq!(Self::unpack(bad).coefficient, 0);
                assert_eq!(Self::unpack(bad_nan).coefficient, 0);
                assert!(Self::unpack(zero).negative);
                assert_eq!(Self::unpack(zero).exponent, -3);
                assert_eq!(Self::unpack(trailing).exponent, -4);
                assert_eq!(Self::unpack(trailing).coefficient, 12300);
                assert_eq!(Self::unpack(quiet).coefficient, $bid::MAX_PAYLOAD);
                assert_eq!(Self::unpack(signaling).kind, Kind::Signaling);
                let edges = [
                    zero,
                    trailing,
                    quiet,
                    signaling,
                    bad,
                    bad_nan,
                    $bid::MIN,
                    $bid::MAX,
                    $bid::MIN_POSITIVE_SUBNORMAL,
                    $bid::NEG_INFINITY,
                ];
                for x in edges
                    .into_iter()
                    .chain(words().take(65_536).map(|w| $bid::from_bits(w as $bits)))
                {
                    let y = Self::unpack(x);
                    assert_eq!(y.pack().to_bits(), x.canonical().to_bits());
                    if x.is_finite() {
                        assert_eq!(i64::from(y.exponent), x.exponent());
                    }
                }
                let inexact = Status::INEXACT | Status::ROUNDED;
                for (a, b, required) in [
                    (quiet, $bid::ONE, Status::EMPTY),
                    (signaling, $bid::ONE, Status::INVALID_OPERATION),
                    ($bid::MAX, $bid::MAX, Status::OVERFLOW | inexact),
                    ($bid::ONE, $bid::MIN_POSITIVE_SUBNORMAL, inexact),
                    (bad, zero, Status::EMPTY),
                ] {
                    let (expected, flags) = a.add_round(b, Rounding::HalfEven);
                    let (sum, actual) = Self::unpack(a)
                        .pack()
                        .add_round(Self::unpack(b).pack(), Rounding::HalfEven);
                    assert_eq!((sum.to_bits(), actual), (expected.to_bits(), flags));
                    assert_eq!(flags, required);
                }
                eprintln!(
                    "{}: {}..={}, {} -> {} bytes, alignment {}",
                    stringify!($bid),
                    Self::LOW,
                    Self::HIGH,
                    size_of::<$bid>(),
                    size_of::<Self>(),
                    align_of::<Self>()
                );
                Ok(())
            }

            // The Python oracle supplies expected decoded fields, canonical
            // word and the result of adding the second operand after repacking.
            fn oracle(fields: &[&str]) {
                let [
                    raw,
                    sign,
                    kind,
                    coefficient,
                    exponent,
                    packed,
                    rhs,
                    sum,
                    flags,
                ] = fields
                else {
                    panic!("invalid oracle row");
                };
                let x = Self::unpack($bid::from_bits(raw.parse().unwrap()));
                assert_eq!(x.negative, sign.parse::<bool>().unwrap());
                assert_eq!(x.kind as u8, kind.parse::<u8>().unwrap());
                assert_eq!(x.coefficient, coefficient.parse::<$bits>().unwrap());
                assert_eq!(x.exponent, exponent.parse::<i16>().unwrap());
                assert_eq!(x.pack().to_bits(), packed.parse::<$bits>().unwrap());
                let y = Self::unpack($bid::from_bits(rhs.parse().unwrap()));
                let (z, status) = x.pack().add_round(y.pack(), Rounding::HalfEven);
                assert_eq!(z.to_bits(), sum.parse::<$bits>().unwrap(), "{fields:?}");
                let mut expected = Status::EMPTY;
                for name in flags.split(',') {
                    expected |= match name {
                        "-" => Status::EMPTY,
                        "Clamped" => Status::CLAMPED,
                        "Inexact" => Status::INEXACT,
                        "InvalidOperation" => Status::INVALID_OPERATION,
                        "Overflow" => Status::OVERFLOW,
                        "Rounded" => Status::ROUNDED,
                        "Subnormal" => Status::SUBNORMAL,
                        "Underflow" => Status::UNDERFLOW,
                        _ => panic!("unexpected condition {name}"),
                    };
                }
                assert_eq!(status, expected, "{fields:?}");
            }

            // Keep identifiable symbols for local stack and code inspection.
            #[inline(never)]
            fn packed(input: &[$bid], output: &mut [$bid], passes: usize) -> u64 {
                let value = reuse::scan(input, passes, &|x| key(Self::metadata(x)));
                reuse::write(input, output, &$bid::canonical);
                value
            }

            // One block covering the source gives the full-column comparison.
            #[inline(never)]
            fn decoded(
                input: &[$bid],
                output: &mut [$bid],
                scratch: &mut [Self],
                passes: usize,
            ) -> u64 {
                let mut value = 0u64;
                let rows = scratch.len();
                for (src, dst) in input.chunks(rows).zip(output.chunks_mut(rows)) {
                    let block = &mut scratch[..src.len()];
                    reuse::write(src, block, &Self::unpack);
                    let sum =
                        reuse::scan(block, passes, &|x| key((x.negative, x.kind, x.exponent)));
                    value = value.wrapping_add(sum);
                    reuse::write(block, dst, &Self::pack);
                }
                value
            }

            fn measure(study: &str) {
                let n = if study == "--check" {
                    // Two whole blocks and a partial final block.
                    2 * reuse::block_rows::<Self>() + 13
                } else {
                    36 * 1024 * 1024 / size_of::<$bid>()
                };
                let input: Vec<_> = words()
                    .take(n)
                    .map(|w| $bid::from_bits(w as $bits))
                    .collect();
                if matches!(study, "--blocks" | "--check") {
                    return reuse::blocks(
                        stringify!($bid),
                        &input,
                        Self::unpack(input[0]),
                        Self::packed,
                        Self::decoded,
                        |x| u128::from(x.to_bits()),
                        study == "--check",
                    );
                }
                if study == "--reuse" {
                    return reuse::measure(
                        stringify!($bid),
                        &input,
                        Self::unpack,
                        Self::pack,
                        $bid::canonical,
                        (
                            |x| key(Self::metadata(x)),
                            |x: Self| key((x.negative, x.kind, x.exponent)),
                        ),
                        |x| u128::from(x.to_bits()),
                    );
                }
                compare(
                    stringify!($bid),
                    &input,
                    Self::unpack,
                    Self::pack,
                    |x| key(Self::metadata(*x)),
                    |x| key((x.negative, x.kind, x.exponent)),
                );
            }
        }
    };
}

// Low coefficient bits below the exponent for unsteered finite BID.
format_pair!(DecimalFast32, Bid32, u32, 23);
format_pair!(DecimalFast64, Bid64, u64, 53);
format_pair!(DecimalFast128, Bid128, u128, 113);

fn main() -> Result<(), Box<dyn std::error::Error>> {
    if std::env::args().nth(1).as_deref() == Some("--oracle") {
        let mut rows = 0;
        for line in std::io::stdin().lines() {
            rows += 1;
            let line = line?;
            let fields: Vec<_> = line.split_whitespace().collect();
            match fields[0] {
                "32" => DecimalFast32::oracle(&fields[1..]),
                "64" => DecimalFast64::oracle(&fields[1..]),
                "128" => DecimalFast128::oracle(&fields[1..]),
                _ => panic!("invalid width"),
            }
        }
        println!("{rows}");
        return Ok(());
    }
    DecimalFast32::check()?;
    DecimalFast64::check()?;
    DecimalFast128::check()?;
    let arg = std::env::args().nth(1).unwrap_or_default();
    match arg.as_str() {
        "--check" => {}
        "--blocks" => println!("format,rows,block_rows,passes,trial,packed_ns,full_ns,block_ns"),
        "--reuse" => println!("format,rows,passes,trial,packed_ns_per_row,decoded_ns_per_row"),
        _ => println!("format,case,trial,left_rows,right_rows,left_ns_per_row,right_ns_per_row"),
    }
    DecimalFast32::measure(&arg);
    DecimalFast64::measure(&arg);
    DecimalFast128::measure(&arg);
    Ok(())
}

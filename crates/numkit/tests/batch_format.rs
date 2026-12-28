//! Compare all fields with scalar Display, including every capacity boundary.
use core::fmt::Display;

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, DecimalClassify, DotNetDecimal, Dpd32, Dpd64,
    Dpd96, Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, Scaled96,
    Scaled128, Scaled256,
    batch::{FormatError, format},
};

fn check<T: DecimalClassify + Copy + Display>(values: &[T]) {
    let strings: Vec<_> = values.iter().map(ToString::to_string).collect();
    let text = strings.concat();
    let mut expected = vec![0];
    let mut total = 0;
    for s in strings {
        total += s.len();
        expected.push(total);
    }
    for capacity in 0..=text.len() + 1 {
        let mut bytes = vec![0xff; capacity + 2];
        let mut offsets = vec![usize::MAX; values.len() + 1];
        let r = format(values, &mut bytes[..capacity], &mut offsets);
        let index = expected.partition_point(|&n| n <= capacity) - 1;
        let written = expected[index];
        if index == values.len() {
            assert_eq!(r, Ok(text.len()));
        } else {
            assert_eq!(r, Err(FormatError::Capacity { index, written }));
        }
        assert_eq!(&bytes[..written], &text.as_bytes()[..written]);
        assert!(bytes[written..].iter().all(|&b| b == 0xff));
        assert_eq!(offsets[..=index], expected[..=index]);
        assert!(offsets[index + 1..].iter().all(|&i| i == usize::MAX));
    }
}

#[test]
fn every_capacity() {
    check::<Bid64>(&[]);
    macro_rules! finite {
        ($($t:ty),+) => {$(
            check(&["-0.01","0","123.40"].map(|s| <$t>::parse_exact(s).unwrap()));
        )+};
    }
    finite!(Fixed32<2>,Fixed64<2>,Fixed96<2>,Fixed128<2>,Fixed256<2>,Numeric<9,2>,
        Compact64,Scaled96,Scaled128,Scaled256,DotNetDecimal);
    macro_rules! ieee {
        ($($t:ty),+) => {$(
            check(&["-0.00","1e+30","-Infinity","NaN123","sNaN1"].map(|s| <$t>::parse_exact(s).unwrap()));
        )+};
    }
    ieee!(
        Bid32, Bid64, Bid96, Bid128, Bid256, Dpd32, Dpd64, Dpd96, Dpd128, Dpd256
    );
}

#[test]
fn fixed_fields_preserve_the_whole_coefficient_at_every_capacity() {
    macro_rules! limits {
        ($($t:ty),+ $(,)?) => {$(
            check(&[<$t>::ZERO, <$t>::MIN, <$t>::MAX, <$t>::ZERO]);
        )+};
    }
    limits!(
        Fixed32<-4>, Fixed64<0>, Fixed96<9>, Fixed128<39>, Fixed256<19>,
        Numeric<1, 3>, Numeric<18, -3>, Numeric<19, 0>, Numeric<38, 38>,
        Numeric<39, 2>, Numeric<76, 75>,
    );
    // A mix of integer widths, including a zero inside a lower 36-digit group.
    type F = Fixed256<60>;
    check(&[
        F::ZERO,
        F::from_i128(-17),
        F::from_i128(i128::MIN),
        F::from_raw([0, 0, 1, 0]),
        F::parse_exact("1000000000000000.01").unwrap(),
        F::MIN,
    ]);
    // The first row takes one byte. The next needs more than the Display
    // staging area, even for a single nonzero digit.
    type G = Fixed64<-200>;
    check(&[G::ZERO, G::from_raw(-9), G::MAX, G::ZERO]);
}

#[test]
fn both_extreme_scales_check_the_complete_row_before_writing() {
    fn check_pair<T: DecimalClassify + Copy + Display>(a: T, b: T, first: &str, second: &str) {
        let n = first.len();
        let size = n + second.len();
        for cap in [0, n - 1, n, size - 1, size, size + 1] {
            let mut bytes = vec![0xfe; size + 2];
            let mut ends = [usize::MAX; 3];
            let result = format(&[a, b], &mut bytes[..cap], &mut ends);
            let (written, expected) = if cap < n {
                (
                    0,
                    Err(FormatError::Capacity {
                        index: 0,
                        written: 0,
                    }),
                )
            } else if cap < size {
                (
                    n,
                    Err(FormatError::Capacity {
                        index: 1,
                        written: n,
                    }),
                )
            } else {
                (size, Ok(size))
            };
            assert_eq!(result, expected);
            let text = [first, second].concat();
            assert_eq!(bytes[..written], text.as_bytes()[..written]);
            assert!(bytes[written..].iter().all(|&b| b == 0xfe));
            let mut expected_ends = [0, usize::MAX, usize::MAX];
            if written >= n {
                expected_ends[1] = n;
            }
            if written == size {
                expected_ends[2] = size;
            }
            assert_eq!(ends, expected_ends);
        }
    }

    type Tiny = Numeric<1, 32767>;
    let zeros = "0".repeat(32766);
    check_pair(
        Tiny::ZERO,
        Tiny::MIN,
        &format!("0.{zeros}0"),
        &format!("-0.{zeros}9"),
    );
    type Huge = Fixed256<-32768>;
    let integer = Fixed256::<0>::MIN.to_string();
    check_pair(Huge::ZERO, Huge::MIN, "0", &(integer + &"0".repeat(32768)));
}

#[test]
fn long_fields_and_staging_boundaries() {
    check(&[Fixed32::<125>::from_raw(-1)]);
    check(&[Fixed32::<126>::from_raw(-1)]);
    check(&[Fixed32::<-199>::from_raw(17), Fixed32::from_raw(-3)]);
    let mut bytes = [0x55; 4];
    let mut offsets = [9; 2];
    assert_eq!(
        format(&[Fixed32::<32767>::from_raw(1)], &mut bytes, &mut offsets),
        Err(FormatError::Capacity {
            index: 0,
            written: 0
        })
    );
    assert_eq!(bytes, [0x55; 4]);
    assert_eq!(offsets, [0, 9]);
}

#[test]
fn length_rejected_before_writing() {
    let mut bytes = [0x55; 16];
    for n in [0, 1, 3] {
        let mut offsets = vec![9; n];
        assert_eq!(
            format(&[Bid64::ONE], &mut bytes, &mut offsets),
            Err(FormatError::Length)
        );
        assert_eq!(offsets, vec![9; n]);
        assert_eq!(bytes, [0x55; 16]);
    }
}

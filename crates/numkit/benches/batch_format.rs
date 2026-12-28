//! Compare packed output to scalar Display into a reused string. Capacity
//! trials count rows visited, including the first field that does not fit.
use std::{
    fmt::{Display, Write},
    hint::black_box,
};

use numkit::{DecimalClassify, Fixed64, Fixed128, Fixed256, Scaled128, batch};

#[path = "batch/measure.rs"]
mod measure;

fn compare<T: DecimalClassify + Copy + Display>(
    input: &[T],
    [scalar, packed, short]: [&str; 3],
) -> Result<(), Box<dyn std::error::Error>> {
    let n = input.len();
    let mut text = String::new();
    let mut ends = vec![0; n + 1];
    measure::run(scalar, n, || {
        text.clear();
        for (value, end) in black_box(input).iter().zip(ends.iter_mut().skip(1)) {
            write!(text, "{value}")?;
            *end = text.len();
        }
        black_box((&text, &ends));
        Ok(())
    })?;
    let mut bytes = vec![0; text.len()];
    let mut offsets = vec![0; n + 1];
    measure::run(packed, n, || {
        batch::format(black_box(input), &mut bytes, &mut offsets)?;
        black_box((&bytes, &offsets));
        Ok(())
    })?;
    assert_eq!(bytes, text.as_bytes());
    assert_eq!(offsets, ends);

    let index = n / 2;
    let written = ends[index];
    let capacity = ends[index + 1] - 1;
    let mut result = Ok(0);
    bytes.fill(0xff);
    offsets.fill(usize::MAX);
    measure::run(short, index + 1, || {
        result = batch::format(black_box(input), &mut bytes[..capacity], &mut offsets);
        black_box((&result, &bytes, &offsets));
        Ok(())
    })?;
    assert_eq!(result, Err(batch::FormatError::Capacity { index, written }));
    assert_eq!(&bytes[..written], &text.as_bytes()[..written]);
    assert!(bytes[written..].iter().all(|&b| b == 0xff));
    assert_eq!(&offsets[..=index], &ends[..=index]);
    assert!(offsets[index + 1..].iter().all(|&i| i == usize::MAX));
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("operation,rows,median_ns_per_row");
    for n in [7, 1024, 65537] {
        let input: Vec<_> = (0..n)
            .map(|i| Fixed64::<2>::from_raw(i as i64 - 923))
            .collect();
        compare(&input, ["scalar_format", "batch_format", "short_format"])?;
        let mut state = 917_203u64;
        let mut word = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let wide: Vec<_> = (0..n)
            .map(|_| Fixed256::<30>::from_raw([word(), word(), word(), word()]))
            .collect();
        compare(&wide, ["scalar_wide", "batch_wide", "short_wide"])?;
        let scaled: Vec<_> = (0..n)
            .map(|_| Scaled128::new(i128::from(word() as i64), word() as i32 % 40))
            .collect();
        compare(&scaled, ["scalar_scaled", "batch_scaled", "short_scaled"])?;
        if n == 1024 {
            let long: Vec<_> = (0..n)
                .map(|_| Fixed128::<200>::from_raw(i128::from(word() as i64)))
                .collect();
            compare(&long, ["scalar_long", "batch_long", "short_long"])?;
        }
    }
    Ok(())
}

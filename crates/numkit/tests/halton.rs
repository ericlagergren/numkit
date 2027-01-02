//! Digit inversion, product cells, maximum index and exhausted cursors.

use std::collections::BTreeSet;

use numkit::{
    ConversionError::{self, Invalid},
    Halton, HaltonPoint, Rational128 as R,
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn dimensions_and_absolute_indexing() -> Test {
    const FIRST: Result<Halton, ConversionError> = Halton::new(2, 1);
    assert!(matches!(Halton::new(0, 0), Err(Invalid)));
    assert_eq!(Halton::new(Halton::MAX_DIMENSION + 1, 0)?.dimensions(), 65);
    #[cfg(target_pointer_width = "64")]
    {
        const PI_2_64: usize = 425_656_284_035_217_743;
        assert_eq!(Halton::new(PI_2_64, 0)?.dimensions(), PI_2_64);
        assert!(matches!(
            Halton::new(PI_2_64 + 1, 0),
            Err(ConversionError::Range)
        ));
        assert!(matches!(
            Halton::new(usize::MAX, 0),
            Err(ConversionError::Range)
        ));
        assert_eq!(
            Halton::new(10_000, 1)?.point_at(1).nth(9_999),
            Some(R::new(1, 104_729)?)
        );
    }
    let mut sequence = FIRST?;
    assert_eq!(sequence.dimensions(), 2);
    assert!(sequence.point_at(0).eq([R::ZERO; 2]));
    for (k, (n, d, m, q)) in [
        (1, 2, 1, 3),
        (1, 4, 2, 3),
        (3, 4, 1, 9),
        (1, 8, 4, 9),
        (5, 8, 7, 9),
        (3, 8, 2, 9),
    ]
    .into_iter()
    .enumerate()
    {
        let index = u64::try_from(k)? + 1;
        let expected = [R::new(n, d)?, R::new(m, q)?];
        let point = sequence.next().ok_or("missing prefix")?;
        assert_eq!(point.index(), index);
        assert!(point.eq(expected));
        assert!(sequence.point_at(index).eq(expected));
    }
    let saved = sequence.clone();
    let later = sequence.nth(27).ok_or("missing later point")?;
    assert_eq!(later.index(), 34);
    assert!(later.eq(saved.point_at(34)));
    assert_eq!(
        saved.take(3).map(|p| p.index()).collect::<Vec<_>>(),
        [7, 8, 9]
    );
    Ok(())
}

#[test]
fn exact_digits_across_all_prime_bases() -> Test {
    let sequence = Halton::new(200, 0)?;
    let primes = (2..=1223u64)
        .filter(|&x| (2..x).all(|d| !x.is_multiple_of(d)))
        .collect::<Vec<_>>();
    assert_eq!(primes.len(), sequence.dimensions());
    assert_eq!(primes[64], 313);
    assert_eq!(primes[99], 541);
    assert_eq!(primes[199], 1223);
    let unit = sequence.point_at(1).collect::<Vec<_>>();
    assert_eq!(unit[64], R::new(1, 313)?);
    assert_eq!(unit[99], R::new(1, 541)?);
    assert_eq!(unit[199], R::new(1, 1223)?);
    let mut seed = 435u64;
    let indices = (0..120).map(|_| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        seed
    });
    for i in [0, 1, 2, 310, 311, 312, 313, 541, 1223, 1 << 63, u64::MAX]
        .into_iter()
        .chain(indices)
    {
        let point = sequence.point_at(i);
        assert_eq!(point.len(), sequence.dimensions());
        for (coordinate, &base) in point.zip(&primes) {
            assert!(coordinate >= R::ZERO && coordinate < R::ONE);
            let (signed, d) = coordinate.into_parts();
            assert_eq!(R::new(signed, d)?, coordinate);
            let mut n = u128::try_from(signed)?;
            // Extract the fractional digits from the returned rational
            // and compare to successive least significant integer digits.
            let mut rest = i;
            let mut expected_d = 1;
            while rest > 0 {
                n *= u128::from(base);
                assert_eq!(n / d, u128::from(rest % base));
                n %= d;
                expected_d *= u128::from(base);
                rest /= base;
            }
            assert_eq!((n, d), (0, expected_d));
        }
    }
    Ok(())
}

#[test]
fn every_cell_of_a_product_grid_covered_once() -> Test {
    // A full period of the first 3 binary, 2 ternary and 1 quinary
    // digits has one point in every cell, even after shifting the start.
    const SIZE: usize = 8 * 9 * 5;
    for start in [0, 1, 2_345_678_901, u64::MAX - 359] {
        let mut cells = BTreeSet::new();
        for point in Halton::new(3, start)?.take(SIZE) {
            let mut cell = 0;
            for (x, bins) in point.zip([8u128, 9, 5]) {
                let (n, d) = x.into_parts();
                cell = cell * bins + u128::try_from(n)? * bins / d;
            }
            assert!(cell < 360 && cells.insert(cell));
        }
        assert_eq!(cells.len(), SIZE);
    }
    Ok(())
}

#[test]
fn coordinate_cursor_can_read_from_both_ends() -> Test {
    let mut point = Halton::new(64, 1)?.point_at(1);
    assert_eq!(point.next_back(), Some(R::new(1, 311)?));
    assert_eq!(point.next(), Some(R::new(1, 2)?));
    assert_eq!(point.nth(1), Some(R::new(1, 5)?));
    assert_eq!(point.nth_back(1), Some(R::new(1, 293)?));
    assert_eq!(point.len(), 58);
    assert_eq!(point.index(), 1);
    assert_eq!(point.nth(usize::MAX), None);
    assert_eq!(point.next_back(), None);
    assert_eq!(point.next(), None);
    assert_eq!(point.len(), 0);
    assert_eq!(point.index(), 1);

    // Cross the 64-dimension boundary from both ends.
    let mut wide = Halton::new(200, 1)?.point_at(1);
    assert_eq!(wide.next_back(), Some(R::new(1, 1223)?));
    assert_eq!(wide.nth(64), Some(R::new(1, 313)?));
    assert_eq!(wide.nth_back(99), Some(R::new(1, 541)?));
    assert_eq!(wide.len(), 34);
    assert_eq!(wide.nth_back(33), Some(R::new(1, 317)?));
    assert_eq!(wide.next(), None);
    assert_eq!(wide.next_back(), None);
    assert_eq!(wide.len(), 0);

    // Stepping backwards across 64 into the static table.
    let mut crossing = Halton::new(66, 1)?.point_at(1);
    assert_eq!(crossing.nth(62), Some(R::new(1, 307)?));
    assert_eq!(crossing.next_back(), Some(R::new(1, 317)?));
    assert_eq!(crossing.next_back(), Some(R::new(1, 313)?));
    assert_eq!(crossing.next_back(), Some(R::new(1, 311)?));
    assert_eq!(crossing.next_back(), None);
    Ok(())
}

fn index(point: HaltonPoint) -> u64 {
    point.index()
}

#[test]
fn complete_stream_and_maximum_skip() -> Test {
    let full = Halton::new(1, 0)?;
    assert_eq!(full.size_hint(), (usize::MAX, None));
    assert_eq!(full.clone().last().map(index), Some(u64::MAX));
    let start = u64::MAX - u64::try_from(usize::MAX)?;
    let mut large = Halton::new(1, start)?;
    assert_eq!(large.size_hint(), (usize::MAX, None));
    let mut skipped = large.clone().skip(usize::MAX);
    assert_eq!(skipped.next().map(index), Some(u64::MAX));
    assert_eq!(skipped.next().map(index), None);
    assert_eq!(skipped.last().map(index), None);
    let mut end = large.nth(usize::MAX).ok_or("skipped last point")?;
    assert_eq!(end.index(), u64::MAX);
    assert_eq!(end.next(), Some(R::new(i128::from(u64::MAX), 1u128 << 64)?));
    assert_eq!(large.next().map(index), None);
    assert_eq!(large.nth(1).map(index), None);
    assert_eq!(large.size_hint(), (0, Some(0)));
    assert!(large.point_at(0).eq([R::ZERO]));
    assert_eq!(large.last().map(index), None);

    let mut shorter = Halton::new(1, start + 1)?;
    assert_eq!(shorter.size_hint(), (usize::MAX, Some(usize::MAX)));
    assert_eq!(shorter.clone().skip(usize::MAX).last().map(index), None);
    assert_eq!(shorter.nth(usize::MAX).map(index), None);
    assert_eq!(shorter.next().map(index), None);
    assert_eq!(shorter.size_hint(), (0, Some(0)));
    Ok(())
}

#[test]
fn last_point_then_stable_exhaustion() -> Test {
    let mut sequence = Halton::new(2, u64::MAX - 2)?;
    assert_eq!(sequence.size_hint(), (3, Some(3)));
    assert_eq!(sequence.nth(1).map(index), Some(u64::MAX - 1));
    assert_eq!(sequence.size_hint(), (1, Some(1)));
    assert_eq!(sequence.next().map(index), Some(u64::MAX));
    assert_eq!(sequence.size_hint(), (0, Some(0)));
    assert_eq!(sequence.next().map(index), None);
    assert_eq!(sequence.skip(1).last().map(index), None);
    Ok(())
}

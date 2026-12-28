//! Exact weight intervals and sampling distinct positions in place.

use numkit::{
    ConversionError::{Invalid, Range},
    sampling::{Categorical, Pcg32},
};

use super::Test;

#[test]
fn weight_validation_before_writes() -> Test {
    let mut storage = [17u32; 6];
    for (weights, error) in [
        (&[][..], Invalid),
        (&[0, 0, 0], Invalid),
        (&[1; 7], Range),
        (&[u32::MAX, 0, 1], Range),
        (&[1, 1, u32::MAX - 2, 0, 1], Range),
        (&[1 << 31, 1 << 31], Range),
    ] {
        assert_eq!(Categorical::new(weights, &mut storage).unwrap_err(), error);
        assert_eq!(storage, [17; 6]);
    }
    let dist = Categorical::new(&[0, 1, 0, u32::MAX - 1, 0], &mut storage)?;
    assert_eq!(dist.total_weight(), u32::MAX);
    assert_eq!(storage, [0, 1, 1, u32::MAX, u32::MAX, 17]);
    Ok(())
}

#[test]
fn exact_boundary_at_maximum_total() -> Test {
    let mut rng = Pcg32::new(42, 54)?;
    let first = rng.clone().next_u32();
    let mut storage = [0u32; 5];
    let weights = [first, 0, 1, 0, u32::MAX - first - 1];
    let dist = Categorical::new(&weights, &mut storage)?;
    assert_eq!(dist.draw(&mut rng), 2);
    assert_eq!(rng.next_u32(), 0x7b47f409);

    // The first word is zero here. A maximum bound rejects it.
    let mut rng = Pcg32::new(u64::MAX, 0)?;
    let mut expected = rng.clone();
    expected.advance(2);
    let dist = Categorical::new(&[0, u32::MAX, 0], &mut storage)?;
    assert_eq!(dist.draw(&mut rng), 1);
    assert_eq!(rng, expected);
    let dist = Categorical::new(&[0, 1, 0], &mut storage)?;
    assert_eq!(dist.draw(&mut rng), 1);
    expected.advance(1);
    assert_eq!(rng, expected);
    Ok(())
}

#[test]
fn compare_small_weights_with_expanded_bags() -> Test {
    let mut rng = Pcg32::new(24, 73)?;
    let mut expected = rng.clone();
    for bits in 1u32..1024 {
        let mut scratch = [0; 5];
        let weights: [u32; 5] = core::array::from_fn(|i| (bits >> (2 * i)) & 3);
        let bag = weights
            .iter()
            .enumerate()
            .flat_map(|(i, &w)| core::iter::repeat_n(i, w as usize))
            .collect::<Vec<_>>();
        let dist = Categorical::new(&weights, &mut scratch)?;
        assert_eq!(usize::try_from(dist.total_weight())?, bag.len());
        for _ in 0..32 {
            let ticket = expected.sample_below(u32::try_from(bag.len())?)?;
            assert_eq!(dist.draw(&mut rng), bag[ticket as usize]);
        }
        assert_eq!(rng, expected);
    }
    Ok(())
}

#[test]
fn partial_shuffle_preserves_every_position() -> Test {
    let mut rng = Pcg32::new(7, 435)?;
    let mut expected = rng.clone();
    for n in 0..=32 {
        for take in 0..=n {
            let mut values = (0..n).collect::<Vec<_>>();
            let mut bag = values.clone();
            let mut plan = Vec::new();
            for _ in 0..take {
                let pick = if bag.len() == 1 {
                    0
                } else {
                    expected.sample_below(u32::try_from(bag.len())?)? as usize
                };
                let chosen = bag[pick];
                bag[pick] = bag[0];
                bag.remove(0);
                plan.push(chosen);
            }
            let (selected, remaining) = rng.sample_without_replacement(&mut values, take)?;
            assert_eq!(selected, &plan);
            assert_eq!(remaining, &bag);
            assert_eq!(rng, expected);
            values.sort_unstable();
            assert!(values.into_iter().eq(0..n));
        }
    }
    Ok(())
}

#[test]
fn rejection_is_atomic_and_does_not_require_copy() -> Test {
    let mut rng = Pcg32::new(42, 54)?;
    let prior = rng.clone();
    let mut values = ["x", "x", "y"].map(String::from);
    let original = values.clone();
    assert_eq!(
        rng.sample_without_replacement(&mut values, usize::MAX),
        Err(Invalid)
    );
    assert_eq!(values, original);
    assert_eq!(rng, prior);
    #[cfg(target_pointer_width = "64")]
    {
        // Zero-sized elements let us test a large logical length with
        // no large allocation.
        let mut huge = vec![(); u32::MAX as usize + 1];
        assert_eq!(rng.sample_without_replacement(&mut huge, 1), Err(Range));
        assert_eq!(rng, prior);
    }
    let (chosen, rest) = rng.sample_without_replacement(&mut values, 3)?;
    assert!(rest.is_empty());
    chosen.sort_unstable();
    assert_eq!(chosen, &original);
    Ok(())
}

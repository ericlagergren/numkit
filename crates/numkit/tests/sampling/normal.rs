//! Correct rounding of scalar and vector midpoint-grid Gaussian projections.

use numkit::Decimal as D;

use super::{Invalid, Pcg32, Test};

// tools/sampling_normal.py uses the exact binary midpoint probability,
// directed MPFR forward checks and exact libmpdec projections.
const REFERENCES: &str = include_str!("normal.txt");

#[test]
fn scalar_cancellation_rounding_boundaries_and_complementary_words() -> Test {
    let mut count = 0;
    for line in REFERENCES.lines().filter_map(|s| s.strip_prefix("scalar ")) {
        let fields: Vec<_> = line.split_whitespace().collect();
        let [
            case,
            seed,
            stream,
            skip,
            word,
            precision,
            mean,
            scale,
            expected,
        ] = fields[..]
        else {
            return Err(format!("malformed scalar reference: {line}").into());
        };
        let mut rng = Pcg32::new(seed.parse()?, stream.parse()?)?;
        rng.advance(skip.parse()?);
        let mut replay = rng.clone();
        assert_eq!(replay.next_u64(), u64::from_str_radix(word, 16)?);
        assert_eq!(
            rng.normal(&mean.parse()?, &scale.parse()?, precision.parse()?),
            Ok(expected.parse::<D>()?),
            "{case} with word {word}"
        );
        assert_eq!(rng, replay, "{case} with word {word}");
        count += 1;
    }
    assert_eq!(count, 16);
    Ok(())
}

#[test]
fn multivariate_cancellation_with_mixed_factors_and_replay() -> Test {
    const DIMENSION: usize = 4;
    let mut lower = vec![D::ZERO; DIMENSION * DIMENSION];
    let mut mean = Vec::new();
    let mut expected = Vec::new();
    for (row, line) in REFERENCES
        .lines()
        .filter_map(|s| s.strip_prefix("row "))
        .enumerate()
    {
        let fields: Vec<_> = line.split_whitespace().collect();
        let [location, reference, factors @ ..] = fields.as_slice() else {
            return Err(format!("malformed vector reference: {line}").into());
        };
        assert_eq!(factors.len(), row + 1);
        mean.push(location.parse()?);
        expected.push(reference.parse::<D>()?);
        for (column, factor) in factors.iter().enumerate() {
            lower[row * DIMENSION + column] = factor.parse()?;
        }
    }
    assert_eq!(mean.len(), DIMENSION);

    let start = Pcg32::new(42, 54)?;
    let mut rng = start.clone();
    let mut bad_lower = lower.clone();
    bad_lower[2 * DIMENSION + 3] = D::ONE;
    assert_eq!(rng.multivariate_normal(&mean, &bad_lower, 34), Err(Invalid));
    assert_eq!(rng, start);
    let mut replay = start;
    replay.advance(8);
    let values = rng.multivariate_normal(&mean, &lower, 34)?;
    assert_eq!(values.len(), DIMENSION);
    for (index, (value, reference)) in values.iter().zip(&expected).enumerate() {
        assert_eq!(value, reference, "row {index}");
    }
    assert_eq!(rng, replay);
    Ok(())
}

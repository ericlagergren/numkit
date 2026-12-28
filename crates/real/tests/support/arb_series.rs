//! Compare coefficient balls, point images and signed tails with Arb hulls.
use numkit::{Context, Decimal};
use numkit_real::{Bounds, TruncatedPolynomial};

pub(super) fn check(
    models: &[(&str, &TruncatedPolynomial)],
    fixture: &str,
    order: usize,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut checked = 0;
    for row in fixture.lines().filter(|r| !r.starts_with('#')) {
        let mut cols = row.split_whitespace();
        let name = cols.next().ok_or("name")?;
        let (_, model) = models
            .iter()
            .find(|m| m.0 == name)
            .ok_or("unknown function")?;
        let tag = cols.next().ok_or("tag")?;
        let i = cols.next().ok_or("index")?;
        let lo = cols.next().ok_or("lower")?.parse()?;
        let hi = cols.next().ok_or("upper")?.parse()?;
        let reference = Bounds::new(lo, hi)?;
        let actual = match tag {
            "coeff" => {
                let n = i.parse::<usize>()?;
                if n > order {
                    continue;
                }
                let c = model
                    .polynomial()
                    .coefficients()
                    .iter()
                    .nth_back(n)
                    .ok_or("missing coefficient")?;
                c.interval_with(&mut { Context::UNLIMITED })?
            }
            "value" => {
                let x = Bounds::singleton(Decimal::new(125 * i.parse::<i128>()?, 3))?;
                model.bounds_on(&x, 32, 0)?
            }
            n if n.parse::<usize>()? == order => model.tail().clone(),
            _ => continue,
        };
        assert!(
            actual.encloses(reference),
            "{name} {tag} {i} at order {order}"
        );
        checked += 1;
    }
    // n + 1 coefficients, 4 point values and 4 signed tails per function.
    assert_eq!(checked, models.len() * (order + 9));
    Ok(())
}

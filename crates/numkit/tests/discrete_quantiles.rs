//! Adjacent jumps at independent reference counts for both discrete laws.
#![cfg(feature = "stats")]

use numkit::{Context, Decimal, Status, discrete::Binomial};

#[test]
fn adjacent_jumps() -> Result<(), Box<dyn std::error::Error>> {
    let mut count = 0;
    let mut cx = Context::new(5)?;
    for row in include_str!("discrete_quantiles.txt").lines() {
        let mut fields = row.split_whitespace();
        let law = fields.next().unwrap();
        let n = fields.next().unwrap().parse()?;
        let parameter: Decimal = fields.next().unwrap().parse()?;
        let tail = fields.next().unwrap();
        let q: Decimal = fields.next().unwrap().parse()?;
        let k: u32 = fields.next().unwrap().parse()?;
        assert_eq!(fields.next(), None);
        match (law, tail) {
            ("binomial", "cdf" | "sf") => {
                let b = Binomial::new(n, parameter.to_rational()?)?;
                let q = q.to_rational()?;
                let i = i64::from(k);
                if tail == "cdf" {
                    assert_eq!(b.quantile(&q)?, k, "{row}");
                    assert!(b.cdf(i - 1)? < q && q <= b.cdf(i)?, "{row}");
                } else {
                    assert_eq!(b.isf(&q)?, k, "{row}");
                    assert!(b.sf(i)? <= q && q < b.sf(i - 1)?, "{row}");
                }
            }
            ("poisson", "cdf") => {
                assert_eq!(cx.poisson_inv(&q, &parameter), Decimal::from(k), "{row}");
            }
            ("poisson", "sf") => {
                assert_eq!(cx.poisson_isf(&q, &parameter), Decimal::from(k), "{row}");
            }
            _ => panic!("unexpected vector {row}"),
        }
        assert_eq!(cx.status(), Status::EMPTY, "{row}");
        count += 1;
    }
    assert_eq!(count, 54);
    Ok(())
}

//! Continuous probabilities and inverse thresholds from exact rational laws.
#![cfg(feature = "special")]

use numkit::{Context, Decimal as D};

#[test]
fn independent_tail_brackets() -> Result<(), Box<dyn std::error::Error>> {
    let mut cx = Context::new(24)?;
    let mut reference = cx;
    let mut counts = [0; 4];
    for (i, line) in include_str!("continuous_tails.txt").lines().enumerate() {
        let mut fields = line.split_ascii_whitespace();
        let law = fields.next().ok_or("missing law")?;
        let parsed = fields.map(str::parse::<D>).collect::<Result<Vec<_>, _>>()?;
        let [a, b, x, p, q, density] = parsed.as_slice() else {
            return Err("invalid fixture row".into());
        };
        let [cdf, sf, pdf] = match law {
            "beta" => [
                cx.beta_cdf(x, a, b),
                cx.beta_sf(x, a, b),
                cx.beta_pdf(x, a, b),
            ],
            "f" => [cx.f_cdf(x, a, b), cx.f_sf(x, a, b), cx.f_pdf(x, a, b)],
            "t" => [
                cx.student_t_cdf(x, a),
                cx.student_t_sf(x, a),
                cx.student_t_pdf(x, a),
            ],
            _ => return Err("unknown distribution".into()),
        };
        for (actual, expected, name) in [(cdf, p, "cdf"), (sf, q, "sf"), (pdf, density, "pdf")] {
            assert_eq!(
                actual,
                reference.round(expected),
                "row {} {law} {name} {:?}",
                i + 1,
                cx.status()
            );
        }
        counts[0] += 1;
        // The generator proves that the inverse of each recorded
        // interior probability rounds to x at this precision. If
        // one probability rounded to one in the file, exercise only
        // the opposite inverse. Forming a complement would lose it.
        for (j, prob) in [p, q].into_iter().enumerate() {
            if prob == &D::ONE {
                counts[3] += 1;
                continue;
            }
            let actual = match (law, j) {
                ("beta", 0) => cx.beta_inv(prob, a, b),
                ("beta", _) => cx.beta_isf(prob, a, b),
                ("f", 0) => cx.f_inv(prob, a, b),
                ("f", _) => cx.f_isf(prob, a, b),
                ("t", 0) => cx.student_t_inv(prob, a),
                ("t", _) => cx.student_t_isf(prob, a),
                _ => return Err("unknown distribution".into()),
            };
            assert_eq!(
                actual,
                reference.round(x),
                "row {} {law} inverse {j} {:?}",
                i + 1,
                cx.status()
            );
            counts[j + 1] += 1;
        }
        cx.clear_status();
    }
    assert_eq!(counts, [45, 41, 41, 8]);
    Ok(())
}

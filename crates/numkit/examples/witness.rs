//! Emit independently checkable rounding witnesses for two fixtures from
//! issue #435: `100 × exp(1/20)` and the exact radical tie
//! `sqrt(2) × sqrt(2) × 249/400`.
//!
//! The printed decisions are identical whether or not witnesses are
//! emitted. Set `NUMKIT_WITNESS=1` to print versioned records between
//! `witness-begin` and `witness-end` markers. The standalone checker
//! `tools/witness_check.py` verifies those records with integer
//! arithmetic only, without linking numkit or calling any rounding
//! helper. See `docs/real/WITNESS.md` for the format, commands and
//! trust assumptions.
use numkit::{
    Context, Decimal, Fixed64, Rational, Rounding,
    real::{DecimalReal as Real, RealError},
};

/// Taylor order kept in the balance witness. The tail after this order
/// is far below half of the last kept digit at scale 2.
const ORDER: u32 = 6;

fn term(k: u32) -> Result<Rational, RealError> {
    let mut t = Rational::from_integer(100);
    for i in 1..=k {
        t *= Rational::new(1, u128::from(20 * i))?;
    }
    Ok(t)
}

fn partial_sum(order: u32) -> Result<Rational, RealError> {
    let mut sum = Rational::from_integer(0);
    for k in 0..=order {
        sum += term(k)?;
    }
    Ok(sum)
}

/// Bound the omitted tail of the exponential series by a geometric
/// series: consecutive terms shrink by at least the factor
/// `1/(20*(order+2))`, so the tail is at most the first omitted term
/// times `20*(order+2)/(20*(order+2)-1)`.
fn tail_bound(order: u32) -> Result<Rational, RealError> {
    let first = term(order + 1)?;
    let step = 20 * (order + 2);
    let factor = Rational::new(i128::from(step), u128::from(step - 1))?;
    Ok(first * factor)
}

fn fraction(x: &Rational) -> String {
    format!("{}/{}", x.numerator(), x.denominator())
}

fn record(fields: &[(&str, String)]) {
    let mut text = String::new();
    for (key, value) in fields {
        text.push_str(key);
        text.push(' ');
        text.push_str(value);
        text.push('\n');
    }
    println!("{text}");
}

fn main() -> Result<(), RealError> {
    let rate = Real::from(Rational::new(1, 20)?);
    let balance = Real::from(100) * rate.exp();
    let coarse = Context::new(3).map_err(|_| RealError::Limit)?;
    let fine = Context::new(128).map_err(|_| RealError::Limit)?;
    let mut evaluation = balance.evaluator();
    evaluation.refine_with(&coarse)?;
    assert!(
        evaluation
            .try_round_to::<Fixed64<2>>(Rounding::HalfEven)?
            .is_none()
    );
    let coarse_bounds = evaluation.bounds().ok_or(RealError::Unresolved)?;
    assert_eq!(
        coarse_bounds.as_bounds(),
        (&Decimal::from(104), &Decimal::from(107))
    );
    evaluation.refine_with(&fine)?;
    let answer = evaluation
        .try_round_to::<Fixed64<2>>(Rounding::HalfEven)?
        .ok_or(RealError::Unresolved)?;
    assert_eq!(answer.raw(), 10_513);
    println!("decision: 100*exp(1/20) rounds to {answer}");
    println!("decision: 100*exp(1/20) undecided at 3 working digits");

    let side = Real::from(2).sqrt();
    let radical = side.clone() * side * Real::from(Rational::new(249, 400)?);
    let mut evaluation = radical.evaluator();
    evaluation.refine_with(&fine)?;
    let mut radical_witnesses = [("", 0); 2];
    for (index, (mode, name)) in [
        (Rounding::HalfEven, "half-even"),
        (Rounding::HalfUp, "half-up"),
    ]
    .into_iter()
    .enumerate()
    {
        let certified = evaluation
            .try_round_to::<Fixed64<2>>(mode)?
            .ok_or(RealError::Unresolved)?;
        println!("decision: sqrt(2)*sqrt(2)*249/400 rounds to {certified} {name}");
        radical_witnesses[index] = (name, certified.raw());
    }
    assert_eq!(radical_witnesses[0], ("half-even", 124));
    assert_eq!(radical_witnesses[1], ("half-up", 125));

    if std::env::var("NUMKIT_WITNESS").is_ok_and(|value| !value.is_empty() && value != "0") {
        let sum = partial_sum(ORDER)?;
        let tail = tail_bound(ORDER)?;
        let lower = sum.clone() - tail.clone();
        let upper = sum.clone() + tail.clone();
        assert!(lower > Rational::new(105_125, 1_000)?);
        assert!(upper < Rational::new(105_135, 1_000)?);
        assert!(lower > Rational::from_integer(104) && upper < Rational::from_integer(107));

        println!("witness-begin");
        record(&[
            ("version", "1".to_string()),
            ("expression", "100*exp(1/20)".to_string()),
            ("kind", "series".to_string()),
            ("scale", "2".to_string()),
            ("mode", "half-even".to_string()),
            ("status", "decided".to_string()),
            ("result", format!("{}", answer.raw())),
            ("taylor-order", format!("{ORDER}")),
            ("partial-sum", fraction(&sum)),
            ("tail", fraction(&tail)),
            ("lower", fraction(&lower)),
            ("upper", fraction(&upper)),
        ]);
        record(&[
            ("version", "1".to_string()),
            ("expression", "100*exp(1/20)".to_string()),
            ("kind", "series".to_string()),
            ("scale", "2".to_string()),
            ("mode", "half-even".to_string()),
            ("status", "undecided".to_string()),
            ("lower", "104/1".to_string()),
            ("upper", "107/1".to_string()),
        ]);
        for (name, result) in radical_witnesses {
            record(&[
                ("version", "1".to_string()),
                ("expression", "sqrt(2)*sqrt(2)*249/400".to_string()),
                ("kind", "radical".to_string()),
                ("scale", "2".to_string()),
                ("mode", name.to_string()),
                ("status", "decided".to_string()),
                ("result", format!("{result}")),
                ("value", "249/200".to_string()),
            ]);
        }
        println!("witness-end");
    }
    Ok(())
}

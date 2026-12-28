//! Reproduce the first rounding certificate from issue #435.
use numkit::{Fixed64, Rational, Rounding};
use numkit_real::{DecimalReal as Real, Limits, RealError, Stop};

fn main() -> Result<(), RealError> {
    let rate = Real::from(Rational::new(1, 20)?);
    let balance = Real::from(100) * rate.exp();
    for limit in [3, 128] {
        let decision =
            balance.decide_round_to::<Fixed64<2>>(Rounding::HalfEven, Limits::new(limit));
        let report = &decision.evaluation;
        print!(
            "working digits {}, passes {}  ",
            report.precision, report.passes
        );
        if let Some(bounds) = &report.bounds {
            print!("{bounds}  ");
        }
        match report.stop {
            Stop::Satisfied => println!("rounds to {}", decision.result()?.value),
            Stop::Precision | Stop::Work => println!("undecided ({:?})", report.stop),
            _ => return decision.result().map(|_| ()),
        }
    }
    Ok(())
}

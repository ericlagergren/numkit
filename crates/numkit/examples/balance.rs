//! Reproduce the first rounding certificate from issue #435.
use numkit::{
    Fixed64, Rational, Rounding,
    real::{DecimalReal as Real, RealError},
};

fn main() -> Result<(), RealError> {
    let rate = Real::from(Rational::new(1, 20)?);
    let balance = Real::from(100) * rate.exp();
    let mut eval = balance.evaluator();
    for p in [3, 128] {
        let cx = numkit::Context::new(p).map_err(|_| RealError::Limit)?;
        eval.refine_with(&cx)?;
        println!("{:?}", eval.progress());
        if let Some(bounds) = eval.bounds() {
            println!("{bounds}");
        }
        match eval.try_round_to::<Fixed64<2>>(Rounding::HalfEven)? {
            Some(value) => println!("rounds to {value}"),
            None => println!("undecided"),
        }
    }
    Ok(())
}

//! Caller-controlled reduction, work accounting and independent Arb bounds.
use numkit::{
    Decimal as D, MAX_EXPONENT,
    real::{Bounds, DecimalReal as Real},
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

const fn tolerance() -> super::Goal {
    super::Goal::relative(D::new(1, 35))
}

#[test]
fn outward_arb_references() -> Test {
    let mut rows = 0;
    for line in include_str!("reductions.txt")
        .lines()
        .filter(|s| !s.starts_with('#'))
    {
        let mut fields = line.split_whitespace();
        let name = fields.next().ok_or("operation")?;
        let mut decimal = || -> Test<D> { Ok(fields.next().ok_or("missing value")?.parse()?) };
        let x = decimal()?;
        let reference = Bounds::new(decimal()?, decimal()?)?;
        assert!(fields.next().is_none());
        let input = Real::try_from(x.clone())?;
        let expr = match name {
            "exp" => input.exp(),
            "sinh" => input.sinh(),
            "cosh" => input.cosh(),
            "sin" => input.sin(),
            "cos" => input.cos(),
            "tan" => input.tan(),
            "ln" => input.ln(),
            _ => return Err("unknown operation".into()),
        };
        let mut e = expr.evaluator();
        let mut cx = numkit::Context::new(128)?;
        e.refine_with(&cx)?;
        let required = if name == "ln" {
            if x.adjusted() == MAX_EXPONENT { 63 } else { 62 }
        } else {
            match x.adjusted() {
                9 => 33,
                18 => 61,
                40 => 134,
                _ => return Err("unexpected argument".into()),
            }
        };
        assert!(e.progress().reductions <= required);
        let b = e.bounds().ok_or("no bounds")?;
        assert!(tolerance().satisfied(b, &mut cx)?);
        assert!(b.encloses(reference), "{line}");
        rows += 1;
    }
    assert_eq!(rows, 22);
    Ok(())
}

#[test]
fn retries_and_sharing() -> Test {
    let x = Real::from(4).exp();
    let mut e = (&x + &x + Real::from(2).ln()).evaluator();
    for i in 1..=3 {
        e.step()?;
        assert_eq!(e.progress().reductions, i * 4);
        assert!(e.progress().cache_hits >= i);
    }
    let mut stalled = Real::from(2).ln().evaluator();
    stalled.refine_with(&numkit::Context::new(1)?)?;
    assert_eq!(stalled.progress().reductions, 2);
    assert!(stalled.bounds().is_none());
    stalled.step()?;
    assert!(stalled.bounds().is_some());
    Ok(())
}

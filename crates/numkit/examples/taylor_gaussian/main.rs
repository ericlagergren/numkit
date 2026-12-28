//! Compare global and local Taylor model bounds on a Gaussian integral.

mod panels;

use numkit::Context;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let bounds = panels::integrate()?;
    let mut cx = Context::new(panels::PRECISION)?;
    for (label, value) in [
        ("One global model", bounds.global),
        ("Global model on eight panels", bounds.restricted),
        ("Eight local models", bounds.local),
        ("Local models in reverse", bounds.reverse),
    ] {
        let width = value.width_with(&mut cx)?;
        println!("{label:<30} {value} (width {width})");
    }
    Ok(())
}

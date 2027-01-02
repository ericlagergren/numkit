//! Three ways to integrate exp(−x²) over [0, 1] with a fixed model order.

use numkit::{
    Context, Decimal,
    real::{Bounds, RealError, RealSet, TaylorModel},
};

pub(crate) const PRECISION: usize = 32;
const ORDER: usize = 16;

pub(crate) struct Enclosures {
    pub(crate) global: Bounds,
    pub(crate) restricted: Bounds,
    pub(crate) local: Bounds,
    pub(crate) reverse: Bounds,
}

fn gaussian(domain: &Bounds) -> Result<TaylorModel, RealError> {
    let x = RealSet::from(domain.clone())
        .taylor(ORDER, PRECISION)?
        .ok_or(RealError::Domain)?;
    let square = x.mul(&x)?;
    x.constant(Decimal::ZERO)?.sub(&square)?.exp()
}

pub(crate) fn integrate() -> Result<Enclosures, RealError> {
    let mut cx = Context::new(PRECISION).map_err(|_| RealError::Limit)?;
    let unit = Bounds::new(Decimal::ZERO, Decimal::ONE)?;
    let model = gaussian(&unit)?;
    let global = model.integral()?;
    let mut restricted = Bounds::singleton(Decimal::ZERO)?;
    let mut local = restricted.clone();
    let mut reverse = restricted.clone();

    for j in 0..8 {
        // The 1/8 grid is exact in decimal, including both endpoints.
        let a = Decimal::new(125 * j, 3);
        let b = Decimal::new(125 * (j + 1), 3);
        let panel = Bounds::new(a.clone(), b.clone())?;

        // A narrower integration interval retains the global remainder.
        restricted = restricted.add_with(&model.integral_on(&panel)?, &mut cx)?;

        // Rebuild the expression with a fresh center and a new remainder.
        let fresh = gaussian(&panel)?;
        local = local.add_with(&fresh.integral_on(&panel)?, &mut cx)?;
        reverse = reverse.add_with(&fresh.integral_between(&b, &a)?, &mut cx)?;
    }
    Ok(Enclosures {
        global,
        restricted,
        local,
        reverse,
    })
}

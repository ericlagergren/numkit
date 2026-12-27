//! Recover an option's volatility from a price whose time value is tiny.
use numkit::{BrentStop, Context, Decimal, dec};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

/// A European option with no interest or dividends.
struct Contract {
    spot: Decimal,
    strike: Decimal,
    years: Decimal,
}

struct Quote {
    call: Decimal,
    put: Decimal,
    /// Change in either price per unit of volatility.
    vega: Decimal,
}

impl Contract {
    /// Black–Scholes prices at the precision of the context.
    fn price(&self, volatility: &Decimal, cx: &mut Context) -> Quote {
        let root = cx.sqrt(&self.years);
        let deviation = cx.mul(volatility, &root);
        let moneyness = cx.div(&self.spot, &self.strike);
        let log = cx.ln(&moneyness);
        let distance = cx.div(&log, &deviation);
        let half = cx.div(&deviation, &dec!(2));
        let d1 = cx.add(&distance, &half);
        let d2 = cx.sub(&distance, &half);

        // The call is S Φ(d₁) − K Φ(d₂). Both probabilities are close to one.
        let spot = cx.normal_cdf(&d1);
        let spot = cx.mul(&self.spot, &spot);
        let strike = cx.normal_cdf(&d2);
        let strike = cx.mul(&self.strike, &strike);
        let call = cx.sub(&spot, &strike);

        // The put is K P(Z > d₂) − S P(Z > d₁), using both tails directly.
        let strike = cx.normal_sf(&d2);
        let strike = cx.mul(&self.strike, &strike);
        let spot = cx.normal_sf(&d1);
        let spot = cx.mul(&self.spot, &spot);
        let put = cx.sub(&strike, &spot);

        let density = cx.normal_pdf(&d1);
        let vega = cx.mul(&self.spot, &density);
        let vega = cx.mul(&vega, &root);
        Quote { call, put, vega }
    }

    /// Search between 1% and 200% for the volatility behind a price.
    fn implied(
        &self,
        target: &Decimal,
        digits: usize,
        side: impl Fn(Quote) -> Decimal,
    ) -> Result<Decimal> {
        let (lower, upper) = (dec!(0.01), dec!(2));
        let root = Decimal::brent(lower, upper, digits, &dec!(1e-12), 200, |cx, x| {
            let price = side(self.price(x, cx));
            Ok(cx.sub(&price, target))
        })?;
        if root.stop == BrentStop::Limit {
            return Err("no convergence".into());
        }
        Ok(root.estimate)
    }

    /// Price at a precision, then recover the volatility from each side.
    fn round_trip(&self, volatility: &Decimal, digits: usize) -> Result<Row> {
        let mut cx = Context::new(digits)?;
        let quote = self.price(volatility, &mut cx);
        let intrinsic = cx.sub(&self.spot, &self.strike);
        let time_value = cx.sub(&quote.call, &intrinsic);
        // At the intrinsic value every small volatility fits equally well.
        let from_call = if time_value.is_zero() {
            None
        } else {
            Some(self.implied(&quote.call, digits, |q| q.call)?)
        };
        Ok(Row {
            from_call,
            from_put: self.implied(&quote.put, digits, |q| q.put)?,
            time_value,
            quote,
        })
    }
}

struct Row {
    quote: Quote,
    /// Call price above the intrinsic value. By parity it equals the put.
    time_value: Decimal,
    from_call: Option<Decimal>,
    from_put: Decimal,
}

/// About a week from expiry and far in the money.
const fn option() -> Contract {
    Contract {
        spot: dec!(100),
        strike: dec!(70),
        years: dec!(0.02),
    }
}

fn main() -> Result<()> {
    let mut out = Context::new(8)?;
    println!("digits\ttime_value\tput\tvega\tfrom_call\tfrom_put");
    for digits in [16, 34, 60] {
        let row = option().round_trip(&dec!(0.25), digits)?;
        let mut show = |x: &Decimal| out.round(x).to_string();
        let from_call = row.from_call.as_ref().map_or("lost".into(), &mut show);
        let [time_value, put, vega, from_put] = [
            &row.time_value,
            &row.quote.put,
            &row.quote.vega,
            &row.from_put,
        ]
        .map(show);
        println!("{digits}\t{time_value}\t{put}\t{vega}\t{from_call}\t{from_put}");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use numkit::Conversion;

    use super::{Context, Decimal, Result, dec, option};

    fn close(x: &Decimal, y: &Decimal, tolerance: &Decimal) -> bool {
        (x - y).abs() <= *tolerance
    }

    #[test]
    fn matches_independent_prices() -> Result<()> {
        // References from mpmath at 60 digits.
        let mut cx = Context::new(16)?;
        let quote = option().price(&dec!(0.25), &mut cx);
        // Half a unit in the last digit of d₁ and d₂ moves the put by up to
        // 2.7e-35, since each term is about 290 times the difference.
        assert!(close(
            &quote.put,
            &dec!(8.9529361426226895e-25),
            &dec!(3e-35)
        ));
        assert!(close(
            &quote.vega,
            &dec!(3.7501364293848358e-22),
            &dec!(1e-33)
        ));
        Ok(())
    }

    #[test]
    fn the_call_needs_far_more_digits_than_the_put() -> Result<()> {
        let volatility = dec!(0.25);
        for (digits, tolerance) in [(16, None), (34, Some(dec!(1e-8))), (60, Some(dec!(1e-11)))] {
            let row = option().round_trip(&volatility, digits)?;
            assert!(close(&row.from_put, &volatility, &dec!(1e-11)), "{digits}");
            match (&row.from_call, tolerance) {
                (None, None) => {}
                (Some(x), Some(t)) => assert!(close(x, &volatility, &t), "{digits}: {x}"),
                _ => panic!("{digits}"),
            }
        }
        // Even the nearest f64 to the exact call price is the intrinsic value.
        let quote = option().price(&volatility, &mut Context::new(60)?);
        assert_eq!(quote.call.to_f64(), Conversion::Inexact(30.0));
        Ok(())
    }
}

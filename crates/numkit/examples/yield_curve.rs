//! Build a discount curve from par bonds and price a bond between coupons.
use numkit::{
    BrentStop, CivilDate, Context, ConversionError, DayCount, Decimal, PchipTable, Rational,
    RootStop, dec,
};

type Checked<T> = Result<T, ConversionError>;
type Report<T> = Result<T, Box<dyn std::error::Error>>;

/// Years to maturity and the annual coupon in percent that prices at par.
const QUOTES: [(i32, Decimal); 6] = [
    (1, dec!(3.60)),
    (2, dec!(3.45)),
    (3, dec!(3.50)),
    (5, dec!(3.70)),
    (7, dec!(3.90)),
    (10, dec!(4.15)),
];
const PAR: Decimal = dec!(100);

struct Bond {
    /// Annual coupon in percent, paid in halves.
    coupon: Decimal,
    /// Coupons also fall on this day of the month, at most the 28th.
    maturity: CivilDate,
}

struct Schedule {
    /// Start and end of the coupon period containing settlement.
    period: [CivilDate; 2],
    /// Payments after settlement in date order.
    payments: Vec<(CivilDate, Decimal)>,
}

impl Bond {
    /// Step back from maturity to the last coupon paid by settlement.
    fn schedule(&self, settlement: CivilDate) -> Checked<Schedule> {
        let half = &self.coupon * &dec!(0.5);
        let mut payments = vec![(self.maturity, &half + &PAR)];
        let mut end = self.maturity;
        loop {
            let months = end.year() * 12 + end.month() as i32 - 1 - 6;
            let (year, month) = (months.div_euclid(12), months.rem_euclid(12) as u32 + 1);
            let start = CivilDate::new(year, month, end.day())?;
            if start.days() <= settlement.days() {
                payments.reverse();
                let period = [start, end];
                return Ok(Schedule { period, payments });
            }
            payments.push((start, half.clone()));
            end = start;
        }
    }

    /// Interest earned since the last coupon, by actual days in the period.
    fn accrued(&self, settlement: CivilDate) -> Checked<Rational> {
        let [start, end] = self.schedule(settlement)?.period;
        let basis = DayCount::ActualActualIcma {
            start,
            end,
            frequency: 2,
        };
        let elapsed = basis.year_fraction(start, settlement)?;
        Ok(self.coupon.to_rational()? * Rational::from(elapsed))
    }
}

/// Discount factors by exact time in years. PCHIP interpolation keeps them
/// decreasing between the knots, so no forward rate turns negative.
struct Curve {
    settlement: CivilDate,
    knots: Vec<(Rational, Rational)>,
}

impl Curve {
    /// Solve for the factors at which every quoted bond prices at par.
    fn from_par_bonds(settlement: CivilDate) -> Report<Self> {
        let mut curve = Self {
            settlement,
            knots: vec![(Rational::ZERO, Rational::ONE)],
        };
        let par = PAR.to_rational()?;
        let mut bonds = Vec::new();

        // Start with one knot at a time, from the shortest bond.
        for (years, coupon) in QUOTES {
            let (year, month, day) = (settlement.year(), settlement.month(), settlement.day());
            let maturity = CivilDate::new(year + years, month, day)?;
            let bond = Bond { coupon, maturity };
            let time = Rational::from_integer(years.into());
            curve.knots.push((time, Rational::ONE));
            let last = curve.knots.len() - 1;
            let root = Decimal::brent(dec!(0.2), dec!(1), 34, &dec!(1e-6), 100, |cx, factor| {
                curve.knots[last].1 = factor.to_rational()?;
                Ok((curve.value(&bond)? - &par).to_decimal(cx))
            })?;
            if root.stop == BrentStop::Limit {
                return Err("the discount factor did not converge".into());
            }
            curve.knots[last].1 = root.estimate.to_rational()?;
            bonds.push(bond);
        }

        // Each new knot also changes the slope at the one before it, which
        // moves the price of shorter bonds. Correct all knots in turn until
        // every price is within 10⁻²⁰ of par. A unit change in the last
        // factor is worth about 100, so errors shrink on every sweep.
        let tolerance = Rational::new(1, 10u128.pow(20))?;
        let mut cx = Context::new(34)?;
        for _ in 0..100 {
            let mut settled = true;
            for (k, bond) in bonds.iter().enumerate() {
                let error = curve.value(bond)? - &par;
                settled &= -&tolerance < error && error < tolerance;
                let factor = &mut curve.knots[k + 1].1;
                *factor = (&*factor - error / &par)
                    .to_decimal(&mut cx)
                    .to_rational()?;
            }
            if settled {
                return Ok(curve);
            }
        }
        Err("the curve did not converge".into())
    }

    /// Exact value of a bond's remaining payments, including accrued interest.
    fn value(&self, bond: &Bond) -> Checked<Rational> {
        let factors = PchipTable::new(&self.knots)?;
        let mut sum = Rational::ZERO;
        for (date, amount) in bond.schedule(self.settlement)?.payments {
            // 30/360 puts the par bonds' payments exactly on half years.
            let years = DayCount::Thirty360.year_fraction(self.settlement, date)?;
            sum += amount.to_rational()? * factors.at(&years.into())?;
        }
        Ok(sum)
    }

    /// Effective annual yield that discounts the payments to a price.
    fn bond_yield(&self, bond: &Bond, price: Decimal) -> Report<Decimal> {
        let mut flows = vec![(self.settlement, -price)];
        flows.extend(bond.schedule(self.settlement)?.payments);
        let basis = DayCount::Actual365Fixed;
        let root = Decimal::xirr(&flows, basis, dec!(0), dec!(0.5), 60)?;
        if root.stop == RootStop::UncertainSign {
            return Err("the yield could not be bracketed".into());
        }
        Ok(root.lower)
    }
}

fn main() -> Report<()> {
    let settlement = CivilDate::new(2026, 1, 15)?;
    let curve = Curve::from_par_bonds(settlement)?;
    let mut cx = Context::new(20)?;
    println!("years\tdiscount\tzero_percent");
    for (years, factor) in &curve.knots[1..] {
        // The zero rate solves factor · (1 + rate)^years = 1.
        let exponent = (-Rational::ONE / years).to_decimal(&mut cx);
        let factor = factor.to_decimal(&mut cx);
        let growth = cx.pow(&factor, &exponent);
        let rate = cx.sub(&growth, &dec!(1));
        let rate = cx.mul(&rate, &dec!(100));
        let years = years.to_decimal(&mut cx);
        println!(
            "{years}\t{}\t{}",
            cx.quantize(&factor, 8),
            cx.quantize(&rate, 4)
        );
    }

    // An older bond, 61 days into a 181-day coupon period.
    let bond = Bond {
        coupon: dec!(4.25),
        maturity: CivilDate::new(2033, 5, 15)?,
    };
    let full = curve.value(&bond)?;
    let accrued = bond.accrued(settlement)?;
    let clean = (&full - &accrued).to_decimal(&mut cx);
    let [full, accrued] = [full, accrued].map(|x| x.to_decimal(&mut cx));
    let rate = curve.bond_yield(&bond, full.clone())?;
    let percent = cx.mul(&rate, &dec!(100));
    println!("\nclean\taccrued\tfull\tyield_percent");
    let [clean, accrued, full] = [clean, accrued, full].map(|x| cx.quantize(&x, 6));
    println!("{clean}\t{accrued}\t{full}\t{}", cx.quantize(&percent, 4));
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{Bond, CivilDate, Curve, Decimal, PAR, PchipTable, QUOTES, Rational, Report, dec};

    fn settlement() -> Report<CivilDate> {
        Ok(CivilDate::new(2026, 1, 15)?)
    }

    fn close(x: &Decimal, y: &Decimal, tolerance: &Decimal) -> bool {
        (x - y).abs() <= *tolerance
    }

    #[test]
    fn par_bonds_reprice_at_par() -> Report<()> {
        let curve = Curve::from_par_bonds(settlement()?)?;
        for (years, coupon) in QUOTES {
            let maturity = CivilDate::new(2026 + years, 1, 15)?;
            let bond = Bond { coupon, maturity };
            let error = curve.value(&bond)? - PAR.to_rational()?;
            assert!(error < Rational::new(1, 10u128.pow(19))?);
            assert!(error > Rational::new(-1, 10u128.pow(19))?);
            assert_eq!(bond.accrued(settlement()?)?, Rational::ZERO);
        }
        Ok(())
    }

    #[test]
    fn matches_an_independent_curve() -> Report<()> {
        // References from solving all six equations in mpmath at 40 digits.
        let curve = Curve::from_par_bonds(settlement()?)?;
        let mut cx = numkit::Context::new(30)?;
        for ((_, factor), expected) in curve.knots[1..].iter().zip([
            dec!(0.9649555181159653781426),
            dec!(0.9339297528017167246962),
            dec!(0.9011416908142307922338),
            dec!(0.8319906773053124237218),
            dec!(0.7614543679774648001317),
            dec!(0.6588498966690526146275),
        ]) {
            assert!(close(&factor.to_decimal(&mut cx), &expected, &dec!(1e-18)));
        }
        let bond = Bond {
            coupon: dec!(4.25),
            maturity: CivilDate::new(2033, 5, 15)?,
        };
        assert_eq!(bond.accrued(settlement()?)?, Rational::new(1037, 1448)?);
        let full = curve.value(&bond)?.to_decimal(&mut cx);
        assert!(close(&full, &dec!(102.7461084127025501069), &dec!(1e-16)));
        let rate = curve.bond_yield(&bond, full)?;
        assert!(close(&rate, &dec!(0.039649314273224478699), &dec!(1e-15)));
        Ok(())
    }

    #[test]
    fn discount_factors_never_rise() -> Report<()> {
        let curve = Curve::from_par_bonds(settlement()?)?;
        let factors = PchipTable::new(&curve.knots)?;
        for month in 0..=120 {
            let (_, slope) = factors.at_with_derivative(&Rational::new(month, 12)?)?;
            assert!(slope < Rational::ZERO, "month {month}");
        }
        Ok(())
    }
}

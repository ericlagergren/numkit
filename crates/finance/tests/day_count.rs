//! Civil dates and year fractions against Python datetime and fractions.

use numkit::{ConversionError, Rational64};
use numkit_finance::{CivilDate, DayCount};

type Test = Result<(), Box<dyn std::error::Error>>;

fn date(text: &str) -> Result<CivilDate, Box<dyn std::error::Error>> {
    let (year, rest) = text.split_once('-').ok_or("missing month")?;
    let (month, day) = rest.split_once('-').ok_or("missing day")?;
    Ok(CivilDate::new(year.parse()?, month.parse()?, day.parse()?)?)
}

#[test]
fn references() -> Test {
    let mut count = 0;
    for line in include_str!("day_counts.txt")
        .lines()
        .filter(|x| !x.starts_with('#'))
    {
        let mut fields = line.split(' ');
        let start = date(fields.next().unwrap())?;
        let end = date(fields.next().unwrap())?;
        for rule in [
            DayCount::Actual360,
            DayCount::Actual365Fixed,
            DayCount::ActualActualIsda,
            DayCount::Thirty360,
            DayCount::Thirty360Us,
            DayCount::Thirty360E,
            DayCount::Thirty360EIsda { termination: None },
            DayCount::Thirty360EIsda {
                termination: Some(start.max(end)),
            },
        ] {
            let (n, d) = {
                let field = fields.next().unwrap();
                field.split_once('/').unwrap_or((field, "1"))
            };
            let expected = Rational64::new(n.parse()?, d.parse()?)?;
            assert_eq!(rule.year_fraction(start, end)?, expected, "{line} {rule:?}");
            assert_eq!(
                rule.year_fraction(end, start)?,
                Rational64::ZERO.checked_sub(expected)?,
                "{line} {rule:?}"
            );
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 522 * 8);
    Ok(())
}

#[test]
fn every_supported_day() -> Test {
    // Python: date.min.toordinal() - date(1970, 1, 1).toordinal() is
    // -719162 and the same difference for date.max is 2932896.
    assert_eq!(CivilDate::MIN.days(), -719_162);
    assert_eq!(CivilDate::MAX.days(), 2_932_896);
    assert_eq!(CivilDate::new(1970, 1, 1)?.days(), 0);
    let mut n = CivilDate::MIN.days();
    let mut last = None;
    for year in 1..=9999 {
        let leap = year % 4 == 0 && (year % 100 != 0 || year % 400 == 0);
        for (month, length) in (1..).zip([
            31,
            28 + u32::from(leap),
            31,
            30,
            31,
            30,
            31,
            31,
            30,
            31,
            30,
            31,
        ]) {
            for day in 1..=length {
                let d = CivilDate::new(year, month, day)?;
                assert_eq!((d.year(), d.month(), d.day()), (year, month, day));
                assert_eq!(d.days(), n);
                assert_eq!(CivilDate::from_days(n)?, d);
                assert!(last < Some(d));
                last = Some(d);
                n += 1;
            }
            assert!(CivilDate::new(year, month, length + 1).is_err());
        }
    }
    assert_eq!(last, Some(CivilDate::MAX));
    Ok(())
}

#[test]
fn invalid_dates() {
    for (year, month, day) in [
        (2023, 0, 1),
        (2023, 13, 1),
        (2023, 1, 0),
        (2023, 2, 29),
        (1900, 2, 29),
        (2100, 2, 29),
        (2024, 2, 30),
        (2024, u32::MAX, 1),
        (2024, 1, 257),
    ] {
        assert_eq!(
            CivilDate::new(year, month, day),
            Err(ConversionError::Invalid)
        );
    }
    for year in [i32::MIN, -1, 0, 10_000, 65_537, i32::MAX] {
        assert_eq!(CivilDate::new(year, 1, 1), Err(ConversionError::Range));
    }
    for n in [i32::MIN, -719_163, 2_932_897, i32::MAX] {
        assert_eq!(CivilDate::from_days(n), Err(ConversionError::Range));
    }
    assert_eq!(CivilDate::MIN.to_string(), "0001-01-01");
    assert_eq!(CivilDate::MAX.to_string(), "9999-12-31");
}

/// Compare regular and short coupons under the two actual/actual methods.
#[test]
fn actual_actual_coupons() -> Test {
    for (start, end, from, to, frequency, icma, isda) in [
        // A regular semiannual coupon.
        (
            "2003-11-01",
            "2004-05-01",
            "2003-11-01",
            "2004-05-01",
            2,
            Rational64::new(1, 2)?,
            Rational64::new(61, 365)?.checked_add(Rational64::new(121, 366)?)?,
        ),
        // A short first annual coupon.
        (
            "1999-02-01",
            "1999-07-01",
            "1998-07-01",
            "1999-07-01",
            1,
            Rational64::new(150, 365)?,
            Rational64::new(150, 365)?,
        ),
        // A short final semiannual coupon.
        (
            "2000-01-30",
            "2000-06-30",
            "2000-01-30",
            "2000-07-30",
            2,
            Rational64::new(152, 364)?,
            Rational64::new(152, 366)?,
        ),
    ] {
        let rule = DayCount::ActualActualIcma {
            start: date(from)?,
            end: date(to)?,
            frequency,
        };
        assert_eq!(rule.year_fraction(date(start)?, date(end)?)?, icma);
        assert_eq!(
            rule.year_fraction(date(end)?, date(start)?)?,
            Rational64::ZERO.checked_sub(icma)?
        );
        assert_eq!(
            DayCount::ActualActualIsda.year_fraction(date(start)?, date(end)?)?,
            isda
        );
    }
    Ok(())
}

#[test]
fn icma_needs_one_regular_period() -> Test {
    let (start, end) = (date("2024-01-15")?, date("2024-07-15")?);
    let rule = |start, end, frequency| DayCount::ActualActualIcma {
        start,
        end,
        frequency,
    };
    for bad in [
        rule(start, end, 0),
        rule(start, start, 2),
        rule(end, start, 2),
    ] {
        assert_eq!(
            bad.year_fraction(start, start),
            Err(ConversionError::Invalid)
        );
    }
    for (a, b) in [("2024-01-14", "2024-07-15"), ("2024-01-15", "2024-07-16")] {
        for (a, b) in [(a, b), (b, a)] {
            assert_eq!(
                rule(start, end, 2).year_fraction(date(a)?, date(b)?),
                Err(ConversionError::Range)
            );
        }
    }
    let widest = rule(CivilDate::MIN, CivilDate::MAX, u8::MAX);
    assert_eq!(
        widest.year_fraction(CivilDate::MIN, CivilDate::MAX)?,
        Rational64::new(1, 255)?
    );
    Ok(())
}

/// The variants part ways when a date falls at the end of February.
#[test]
fn february() -> Test {
    let (start, end) = (date("2023-02-28")?, date("2024-02-29")?);
    let maturity = DayCount::Thirty360EIsda {
        termination: Some(end),
    };
    for (rule, days) in [
        (DayCount::Thirty360, 361),
        (DayCount::Thirty360E, 361),
        (DayCount::Thirty360Us, 360),
        (DayCount::Thirty360EIsda { termination: None }, 360),
        (maturity, 359),
    ] {
        assert_eq!(rule.year_fraction(start, end)?, Rational64::new(days, 360)?);
        assert_eq!(rule.year_fraction(end, end)?, Rational64::ZERO);
    }
    Ok(())
}

#[test]
fn constant_evaluation() {
    const START: CivilDate = match CivilDate::new(2024, 2, 29) {
        Ok(x) => x,
        Err(_) => CivilDate::MIN,
    };
    const YEARS: Result<Rational64, ConversionError> =
        DayCount::Actual365Fixed.year_fraction(START, CivilDate::MAX);
    assert_eq!(START.days(), 19_782);
    assert_eq!(YEARS, Rational64::new(2_932_896 - 19_782, 365));
}

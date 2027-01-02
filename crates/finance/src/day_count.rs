//! Civil dates and day-count conventions with exact year fractions.
//! The rules and their sources are in docs/math/day-counts.md.

use core::fmt;

use numkit::{ConversionError, Rational64};

/// Days in 400 Gregorian years, after which the calendar repeats.
const ERA: i32 = 146_097;
/// Days from March 1 of year zero to January 1, 1970.
const EPOCH: i32 = 719_468;

/// A date in the proleptic Gregorian calendar, from 0001-01-01 through
/// 9999-12-31. It has no time of day or time zone. The Gregorian leap
/// year rule also applies to dates before its adoption.
///
/// ```
/// use numkit_finance::CivilDate;
/// let day = CivilDate::new(2024, 2, 29)?;
/// assert_eq!(CivilDate::from_days(day.days() + 1)?, CivilDate::new(2024, 3, 1)?);
/// assert!(CivilDate::new(2023, 2, 29).is_err());
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Copy, Clone, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
pub struct CivilDate {
    /// Year from 1 through 9999. The field order gives calendar order.
    year: u16,
    /// Month from 1 through 12.
    month: u8,
    /// Day within the month, starting at one.
    day: u8,
}

/// Every fourth year, except for centuries not divisible by 400.
const fn leap(year: i32) -> bool {
    year % 4 == 0 && (year % 100 != 0 || year % 400 == 0)
}

/// Length of a valid month.
const fn month_days(year: i32, month: u32) -> u32 {
    match month {
        2 if leap(year) => 29,
        2 => 28,
        4 | 6 | 9 | 11 => 30,
        _ => 31,
    }
}

impl CivilDate {
    /// The first supported date, 0001-01-01.
    pub const MIN: Self = Self::raw(1, 1, 1);
    /// The last supported date, 9999-12-31.
    pub const MAX: Self = Self::raw(9999, 12, 31);

    /// Store fields that are already known to be valid.
    const fn raw(year: i32, month: u32, day: u32) -> Self {
        Self {
            year: year as u16,
            month: month as u8,
            day: day as u8,
        }
    }

    /// Validate a year, month and day. Months and days start at one.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] for years outside 1 through 9999
    /// and [`ConversionError::Invalid`] for a month or day that does not exist.
    pub const fn new(year: i32, month: u32, day: u32) -> Result<Self, ConversionError> {
        if year < 1 || year > 9999 {
            return Err(ConversionError::Range);
        }
        if month < 1 || month > 12 || day < 1 || day > month_days(year, month) {
            return Err(ConversionError::Invalid);
        }
        Ok(Self::raw(year, month, day))
    }

    /// The date a number of days after 1970-01-01, or before it if negative.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] outside [`Self::MIN`] through
    /// [`Self::MAX`].
    pub const fn from_days(days: i32) -> Result<Self, ConversionError> {
        if days < Self::MIN.days() || days > Self::MAX.days() {
            return Err(ConversionError::Range);
        }
        // Count years from March so that a leap day comes last.
        let n = days + EPOCH;
        let (era, n) = (n / ERA, n % ERA);
        let year = (n - n / 1460 + n / 36_524 - n / 146_096) / 365;
        let n = n - (365 * year + year / 4 - year / 100);
        // Months from March repeat the lengths 31, 30, 31, 30, 31.
        let month = (5 * n + 2) / 153;
        let day = n - (153 * month + 2) / 5 + 1;
        let (month, carry) = if month < 10 {
            (month + 3, 0)
        } else {
            (month - 9, 1)
        };
        Ok(Self::raw(
            era * 400 + year + carry,
            month as u32,
            day as u32,
        ))
    }

    /// Signed number of days since 1970-01-01.
    pub const fn days(self) -> i32 {
        let (month, year) = if self.month > 2 {
            (self.month as i32 - 3, self.year as i32)
        } else {
            (self.month as i32 + 9, self.year as i32 - 1)
        };
        365 * year + year / 4 - year / 100 + year / 400 + (153 * month + 2) / 5 + self.day as i32
            - 1
            - EPOCH
    }

    /// Year, from 1 through 9999.
    pub const fn year(self) -> i32 {
        self.year as i32
    }

    /// Month, from 1 for January through 12 for December.
    pub const fn month(self) -> u32 {
        self.month as u32
    }

    /// Day of the month, starting at one.
    pub const fn day(self) -> u32 {
        self.day as u32
    }

    /// Whether this is February 28 in a common year or 29 in a leap year.
    const fn ends_february(self) -> bool {
        self.month == 2 && self.day() == month_days(self.year(), 2)
    }

    /// Calendar order in constant evaluation.
    const fn is_after(self, other: Self) -> bool {
        self.days() > other.days()
    }

    /// Days elapsed since January 1 of the same year.
    const fn elapsed(self) -> i32 {
        self.days() - Self::raw(self.year(), 1, 1).days()
    }
}

/// Writes the date as YYYY-MM-DD.
impl fmt::Display for CivilDate {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:04}-{:02}-{:02}", self.year, self.month, self.day)
    }
}

/// A rule for measuring the time between two dates in years.
///
/// Published names overlap and some tables use one name for different rules.
/// Compare the rule given here with the terms of the contract. Below, D₁
/// and D₂ are the days of the month of the earlier and later date. The
/// 30/360 rules adjust them, then divide
/// 360 (Y₂ − Y₁) + 30 (M₂ − M₁) + (D₂ − D₁) by 360.
///
/// ```
/// use numkit::Rational64;
/// use numkit_finance::{CivilDate, DayCount};
/// let start = CivilDate::new(2023, 11, 1)?;
/// let end = CivilDate::new(2024, 5, 1)?;
/// let years = |rule: DayCount| rule.year_fraction(start, end);
/// assert_eq!(years(DayCount::Actual365Fixed)?, Rational64::new(182, 365)?);
/// assert_eq!(years(DayCount::Thirty360)?, Rational64::new(1, 2)?);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Copy, Clone, Debug, Eq, PartialEq, Hash)]
pub enum DayCount {
    /// Elapsed days divided by 360.
    Actual360,
    /// Elapsed days divided by 365, including in leap years.
    Actual365Fixed,
    /// Days in leap years divided by 366 plus the other days divided by 365.
    /// Count the earlier date and exclude the later one.
    ActualActualIsda,
    /// Elapsed days divided by the length of one regular coupon period
    /// times the number of such periods per year. Both dates must lie in
    /// the closed period. For a long or irregular coupon, the caller
    /// chooses the notional periods and adds a fraction for each.
    ActualActualIcma {
        /// First date of the regular period.
        start: CivilDate,
        /// Last date of the regular period, after the first.
        end: CivilDate,
        /// Regular periods per year, such as 2 for semiannual coupons.
        frequency: u8,
    },
    /// 30/360 bond basis. Change D₁ = 31 to 30. Then change D₂ = 31 to 30
    /// if D₁ is 30. The end of February has no special treatment.
    Thirty360,
    /// 30/360 US with the end-of-month rule. If both dates are the last
    /// day of February, change D₂ to 30. If the earlier one is, change D₁
    /// to 30. Then apply [`Self::Thirty360`].
    Thirty360Us,
    /// 30E/360 or Eurobond basis. Change each 31 to 30. The end of February
    /// has no special treatment.
    Thirty360E,
    /// 30E/360 ISDA. Change each day that is 31 or the last day of February
    /// to 30. Leave D₂ alone if the later date is the termination date and
    /// falls in February.
    Thirty360EIsda {
        /// Maturity of the contract, or `None` to adjust every date.
        termination: Option<CivilDate>,
    },
}

/// Days between two dates on a 360-day calendar, given the adjusted
/// days of the month.
const fn thirty(a: CivilDate, b: CivilDate, first: u32, second: u32) -> i64 {
    360 * (b.year as i64 - a.year as i64)
        + 30 * (b.month as i64 - a.month as i64)
        + (second as i64 - first as i64)
}

/// The bond basis adjustments, after any change for February.
const fn bond(a: CivilDate, b: CivilDate, first: u32, second: u32) -> i64 {
    let first = if first == 31 { 30 } else { first };
    let second = if second == 31 && first == 30 {
        30
    } else {
        second
    };
    thirty(a, b, first, second)
}

/// Reduce days over a positive year length.
const fn ratio(days: i64, year: i64) -> Result<Rational64, ConversionError> {
    Rational64::new(days, year as u64)
}

impl DayCount {
    /// Exact time from one date to another in years. Equal dates give zero.
    /// If the second date is earlier, exchange the dates and negate.
    ///
    /// ```
    /// use numkit::Rational64;
    /// use numkit_finance::{CivilDate, DayCount};
    /// let start = CivilDate::new(2023, 2, 28)?;
    /// let end = CivilDate::new(2023, 8, 31)?;
    /// let us = DayCount::Thirty360Us;
    /// assert_eq!(us.year_fraction(start, end)?, Rational64::new(1, 2)?);
    /// assert_eq!(us.year_fraction(end, start)?, Rational64::new(-1, 2)?);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Only [`Self::ActualActualIcma`] can fail. A zero frequency or a period
    /// that does not end after it starts returns [`ConversionError::Invalid`].
    /// A date outside the period returns [`ConversionError::Range`].
    pub const fn year_fraction(
        self,
        start: CivilDate,
        end: CivilDate,
    ) -> Result<Rational64, ConversionError> {
        if start.is_after(end) {
            return match self.forward(end, start) {
                Ok(x) => Rational64::ZERO.checked_sub(x),
                Err(e) => Err(e),
            };
        }
        self.forward(start, end)
    }

    /// Apply the rule to dates in order.
    const fn forward(self, a: CivilDate, b: CivilDate) -> Result<Rational64, ConversionError> {
        let days = (b.days() - a.days()) as i64;
        let days = match self {
            Self::Actual360 => days,
            Self::Actual365Fixed => return ratio(days, 365),
            Self::ActualActualIsda => return actual_isda(a, b),
            Self::ActualActualIcma {
                start,
                end,
                frequency,
            } => {
                if frequency == 0 || !end.is_after(start) {
                    return Err(ConversionError::Invalid);
                }
                if start.is_after(a) || b.is_after(end) {
                    return Err(ConversionError::Range);
                }
                let length = (end.days() - start.days()) as i64;
                return ratio(days, length * frequency as i64);
            }
            Self::Thirty360 => bond(a, b, a.day(), b.day()),
            Self::Thirty360Us => {
                let first = a.ends_february();
                let second = first && b.ends_february();
                bond(
                    a,
                    b,
                    if first { 30 } else { a.day() },
                    if second { 30 } else { b.day() },
                )
            }
            Self::Thirty360EIsda { termination } => {
                // A February termination date adjusts D₁ but not D₂.
                if days == 0 {
                    return Ok(Rational64::ZERO);
                }
                let last = matches!(termination, Some(t) if t.days() == b.days());
                let first = a.ends_february() || a.day == 31;
                let second = (b.ends_february() && !last) || b.day == 31;
                thirty(
                    a,
                    b,
                    if first { 30 } else { a.day() },
                    if second { 30 } else { b.day() },
                )
            }
            Self::Thirty360E => thirty(
                a,
                b,
                if a.day == 31 { 30 } else { a.day() },
                if b.day == 31 { 30 } else { b.day() },
            ),
        };
        ratio(days, 360)
    }
}

/// Subtract the part of each date's year that precedes it, then add the
/// whole years. The common denominator is 365 · 366 and the numerator
/// stays below 2³¹ over the supported dates.
const fn actual_isda(a: CivilDate, b: CivilDate) -> Result<Rational64, ConversionError> {
    /// Elapsed part of the year in units of 1/(365 · 366).
    const fn part(x: CivilDate) -> i64 {
        let other = if leap(x.year()) { 365 } else { 366 };
        x.elapsed() as i64 * other
    }
    const YEAR: i64 = 365 * 366;
    let years = b.year as i64 - a.year as i64;
    ratio(years * YEAR + part(b) - part(a), YEAR)
}

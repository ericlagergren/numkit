//! Exact decimal storage contracts for the two embedded SQL engines.
use numkit::ConversionError::{self, Inexact, NonFinite, Range};

const MAX: i128 = 10_i128.pow(38) - 1;

// Input spelling, canonical SQLite TEXT, DuckDB DECIMAL(38,2) coefficient
// or exact conversion failure. The expected columns are independent of
// the adapter formatters, including the two different zero policies.
pub(crate) const CASES: &[(&str, &str, Result<i128, ConversionError>)] = &[
    ("+0.00", "0.00", Ok(0)),
    ("-0.0000", "-0.0000", Ok(0)),
    ("-0e+9", "-0E+9", Ok(0)),
    ("+0012.3400", "12.3400", Ok(1234)),
    ("-1.2300e+3", "-1230.0", Ok(-123000)),
    ("1e-2", "0.01", Ok(1)),
    (
        "999999999999999999999999999999999999.99",
        "999999999999999999999999999999999999.99",
        Ok(MAX),
    ),
    (
        "-999999999999999999999999999999999999.99",
        "-999999999999999999999999999999999999.99",
        Ok(-MAX),
    ),
    ("1e+36", "1E+36", Err(Range)),
    ("-1e+36", "-1E+36", Err(Range)),
    ("1e-3", "0.001", Err(Inexact)),
    ("-0.005", "-0.005", Err(Inexact)),
    ("+inf", "Infinity", Err(NonFinite)),
    ("-Infinity", "-Infinity", Err(NonFinite)),
    ("NaN0007", "NaN7", Err(NonFinite)),
    ("-snan42", "-sNaN42", Err(NonFinite)),
];

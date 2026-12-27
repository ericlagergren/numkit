//! Fit the Longley regression exactly and compare it with binary floating point.
use nalgebra::{DMatrix, DVector};
use numkit::{Context, Decimal, Rational, Rounding};
use numkit_arrays::{CheckedMatMul, ExactSolve};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

const DATA: &str = include_str!("data/longley.txt");
const NAMES: [&str; 7] = [
    "intercept",
    "deflator",
    "gnp",
    "unemployed",
    "armed_forces",
    "population",
    "year",
];

struct Fit {
    /// Normal equations XᵀX and Xᵀy.
    gram: DMatrix<Rational>,
    moment: DVector<Rational>,
    estimates: DVector<Rational>,
    /// Squared standard errors. Only their roots need rounding.
    variances: Vec<Rational>,
}

/// Read the response from the first column and put an intercept in its place.
fn observations(input: &str) -> Result<(DMatrix<Rational>, DMatrix<Rational>)> {
    let mut x = Vec::new();
    let mut y = Vec::new();
    for row in input.lines().filter(|row| !row.starts_with('#')) {
        let row: Vec<Decimal> = row
            .split_whitespace()
            .map(str::parse)
            .collect::<std::result::Result<_, _>>()?;
        let [response, predictors @ ..] = row.as_slice() else {
            return Err("blank row".into());
        };
        if predictors.len() + 1 != NAMES.len() {
            return Err("expected a response and six predictors".into());
        }
        y.push(response.to_rational()?);
        x.push(Rational::ONE);
        for value in predictors {
            x.push(value.to_rational()?);
        }
    }
    let n = y.len();
    Ok((
        DMatrix::from_row_iterator(n, NAMES.len(), x),
        DMatrix::from_vec(n, 1, y),
    ))
}

fn fit(input: &str) -> Result<Fit> {
    let (x, y) = observations(input)?;
    let xt = x.transpose();
    let gram = xt.checked_matmul(&x, |dot| Ok(dot.into_inner()))?;
    let moment = xt.checked_matmul(&y, |dot| Ok(dot.into_inner()))?;
    let moment = moment.column(0).into_owned();
    let estimates = gram.exact_solve(&moment)?;

    // The residuals are orthogonal to every fitted column. Their exact sum
    // of squares over the degrees of freedom estimates the noise.
    let fitted = x.checked_matmul(&estimates, |dot| Ok(dot.into_inner()))?;
    let mut squares = Rational::ZERO;
    for (observed, predicted) in y.iter().zip(fitted.iter()) {
        let residual = observed - predicted;
        squares += &residual * &residual;
    }
    let (n, k) = x.shape();
    let freedom = n.checked_sub(k).filter(|&f| f > 0);
    let freedom = freedom.ok_or("need more rows than coefficients")?;
    let noise = squares / Rational::from_integer(freedom as i128);

    // Each variance is the noise times a diagonal entry of (XᵀX)⁻¹.
    let mut variances = Vec::new();
    for i in 0..k {
        let unit = DVector::from_fn(k, |j, _| Rational::from_integer((i == j).into()));
        variances.push(&noise * &gram.exact_solve(&unit)?[i]);
    }
    Ok(Fit {
        gram,
        moment,
        estimates,
        variances,
    })
}

/// Solve the same equations by LU with partial pivoting. Each entry starts
/// from the nearest `f64` to its exact value.
fn binary(fit: &Fit) -> Result<DVector<f64>> {
    let near = |x: &Rational| x.to_f64_round(Rounding::HalfEven).0;
    let solution = fit
        .gram
        .map(|x| near(&x))
        .lu()
        .solve(&fit.moment.map(|x| near(&x)));
    Ok(solution.ok_or("singular in f64")?)
}

fn main() -> Result<()> {
    let model = fit(DATA)?;
    let mut cx = Context::new(15)?;
    println!("coefficient\testimate\tstandard_error\tf64_estimate");
    for (i, approximate) in binary(&model)?.iter().enumerate() {
        let estimate = model.estimates[i].to_decimal(&mut cx);
        let variance = model.variances[i].to_decimal(&mut Context::new(40)?);
        let error = cx.sqrt(&variance);
        println!("{}\t{estimate}\t{error}\t{approximate:.14e}", NAMES[i]);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{Context, DATA, Result, binary, fit};

    // Certified by NIST to 15 digits in the Statistical Reference Datasets.
    const CERTIFIED: [(&str, &str); 7] = [
        ("-3482258.63459582", "890420.383607373"),
        ("15.0618722713733", "84.9149257747669"),
        ("-0.0358191792925910", "0.0334910077722432"),
        ("-2.02022980381683", "0.488399681651699"),
        ("-1.03322686717359", "0.214274163161675"),
        ("-0.0511041056535807", "0.226073200069370"),
        ("1829.15146461355", "455.478499142212"),
    ];

    #[test]
    fn matches_every_certified_digit() -> Result<()> {
        let model = fit(DATA)?;
        let mut cx = Context::new(15)?;
        for (i, (estimate, error)) in CERTIFIED.iter().enumerate() {
            assert_eq!(model.estimates[i].to_decimal(&mut cx), estimate.parse()?);
            let variance = model.variances[i].to_decimal(&mut Context::new(40)?);
            assert_eq!(cx.sqrt(&variance), error.parse()?);
        }
        Ok(())
    }

    #[test]
    fn binary_solution_loses_digits() -> Result<()> {
        // The condition number of XᵀX is about 2 × 10¹⁹. Eleven digits are out
        // of reach for every coefficient.
        let approximate = binary(&fit(DATA)?)?;
        for (x, (certified, _)) in approximate.iter().zip(CERTIFIED) {
            let certified: f64 = certified.parse()?;
            assert!(((x - certified) / certified).abs() > 1e-11);
        }
        Ok(())
    }

    #[test]
    fn rejects_unusable_data() {
        assert!(fit("").is_err());
        assert!(fit("1 2 3").is_err());
        // A repeated predictor makes the equations singular.
        let row = |i: i32| format!("{i} {i} {i} {} 1 2 {}\n", i * i, i * i * i);
        assert!(fit(&(1..10).map(row).collect::<String>()).is_err());
    }
}

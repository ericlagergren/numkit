//! Matched-precision correctness checks and throughput comparison.
//! Run with --features compare, or system-libs for installed GMP and MPFR.
#![forbid(unsafe_code)]

use std::{cmp::Ordering, hint::black_box, time::Instant};

use binary_float_lab::{Binary, Context, Round, Rounded};
use dashu_float::{
    Context as DashContext, FBig,
    round::{Round as DashRound, mode},
};
use num_bigint::{BigInt, BigUint};
use rug::{Float, float::Round as MpRound};

const WIDTHS: [u32; 8] = [24, 53, 63, 64, 65, 128, 256, 1024];
const PAIRS: [(i64, u64, i64, u64); 8] = [
    (1, 10, -1, 3),
    (-17, 31, 9, 11),
    (355, 113, 104729, 65537),
    (-71, 83, -59, 103),
    (3, 7, 4, 7),
    (22, 7, -355, 113),
    (1, 1_000_003, 123_457, 7),
    (65_537, 8191, 17, 4294967291),
];

// Construct integer inputs once. Each backend then rounds the exact quotient.
struct Ratio<R: DashRound> {
    n: BigInt,
    d: BigUint,
    mn: Float,
    md: Float,
    dn: FBig<R>,
    dd: FBig<R>,
}

impl<R: DashRound> Ratio<R> {
    fn new(n: i64, d: u64) -> Self {
        Self {
            n: n.into(),
            d: d.into(),
            mn: Float::with_val(64, n),
            md: Float::with_val(64, d),
            dn: FBig::from_parts(n.into(), 0),
            dd: FBig::from_parts(d.into(), 0),
        }
    }
}

struct Values<R: DashRound> {
    native: Binary,
    mpfr: Float,
    dash: FBig<R>,
}

struct Sample<R: DashRound> {
    input: Ratio<R>,
    x: Values<R>,
    y: Values<R>,
}

// Compare exact dyadic values, allowing different significand normalization.
fn same_value(got: &Binary, n: BigInt, exp: i32) -> bool {
    let (a, b) = got.to_ratio();
    if n == BigInt::ZERO {
        a == BigInt::ZERO
    } else {
        (a << exp.saturating_neg().max(0) as u32) == ((n * BigInt::from(b)) << exp.max(0) as u32)
    }
}

fn checked<R: DashRound>(
    lab: Rounded,
    (mpfr, order): (Float, Ordering),
    dash: FBig<R>,
) -> Values<R> {
    assert_eq!(lab.relation, order, "MPFR rounding direction");
    let (n, e) = mpfr.to_integer_exp().unwrap();
    assert!(same_value(&lab.value, n.to_string().parse().unwrap(), e));
    assert!(
        same_value(
            &lab.value,
            dash.repr().significand().to_string().parse().unwrap(),
            dash.repr().exponent().try_into().unwrap(),
        ),
        "Dashu adapter mismatch"
    );
    Values {
        native: lab.value,
        mpfr,
        dash,
    }
}

// Use exact alignment and one final rounding for addition and subtraction.
// Also compare the direct limited-precision path separately during validation.
fn dash_sum<R: DashRound>(x: &FBig<R>, y: &FBig<R>, bits: u32, sub: bool) -> FBig<R> {
    let exact = DashContext::<R>::new(0);
    let sum = if sub {
        exact.sub(x.repr(), y.repr())
    } else {
        exact.add(x.repr(), y.repr())
    };
    sum.unwrap().value().with_precision(bits as usize).value()
}

fn validate<R: DashRound>(
    bits: u32,
    dir: Round,
    mode: MpRound,
    differences: &mut usize,
) -> Vec<Sample<R>> {
    let lab = Context::new(bits, dir).unwrap();
    let dash = DashContext::<R>::new(bits as usize);
    let convert = |r: &Ratio<R>| {
        checked(
            lab.from_ratio(&r.n, &r.d).unwrap(),
            Float::with_val_round(bits, &r.mn / &r.md, mode),
            dash.div(r.dn.repr(), r.dd.repr()).unwrap().value(),
        )
    };
    PAIRS
        .into_iter()
        .map(|(n, d, u, v)| {
            let input = Ratio::new(n, d);
            let x = convert(&input);
            let y = convert(&Ratio::new(u, v));
            let (a, b) = (&x.native, &y.native);
            let (p, q) = (&x.mpfr, &y.mpfr);
            let (f, g) = (x.dash.repr(), y.dash.repr());
            let sum = dash_sum(&x.dash, &y.dash, bits, false);
            let difference = dash_sum(&x.dash, &y.dash, bits, true);
            *differences += usize::from(dash.add(f, g).unwrap().value() != sum);
            *differences += usize::from(dash.sub(f, g).unwrap().value() != difference);
            checked(
                lab.add(a, b).unwrap(),
                Float::with_val_round(bits, p + q, mode),
                sum,
            );
            checked(
                lab.sub(a, b).unwrap(),
                Float::with_val_round(bits, p - q, mode),
                difference,
            );
            checked(
                lab.mul(a, b).unwrap(),
                Float::with_val_round(bits, p * q, mode),
                dash.mul(f, g).unwrap().value(),
            );
            checked(
                lab.div(a, b).unwrap(),
                Float::with_val_round(bits, p / q, mode),
                dash.div(f, g).unwrap().value(),
            );
            Sample { input, x, y }
        })
        .collect()
}

type Row = Sample<mode::HalfEven>;

fn sample<T>(rows: &[Row], operation: impl Fn(&Row) -> T) -> f64 {
    let start = Instant::now();
    let mut count = 0;
    loop {
        for _ in 0..32 {
            for row in rows {
                black_box(operation(black_box(row)));
            }
            count += rows.len();
        }
        let elapsed = start.elapsed();
        if elapsed.as_millis() >= 10 {
            return elapsed.as_secs_f64() * 1e9 / count as f64;
        }
    }
}

fn measure<A, B, C>(
    bits: u32,
    op: &str,
    rows: &[Row],
    lab: impl Fn(&Row) -> A,
    mpfr: impl Fn(&Row) -> B,
    dash: impl Fn(&Row) -> C,
) {
    let mut times = [Vec::new(), Vec::new(), Vec::new()];
    let mut order = [0, 1, 2];
    for _ in 0..9 {
        for backend in order {
            times[backend].push(match backend {
                0 => sample(rows, &lab),
                1 => sample(rows, &mpfr),
                _ => sample(rows, &dash),
            });
        }
        order.rotate_left(1);
    }
    let [a, b, c] = times.map(|mut t| {
        t.sort_unstable_by(f64::total_cmp);
        t[4]
    });
    println!("{bits},{op},{a:.1},{b:.1},{c:.1}");
}

fn main() {
    run(std::env::args().any(|a| a == "--check"));
}

#[test]
fn adapters_match() {
    run(true);
}

fn run(check_only: bool) {
    if !check_only {
        println!("bits,op,lab_ns,rug_mpfr_ns,dashu_ns");
    }
    let mut differences = 0;
    for bits in WIDTHS {
        validate::<mode::Down>(bits, Round::Down, MpRound::Down, &mut differences);
        validate::<mode::Up>(bits, Round::Up, MpRound::Up, &mut differences);
        validate::<mode::Zero>(bits, Round::Zero, MpRound::Zero, &mut differences);
        validate::<mode::Away>(bits, Round::Away, MpRound::AwayZero, &mut differences);
        let rows = validate::<mode::HalfEven>(
            bits,
            Round::NearestEven,
            MpRound::Nearest,
            &mut differences,
        );
        if check_only {
            continue;
        }
        let lab = Context::new(bits, Round::NearestEven).unwrap();
        let dash = DashContext::<mode::HalfEven>::new(bits as usize);
        measure(
            bits,
            "ratio",
            &rows,
            |r| lab.from_ratio(&r.input.n, &r.input.d).unwrap(),
            |r| Float::with_val_round(bits, &r.input.mn / &r.input.md, MpRound::Nearest),
            |r| dash.div(r.input.dn.repr(), r.input.dd.repr()).unwrap(),
        );
        measure(
            bits,
            "add",
            &rows,
            |r| lab.add(&r.x.native, &r.y.native).unwrap(),
            |r| Float::with_val_round(bits, &r.x.mpfr + &r.y.mpfr, MpRound::Nearest),
            |r| dash_sum(&r.x.dash, &r.y.dash, bits, false),
        );
        measure(
            bits,
            "sub",
            &rows,
            |r| lab.sub(&r.x.native, &r.y.native).unwrap(),
            |r| Float::with_val_round(bits, &r.x.mpfr - &r.y.mpfr, MpRound::Nearest),
            |r| dash_sum(&r.x.dash, &r.y.dash, bits, true),
        );
        measure(
            bits,
            "mul",
            &rows,
            |r| lab.mul(&r.x.native, &r.y.native).unwrap(),
            |r| Float::with_val_round(bits, &r.x.mpfr * &r.y.mpfr, MpRound::Nearest),
            |r| dash.mul(r.x.dash.repr(), r.y.dash.repr()).unwrap(),
        );
        measure(
            bits,
            "div",
            &rows,
            |r| lab.div(&r.x.native, &r.y.native).unwrap(),
            |r| Float::with_val_round(bits, &r.x.mpfr / &r.y.mpfr, MpRound::Nearest),
            |r| dash.div(r.x.dash.repr(), r.y.dash.repr()).unwrap(),
        );
    }
    eprintln!(
        "Separate direct Dashu add/sub comparison: {differences} differences in {} cases",
        WIDTHS.len() * PAIRS.len() * 5 * 2
    );
    eprintln!(
        "Checked {} results against MPFR and Dashu",
        WIDTHS.len() * PAIRS.len() * 5 * 6
    );
}

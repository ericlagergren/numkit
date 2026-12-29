//! Read tools/word_oracle.py output and test every resolvable rounding.
use numkit::{Context, Decimal, Rounding};
use std::io::BufRead;

fn main() {
    let mut tested = 0;
    let below_one = format!("0.{}", "9".repeat(100)).parse::<Decimal>().unwrap();
    for row in std::io::stdin().lock().lines() {
        let row = row.unwrap();
        let mut fields = row.split_ascii_whitespace();
        let op = fields.next().unwrap();
        let mut read = || fields.next().unwrap().parse::<Decimal>().unwrap();
        let (x, lo, hi) = (read(), read(), read());
        assert!(fields.next().is_none() && lo <= hi);
        for p in [1, 2, 7, 15, 16, 17, 28, 33, 34, 35, 50, 69, 70] {
            for mode in [
                Rounding::HalfEven,
                Rounding::HalfDown,
                Rounding::HalfUp,
                Rounding::HalfCeiling,
                Rounding::HalfFloor,
                Rounding::Down,
                Rounding::Up,
                Rounding::Ceiling,
                Rounding::Floor,
                Rounding::ZeroFiveUp,
            ] {
                let mut ctx = Context::new(p).unwrap().with_rounding(mode);
                let want = ctx.round(&lo);
                if want != ctx.round(&hi) {
                    // erf is strictly below one for every finite x. At up
                    // to 70 digits the open interval (1-10^-100, 1) lies
                    // wholly in one rounding cell for every mode.
                    assert!(
                        op == "erf"
                            && hi == Decimal::ONE
                            && lo > below_one
                            && lo < hi
                            && x.is_finite(),
                        "ambiguous {op}({x})"
                    );
                }
                ctx.clear_status();
                let got = match op {
                    "erf" => ctx.erf(&x),
                    "erfc" => ctx.erfc(&x),
                    "gamma" => ctx.gamma(&x),
                    _ => panic!("unexpected function"),
                };
                assert_eq!(got, want, "{op}({x}) p{p} {mode:?}");
                tested += 1;
            }
        }
    }
    assert_eq!(tested, 2094 * 13 * 10);
    println!("{tested} roundings matched");
}

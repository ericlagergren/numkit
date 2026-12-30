//! Independent enclosure verification for one-sided binary elementary shortcuts.
//!
//! Covers every shortcut in `binary/float/math/{mod,exp,trig}.rs` across all
//! 10 rounding modes, checking representation (`total_cmp`), sticky flags, and traps
//! on both sides of shortcut thresholds, binade transitions, subnormals,
//! exponent clamping, and significands much longer than destination precision.
#![cfg(feature = "alloc")]

use numkit::{
    BigUint, MAX_EXPONENT, Rounding, Status,
    binary::{Context, Float},
    real::BinaryReal,
};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Down,
    Rounding::Up,
    Rounding::Ceiling,
    Rounding::Floor,
    Rounding::ZeroFiveUp,
];

fn traps() -> Status {
    Status::OVERFLOW
        | Status::UNDERFLOW
        | Status::INEXACT
        | Status::INVALID_OPERATION
        | Status::INSUFFICIENT_STORAGE
}

fn oracle_eval(
    cx: &Context,
    expr: &BinaryReal,
) -> Result<(Float, Status), Box<dyn std::error::Error>> {
    let mut eval = expr.clone().evaluator();
    let mut bits = (cx.precision() + 32).max(64);
    loop {
        let work = Context::new(bits)?;
        eval.refine_with(&work)?;
        if let Some(bounds) = eval.bounds() {
            let (lo, hi) = bounds.as_bounds();
            let mut left = cx.with_traps(Status::EMPTY);
            left.clear_status();
            let mut right = left;
            let a = left.round(lo);
            let b = right.round(hi);
            if a.total_cmp(&b).is_eq()
                && left.status() == right.status()
                && (lo == hi || lo > &a || &a > hi)
            {
                return Ok((a, left.status()));
            }
        }
        bits *= 2;
        assert!(bits <= 1 << 16, "oracle failed to converge for {cx:?}");
    }
}

fn check_against_real(
    label: &str,
    base: Context,
    op: impl Fn(&mut Context) -> Float,
    expr: BinaryReal,
) -> Test {
    let trap_mask = traps();
    for mode in MODES {
        let mut c = base.with_rounding(mode).with_traps(trap_mask);
        let got = op(&mut c);
        let (want, want_flags) = oracle_eval(&base.with_rounding(mode), &expr)?;
        assert!(
            got.total_cmp(&want).is_eq(),
            "{label} ({mode:?}, p={}, emin={}, emax={}): got {got}, want {want}",
            base.precision(),
            base.exponents().0,
            base.exponents().1,
        );
        assert_eq!(
            c.status(),
            want_flags,
            "{label} flags ({mode:?}, p={}, emin={}, emax={})",
            base.precision(),
            base.exponents().0,
            base.exponents().1,
        );
        let expected_trap = want_flags & trap_mask;
        if expected_trap.is_empty() {
            assert_eq!(c.check(), Ok(()));
        } else {
            assert_eq!(c.check(), Err(expected_trap));
        }
    }
    Ok(())
}

fn check_against_bracket(
    label: &str,
    base: Context,
    op: impl Fn(&mut Context) -> Float,
    lo: &Float,
    hi: &Float,
) {
    let trap_mask = traps();
    for mode in MODES {
        let mut c = base.with_rounding(mode).with_traps(trap_mask);
        let got = op(&mut c);
        let mut left = base.with_rounding(mode).with_traps(Status::EMPTY);
        left.clear_status();
        let mut right = left;
        let a = left.round(lo);
        let b = right.round(hi);
        assert!(a.total_cmp(&b).is_eq(), "{label} bracket too wide");
        assert_eq!(
            left.status(),
            right.status(),
            "{label} bracket flags differ"
        );
        assert!(
            lo == hi || lo > &a || &a > hi,
            "{label} bracket straddles rounded result {a}"
        );
        let want_flags = left.status();
        assert!(
            got.total_cmp(&a).is_eq(),
            "{label} ({mode:?}): got {got}, want {a}"
        );
        assert_eq!(c.status(), want_flags, "{label} flags ({mode:?})");
        let expected_trap = want_flags & trap_mask;
        if expected_trap.is_empty() {
            assert_eq!(c.check(), Ok(()));
        } else {
            assert_eq!(c.check(), Err(expected_trap));
        }
    }
}

fn pow2(exp: i64) -> Float {
    let Ok(x) = Float::from_parts(false, BigUint::ONE, exp) else {
        unreachable!("test exponent within range");
    };
    x
}

#[test]
fn tiny_threshold_and_long_significands_match_binary_real() -> Test {
    // At p = 4, tiny requires adjusted < -12 and 2*(adjusted + 1) < exp.
    let cx = Context::new(4)?.with_exponents(-30, 30)?;
    let long_tie = &pow2(-13) + &pow2(-18); // exact midpoint for p=4 in [2^-13, 2^-12)
    let long_above = &long_tie + &pow2(-23); // just inside tiny (2*(-12) = -24 < -23)
    let long_below_inside = &long_tie - &pow2(-23); // inside tiny
    let long_below_outside = &long_tie - &pow2(-24); // just outside tiny (2*(-12) = -24 not < -24)
    let outside_adj = pow2(-12); // adjusted = -12, just outside -(p + 8) = -12

    // Also include a binade transition (2^-13 - eps) and a much longer significand.
    let binade_below = &pow2(-13) - &pow2(-18); // exact midpoint below 2^-13
    let binade_above = &pow2(-13) + &pow2(-17); // grid point above 2^-13
    let very_long = &pow2(-13) + &pow2(-18) + &pow2(-22); // 10-bit sig in p=4

    let inputs = [
        pow2(-13),
        -pow2(-13),
        long_tie.clone(),
        -long_tie,
        long_above.clone(),
        -long_above,
        long_below_inside.clone(),
        -long_below_inside,
        long_below_outside.clone(),
        -long_below_outside,
        outside_adj.clone(),
        -outside_adj,
        binade_below.clone(),
        -binade_below,
        binade_above.clone(),
        -binade_above,
        very_long.clone(),
        -very_long,
    ];

    for x in &inputs {
        let r = BinaryReal::from_exact(x.clone())?;
        check_against_real(&format!("exp({x})"), cx, |c| c.exp(x), r.clone().exp())?;
        check_against_real(
            &format!("exp_m1({x})"),
            cx,
            |c| c.exp_m1(x),
            r.clone().exp_m1(),
        )?;
        check_against_real(
            &format!("ln_1p({x})"),
            cx,
            |c| c.ln_1p(x),
            r.clone().ln_1p(),
        )?;
        check_against_real(&format!("sin({x})"), cx, |c| c.sin(x), r.clone().sin())?;
        check_against_real(&format!("cos({x})"), cx, |c| c.cos(x), r.clone().cos())?;
        check_against_real(&format!("tan({x})"), cx, |c| c.tan(x), r.clone().tan())?;
        check_against_real(&format!("asin({x})"), cx, |c| c.asin(x), r.clone().asin())?;
        check_against_real(&format!("atan({x})"), cx, |c| c.atan(x), r.clone().atan())?;
        check_against_real(&format!("sinh({x})"), cx, |c| c.sinh(x), r.clone().sinh())?;
        check_against_real(&format!("cosh({x})"), cx, |c| c.cosh(x), r.clone().cosh())?;
        check_against_real(&format!("tanh({x})"), cx, |c| c.tanh(x), r.clone().tanh())?;
        check_against_real(
            &format!("asinh({x})"),
            cx,
            |c| c.asinh(x),
            r.clone().asinh(),
        )?;
        check_against_real(
            &format!("atanh({x})"),
            cx,
            |c| c.atanh(x),
            r.clone().atanh(),
        )?;

        // Check sin_cos together (combined flags + exact values).
        for mode in MODES {
            let mut c = cx.with_rounding(mode);
            let (s, co) = c.sin_cos(x);
            let (ws, fs) = oracle_eval(&cx.with_rounding(mode), &r.clone().sin())?;
            let (wc, fc) = oracle_eval(&cx.with_rounding(mode), &r.clone().cos())?;
            assert!(s.total_cmp(&ws).is_eq());
            assert!(co.total_cmp(&wc).is_eq());
            assert_eq!(c.status(), fs | fc);
        }
    }
    Ok(())
}

#[test]
fn subnormal_and_below_etiny_tiny_shortcuts() -> Test {
    // Subnormal regime where tiny(self) holds across subnormal midpoints and off-grid ties.
    // p = 4, emin = -16, etiny = -19: -(p + 8) = -12, so [-19, -13] are subnormal/tiny,
    // and -20 is the midpoint between 0 and 2^-19.
    let cx = Context::new(4)?.with_exponents(-16, 16)?;
    let etiny_mid = pow2(-20);
    let sub_mid = &pow2(-19) + &pow2(-20);
    let sub_above = &etiny_mid + &pow2(-37); // 2*(-20 + 1) = -38 < -37 (inside tiny)
    let sub_below_in = &etiny_mid - &pow2(-37); // adjusted = -21, 2*(-20) = -40 < -37 (inside)
    let sub_below_out = &etiny_mid - &pow2(-40); // adjusted = -21, -40 not < -40 (outside)
    let emin_below = &pow2(-16) - &pow2(-20); // subnormal midpoint just below 2^emin
    let emin_above = &pow2(-16) + &pow2(-19); // normal midpoint just above 2^emin

    for x in [
        etiny_mid.clone(),
        -etiny_mid,
        sub_mid.clone(),
        -sub_mid,
        sub_above.clone(),
        -sub_above,
        sub_below_in.clone(),
        -sub_below_in,
        sub_below_out.clone(),
        -sub_below_out,
        emin_below.clone(),
        -emin_below,
        emin_above.clone(),
        -emin_above,
    ] {
        let r = BinaryReal::from_exact(x.clone())?;
        check_against_real(
            &format!("sub exp_m1({x})"),
            cx,
            |c| c.exp_m1(&x),
            r.clone().exp_m1(),
        )?;
        check_against_real(
            &format!("sub ln_1p({x})"),
            cx,
            |c| c.ln_1p(&x),
            r.clone().ln_1p(),
        )?;
        check_against_real(&format!("sub sin({x})"), cx, |c| c.sin(&x), r.clone().sin())?;
        check_against_real(&format!("sub tan({x})"), cx, |c| c.tan(&x), r.clone().tan())?;
        check_against_real(
            &format!("sub asin({x})"),
            cx,
            |c| c.asin(&x),
            r.clone().asin(),
        )?;
        check_against_real(
            &format!("sub atan({x})"),
            cx,
            |c| c.atan(&x),
            r.clone().atan(),
        )?;
        check_against_real(
            &format!("sub sinh({x})"),
            cx,
            |c| c.sinh(&x),
            r.clone().sinh(),
        )?;
        check_against_real(
            &format!("sub tanh({x})"),
            cx,
            |c| c.tanh(&x),
            r.clone().tanh(),
        )?;
        check_against_real(
            &format!("sub asinh({x})"),
            cx,
            |c| c.asinh(&x),
            r.clone().asinh(),
        )?;
        check_against_real(
            &format!("sub atanh({x})"),
            cx,
            |c| c.atanh(&x),
            r.clone().atanh(),
        )?;
    }

    // Subnormal regime around 1 when emin = 0 (including p = 1 minimum precision!).
    for p in [1, 4] {
        let unit_sub = Context::new(p)?.with_exponents(0, 2)?;
        let small = pow2(-13);
        let r_small = BinaryReal::from_exact(small.clone())?;
        let r_neg_small = BinaryReal::from_exact(-small.clone())?;
        check_against_real(
            "emin0 exp(-small)",
            unit_sub,
            |c| c.exp(&-&small),
            r_neg_small.clone().exp(),
        )?;
        check_against_real(
            "emin0 cos(small)",
            unit_sub,
            |c| c.cos(&small),
            r_small.clone().cos(),
        )?;
        check_against_real(
            "emin0 cos_pi(small)",
            unit_sub,
            |c| c.cos_pi(&small),
            (r_small.clone() * BinaryReal::pi()).cos(),
        )?;
        check_against_real(
            "emin0 tanh(10)",
            unit_sub,
            |c| c.tanh(&Float::from(10)),
            BinaryReal::from(10).tanh(),
        )?;
        check_against_real(
            "emin0 exp_m1(-20)",
            unit_sub,
            |c| c.exp_m1(&Float::from(-20)),
            BinaryReal::from(-20).exp_m1(),
        )?;
        check_against_real(
            "emin0 pow(3, -2^-90)",
            unit_sub,
            |c| c.pow(&Float::from(3), &-pow2(-90)),
            BinaryReal::from(3).pow(-BinaryReal::from_exact(pow2(-90))?),
        )?;
    }
    Ok(())
}

#[test]
fn binade_transitions_around_one_and_binary_powers() -> Test {
    let cx = Context::new(4)?.with_exponents(-20, 20)?;
    let small = pow2(-14);
    let outside = pow2(-12);

    // exp(±delta), cos(delta), cosh(delta), tanh(±large), exp_m1(-large) around ±1.
    for x in [
        small.clone(),
        -small.clone(),
        outside.clone(),
        -outside.clone(),
    ] {
        let r = BinaryReal::from_exact(x.clone())?;
        check_against_real(&format!("exp({x})"), cx, |c| c.exp(&x), r.clone().exp())?;
        check_against_real(&format!("cos({x})"), cx, |c| c.cos(&x), r.clone().cos())?;
        check_against_real(&format!("cosh({x})"), cx, |c| c.cosh(&x), r.clone().cosh())?;
    }

    // ln(1 ± delta) across tiny threshold and binade transition at 1, plus exact midpoint 1 + 2^-13 + 2^-18.
    for d in [
        pow2(-13),
        -pow2(-13),
        pow2(-12),
        -pow2(-12),
        &pow2(-13) + &pow2(-18),
        -(&pow2(-13) + &pow2(-18)),
        &pow2(-13) + &pow2(-18) + &pow2(-23),
        -(&pow2(-13) + &pow2(-18) + &pow2(-23)),
        &pow2(-13) + &pow2(-18) - &pow2(-24),
        -(&pow2(-13) + &pow2(-18) - &pow2(-24)),
    ] {
        let x = &Float::ONE + &d;
        let r = BinaryReal::from_exact(x.clone())?;
        check_against_real(&format!("ln({x})"), cx, |c| c.ln(&x), r.ln())?;
    }

    // log2(2^k * (1 ± delta)) for k = 0 (must skip shortcut), k = ±1, ±4, ±17 (exact midpoint at p=4!).
    for k in [0i64, 1, -1, 4, -4, 17, -17] {
        for d in [
            pow2(-13),
            -pow2(-13),
            pow2(-12),
            -pow2(-12),
            &pow2(-13) + &pow2(-25),
            -(&pow2(-13) + &pow2(-25)),
        ] {
            let base = &Float::ONE + &d;
            let shifted =
                Float::from_parts(false, base.significand().clone(), base.exponent() + k)?;
            let r = BinaryReal::from_exact(shifted.clone())?;
            check_against_real(
                &format!("log2(2^{k}*(1+{d}))"),
                cx,
                |c| c.log2(&shifted),
                r.log(BinaryReal::from(2)),
            )?;
        }
    }

    // exp_m1 negative threshold: |x| > p + 8 = 12.
    for x in [
        Float::from(-12),
        -(&Float::from(12) + &pow2(-10)),
        Float::from(-13),
    ] {
        let r = BinaryReal::from_exact(x.clone())?;
        check_against_real(&format!("exp_m1({x})"), cx, |c| c.exp_m1(&x), r.exp_m1())?;
    }

    // tanh large threshold: |x| > (p + 8)/2 = 6.
    for mag in [Float::from(6), &Float::from(6) + &pow2(-10), Float::from(7)] {
        for x in [mag.clone(), -mag] {
            let r = BinaryReal::from_exact(x.clone())?;
            check_against_real(&format!("tanh({x})"), cx, |c| c.tanh(&x), r.tanh())?;
        }
    }

    // sin_pi / cos_pi half_turn threshold: 2 * f.adjusted() + 6 <= -p = -4 => f.adjusted() <= -5.
    for f in [pow2(-5), pow2(-4), &pow2(-5) + &pow2(-12)] {
        for center in [0.0, 0.5, 1.0, 1.5, 2.0, -0.5, -1.0, -1.5] {
            for sign in [false, true] {
                let disp = if sign { -&f } else { f.clone() };
                let x = &Float::from(center) + &disp;
                let angle = BinaryReal::from_exact(x.clone())? * BinaryReal::pi();
                check_against_real(
                    &format!("sin_pi({x})"),
                    cx,
                    |c| c.sin_pi(&x),
                    angle.clone().sin(),
                )?;
                check_against_real(&format!("cos_pi({x})"), cx, |c| c.cos_pi(&x), angle.cos())?;
            }
        }
    }
    Ok(())
}

#[test]
fn powers_close_to_one_and_binary_powers() -> Test {
    let cx = Context::new(4)?.with_exponents(-16, 16)?;
    // pow(2^k, n ± delta) across near_integer threshold: |delta| < 2^-(p + 8) = 2^-12.
    for k in [1i64, -1, 2, -2, 3] {
        let base = pow2(k);
        for n in [1i64, -1, 2, -2, 4, -4] {
            for d in [pow2(-13), -pow2(-13), pow2(-12), -pow2(-12)] {
                let y = &Float::from(n) + &d;
                let expr =
                    BinaryReal::from_exact(base.clone())?.pow(BinaryReal::from_exact(y.clone())?);
                check_against_real(
                    &format!("pow(2^{k}, {n}+{d})"),
                    cx,
                    |c| c.pow(&base, &y),
                    expr,
                )?;
            }
        }
    }

    // pow(a, y) near-one threshold: y.adjusted() - loss < -(p + 72) = -76.
    // Case 1: a = 1 ± 2^-10 (loss = 10): y = ±2^-67 (inside: -67 - 10 = -77) vs ±2^-66 (outside: -76).
    for base in [&Float::ONE + &pow2(-10), &Float::ONE - &pow2(-10)] {
        for y in [pow2(-67), -pow2(-67), pow2(-66), -pow2(-66)] {
            let expr =
                BinaryReal::from_exact(base.clone())?.pow(BinaryReal::from_exact(y.clone())?);
            check_against_real(&format!("pow({base}, {y})"), cx, |c| c.pow(&base, &y), expr)?;
        }
    }
    // Case 2: a = 3 (loss = 0): y = ±2^-77 (inside) vs ±2^-76 (outside).
    for y in [pow2(-77), -pow2(-77), pow2(-76), -pow2(-76)] {
        let base = Float::from(3);
        let expr = BinaryReal::from_exact(base.clone())?.pow(BinaryReal::from_exact(y.clone())?);
        check_against_real(&format!("pow(3, {y})"), cx, |c| c.pow(&base, &y), expr)?;
    }
    // Case 3: negative base with huge odd integer exponent near -1 (both a > 1 and a < 1).
    for (neg_base, grows_with_pos) in [
        (-(&Float::ONE + &pow2(-200)), true),
        (-(&Float::ONE - &pow2(-200)), false),
    ] {
        let odd_exp = Float::from(1_000_000_001i64);
        for e in [odd_exp.clone(), -odd_exp] {
            let grows = grows_with_pos ^ e.is_sign_negative();
            // -1 - delta when grows, or -1 + delta when !grows.
            let (lo, hi) = if grows {
                (-&Float::ONE - &pow2(-10), -&Float::ONE - &pow2(-128))
            } else {
                (-&Float::ONE + &pow2(-128), -&Float::ONE + &pow2(-10))
            };
            check_against_bracket(
                &format!("pow({neg_base}, {e})"),
                cx,
                |c| c.pow(&neg_base, &e),
                &lo,
                &hi,
            );
        }
    }

    // Case 4: pow order.is_eq() boundaries for grows = true vs grows = false.
    let cx_eq = Context::new(3)?.with_exponents(-2, 2)?; // emax = 2 (limit 3), etiny = -4 (limit 5)
    for (base, exp_val, exact_val) in [
        (Float::from(2), Float::from(3), pow2(3)),
        (Float::from(0.5), Float::from(-3), pow2(3)),
        (Float::from(-2), Float::from(3), -pow2(3)),
        (Float::from(2), Float::from(-5), pow2(-5)),
        (Float::from(0.5), Float::from(5), pow2(-5)),
        (Float::from(-2), Float::from(-5), -pow2(-5)),
    ] {
        check_against_bracket(
            &format!("pow({base}, {exp_val}) order.is_eq"),
            cx_eq,
            |c| c.pow(&base, &exp_val),
            &exact_val,
            &exact_val,
        );
    }
    Ok(())
}

#[test]
fn exponent_clamping_overflow_and_underflow_boundaries() -> Test {
    // Narrow context with emax = 2 (2^(emax+1) = 8, max_finite = 7.5 at p=4)
    // and emin = -2 (etiny = -5, etiny midpoint = 2^-6).
    let cx = Context::new(4)?.with_exponents(-2, 2)?;
    let max_f = Float::from(7.5);
    let under_lo = &Float::from(8) - &pow2(-6);
    let under_hi = &Float::from(8) - &pow2(-12);
    let over_lo = &Float::from(8) + &pow2(-12);
    let over_hi = &Float::from(8) + &pow2(-6);

    // pow(2, 3 - delta) = 8 - eps (in Down/Floor: max_finite WITHOUT overflow!)
    // vs pow(2, 3 + delta) = 8 + eps (overflows in ALL modes!).
    let y_under = &Float::from(3) - &pow2(-13);
    let y_over = &Float::from(3) + &pow2(-13);
    check_against_bracket(
        "pow(2, 3-delta) clamp",
        cx,
        |c| c.pow(&Float::from(2), &y_under),
        &under_lo,
        &under_hi,
    );
    check_against_bracket(
        "pow(2, 3+delta) clamp",
        cx,
        |c| c.pow(&Float::from(2), &y_over),
        &over_lo,
        &over_hi,
    );
    check_against_bracket(
        "exp2(3-delta) clamp",
        cx,
        |c| c.exp2(&y_under),
        &under_lo,
        &under_hi,
    );
    check_against_bracket(
        "exp2(3+delta) clamp",
        cx,
        |c| c.exp2(&y_over),
        &over_lo,
        &over_hi,
    );

    // log2(2^8 * (1 - delta)) = 8 - eps vs log2(2^8 * (1 + delta)) = 8 + eps.
    let x_under = Float::from_parts(
        false,
        (&Float::ONE - &pow2(-13)).significand().clone(),
        (&Float::ONE - &pow2(-13)).exponent() + 8,
    )?;
    let x_over = Float::from_parts(
        false,
        (&Float::ONE + &pow2(-13)).significand().clone(),
        (&Float::ONE + &pow2(-13)).exponent() + 8,
    )?;
    check_against_bracket(
        "log2(2^8*(1-d)) clamp",
        cx,
        |c| c.log2(&x_under),
        &under_lo,
        &under_hi,
    );
    check_against_bracket(
        "log2(2^8*(1+d)) clamp",
        cx,
        |c| c.log2(&x_over),
        &over_lo,
        &over_hi,
    );
    assert_eq!(cx.with_rounding(Rounding::Floor).round(&max_f), max_f);

    // pow(2, -6 + delta) = 2^-6 + eps vs exact midpoint 2^-6 vs extreme 2^-6 - eps.
    let etiny_mid = pow2(-6);
    let y_sub_above = &Float::from(-6) + &pow2(-13);
    let y_sub_exact = Float::from(-6);
    let y_sub_below = &Float::from(-6) - &pow2(-13);
    check_against_bracket(
        "pow(2, -6+delta) subnormal",
        cx,
        |c| c.pow(&Float::from(2), &y_sub_above),
        &(&etiny_mid + &pow2(-22)),
        &(&etiny_mid + &pow2(-10)),
    );
    check_against_bracket(
        "pow(2, -6) exact subnormal tie",
        cx,
        |c| c.pow(&Float::from(2), &y_sub_exact),
        &etiny_mid,
        &etiny_mid,
    );
    check_against_bracket(
        "pow(2, -6-delta) extreme underflow",
        cx,
        |c| c.pow(&Float::from(2), &y_sub_below),
        &(&etiny_mid - &pow2(-10)),
        &(&etiny_mid - &pow2(-22)),
    );

    // Straddle exp_outside_range in narrow cx (emax=2, etiny=-5):
    // 3*ln(2) ~ 2.07944, ln(9) ~ 2.19722, 6*ln(2) ~ 4.15888, 4*ln(2) ~ 2.77259, ln(17) ~ 2.83321.
    for x_str in ["0x2.144p0", "0x2.148p0", "-0x4.28ap0", "-0x4.29p0"] {
        let x: Float = x_str.parse()?;
        let r = BinaryReal::from_exact(x.clone())?;
        check_against_real(
            &format!("straddle exp({x})"),
            cx,
            |c| c.exp(&x),
            r.clone().exp(),
        )?;
    }
    for x_str in ["0x2.326p0", "0x2.32bp0"] {
        let x: Float = x_str.parse()?;
        let r = BinaryReal::from_exact(x.clone())?;
        check_against_real(
            &format!("straddle exp_m1({x})"),
            cx,
            |c| c.exp_m1(&x),
            r.clone().exp_m1(),
        )?;
    }
    for x_str in ["0x2.c5ap0", "0x2.c6p0", "0x2.d54p0", "0x2.d58p0"] {
        let x: Float = x_str.parse()?;
        let r = BinaryReal::from_exact(x.clone())?;
        check_against_real(
            &format!("straddle cosh({x})"),
            cx,
            |c| c.cosh(&x),
            r.clone().cosh(),
        )?;
        check_against_real(
            &format!("straddle sinh({x})"),
            cx,
            |c| c.sinh(&x),
            r.clone().sinh(),
        )?;
        check_against_real(
            &format!("straddle sinh(-{x})"),
            cx,
            |c| c.sinh(&-&x),
            (-r.clone()).sinh(),
        )?;
    }

    // exp / exp_m1 / sinh / cosh just across exp_outside_range in BINARY32 & narrow cx.
    for work in [cx, Context::BINARY32] {
        let emax = work.exponents().1;
        let etiny = work.etiny();
        // Near (emax + 1) ln 2 and (1 - etiny) ln 2: extreme paths must agree with strict brackets.
        let huge_pos = Float::from(emax + 1); // > (emax + 1) ln 2
        let huge_neg = Float::from(etiny - 2); // |.| > (1 - etiny) ln 2
        let over_val = pow2(emax + 2);
        let under_val = pow2(etiny - 3);
        check_against_bracket(
            "exp extreme overflow",
            work,
            |c| c.exp(&huge_pos),
            &over_val,
            &over_val,
        );
        check_against_bracket(
            "exp extreme underflow",
            work,
            |c| c.exp(&huge_neg),
            &under_val,
            &under_val,
        );
        check_against_bracket(
            "exp_m1 extreme overflow",
            work,
            |c| c.exp_m1(&huge_pos),
            &over_val,
            &over_val,
        );
        check_against_bracket(
            "cosh extreme overflow",
            work,
            |c| c.cosh(&huge_pos),
            &over_val,
            &over_val,
        );
        check_against_bracket(
            "sinh extreme +overflow",
            work,
            |c| c.sinh(&huge_pos),
            &over_val,
            &over_val,
        );
        check_against_bracket(
            "sinh extreme -overflow",
            work,
            |c| c.sinh(&-&huge_pos),
            &-&over_val,
            &-&over_val,
        );
    }
    Ok(())
}

#[test]
fn atan2_long_significands_binade_and_subnormal_boundaries() -> Test {
    // At p = 4, test both sides of gap > p + 10 (14) and 2*gap > max(p_y, p_x + p) + 4.
    let cx = Context::new(4)?.with_exponents(-20, 20)?;
    let cases = [
        // Exact midpoint y/x with long operands (y/x = 2^-20 + 2^-25, ratio exact).
        (&pow2(-20) + &pow2(-25), Float::ONE),
        // Non-power-of-two denominator cancelling exactly to midpoint 2^-20 + 2^-25.
        ((&pow2(-20) + &pow2(-25)) * Float::from(3), Float::from(3)),
        // Just above binade transition 2^-20, vs exact 2^-20, vs just below 2^-20.
        (&pow2(-20) + &pow2(-35), Float::ONE),
        (pow2(-20), Float::ONE),
        (&pow2(-20) - &pow2(-35), Float::ONE),
        // Long denominator x = 2^25 - 2^5 (p_x = 21, 2*gap = 50 > 21+4+4 = 29).
        (Float::ONE, &pow2(25) - &pow2(5)),
        // Just below shortcut threshold (p_y = 28, gap = 15, 2*15 = 30 <= 28 + 4 = 32).
        (&pow2(-15) + &pow2(-42), Float::ONE),
        // Just above shortcut threshold (p_y = 28, gap = 17, 2*17 = 34 > 28 + 4 = 32).
        (&pow2(-17) + &pow2(-44), Float::ONE),
        // Subnormal midpoint y/x = 2^-24 (etiny = -23, so 2^-24 is midpoint between 0 and 2^-23).
        (pow2(-24), Float::ONE),
        // Subnormal repeating quotient y/x = (1/3)*2^-23.
        (pow2(-23), Float::from(3)),
        // Subnormal midpoint above 2^-23: y/x = 2^-23 + 2^-24.
        (&pow2(-23) + &pow2(-24), Float::ONE),
    ];

    for (y, x) in cases {
        for sy in [false, true] {
            let yy = y.clone().with_sign(sy);
            let expr =
                BinaryReal::from_exact(yy.clone())?.atan2(BinaryReal::from_exact(x.clone())?);
            check_against_real(&format!("atan2({yy}, {x})"), cx, |c| c.atan2(&yy, &x), expr)?;
        }
    }

    // Binary32 subnormal midpoint and extreme ratio.
    let b32 = Context::BINARY32;
    for y in [pow2(-150), -pow2(-150), &pow2(-149) + &pow2(-150)] {
        let expr = BinaryReal::from_exact(y.clone())?.atan();
        check_against_real(&format!("b32 atan({y})"), b32, |c| c.atan(&y), expr)?;
    }

    // Exact y = 2^etiny with x = 1 and x = -1 (must not take x > 0 shortcut when x < 0).
    let y_etiny = pow2(-23);
    for x in [Float::ONE, -Float::ONE] {
        let expr =
            BinaryReal::from_exact(y_etiny.clone())?.atan2(BinaryReal::from_exact(x.clone())?);
        check_against_real(
            &format!("atan2(2^-23, {x})"),
            cx,
            |c| c.atan2(&y_etiny, &x),
            expr,
        )?;
    }
    Ok(())
}

#[test]
fn precision_one_shortcuts_match_binary_real() -> Test {
    let cx = Context::new(1)?.with_exponents(-20, 20)?;
    // tiny threshold at p = 1: adjusted < -9, 2*(adjusted + 1) < exp.
    let long_tie = &pow2(-10) + &pow2(-12); // exact p=1 midpoint in [2^-10, 2^-9)
    let long_above = &long_tie + &pow2(-17); // 2*(-9) = -18 < -17 (inside tiny)
    let long_below_out = &long_tie - &pow2(-18); // -18 not < -18 (outside tiny)
    for x in [
        pow2(-10),
        -pow2(-10),
        long_tie,
        long_above,
        long_below_out,
        pow2(-9),
    ] {
        let r = BinaryReal::from_exact(x.clone())?;
        check_against_real(&format!("p1 exp({x})"), cx, |c| c.exp(&x), r.clone().exp())?;
        check_against_real(
            &format!("p1 exp_m1({x})"),
            cx,
            |c| c.exp_m1(&x),
            r.clone().exp_m1(),
        )?;
        check_against_real(
            &format!("p1 ln_1p({x})"),
            cx,
            |c| c.ln_1p(&x),
            r.clone().ln_1p(),
        )?;
        check_against_real(&format!("p1 sin({x})"), cx, |c| c.sin(&x), r.clone().sin())?;
        check_against_real(&format!("p1 cos({x})"), cx, |c| c.cos(&x), r.clone().cos())?;
        check_against_real(&format!("p1 tan({x})"), cx, |c| c.tan(&x), r.clone().tan())?;
        check_against_real(
            &format!("p1 asin({x})"),
            cx,
            |c| c.asin(&x),
            r.clone().asin(),
        )?;
        check_against_real(
            &format!("p1 atan({x})"),
            cx,
            |c| c.atan(&x),
            r.clone().atan(),
        )?;
        check_against_real(
            &format!("p1 sinh({x})"),
            cx,
            |c| c.sinh(&x),
            r.clone().sinh(),
        )?;
        check_against_real(
            &format!("p1 cosh({x})"),
            cx,
            |c| c.cosh(&x),
            r.clone().cosh(),
        )?;
        check_against_real(
            &format!("p1 tanh({x})"),
            cx,
            |c| c.tanh(&x),
            r.clone().tanh(),
        )?;
        check_against_real(
            &format!("p1 asinh({x})"),
            cx,
            |c| c.asinh(&x),
            r.clone().asinh(),
        )?;
        check_against_real(
            &format!("p1 atanh({x})"),
            cx,
            |c| c.atanh(&x),
            r.clone().atanh(),
        )?;
    }

    // p = 1 log2(2^k * (1 ± d)) and pow(2^k, n ± d) across threshold -(p + 8) = -9.
    for k in [1i64, -1, 3, -3] {
        for d in [pow2(-10), -pow2(-10), pow2(-9), -pow2(-9)] {
            let base = &Float::ONE + &d;
            let shifted =
                Float::from_parts(false, base.significand().clone(), base.exponent() + k)?;
            let r = BinaryReal::from_exact(shifted.clone())?;
            check_against_real(
                &format!("p1 log2(2^{k}*(1+{d}))"),
                cx,
                |c| c.log2(&shifted),
                r.log(BinaryReal::from(2)),
            )?;
            let pow_base = pow2(k);
            let y = &Float::from(2) + &d;
            let expr =
                BinaryReal::from_exact(pow_base.clone())?.pow(BinaryReal::from_exact(y.clone())?);
            check_against_real(
                &format!("p1 pow(2^{k}, 2+{d})"),
                cx,
                |c| c.pow(&pow_base, &y),
                expr,
            )?;
        }
    }

    // p = 1 atan2 with exact midpoint 3 * 2^-17 = 2^-16 + 2^-17 and long operand.
    for (y, x) in [
        (&pow2(-16) + &pow2(-17), Float::ONE),
        (&pow2(-16) + &pow2(-17) + &pow2(-30), Float::ONE),
        (Float::ONE, &pow2(18) - &pow2(2)),
    ] {
        for sy in [false, true] {
            let yy = y.clone().with_sign(sy);
            let expr =
                BinaryReal::from_exact(yy.clone())?.atan2(BinaryReal::from_exact(x.clone())?);
            check_against_real(
                &format!("p1 atan2({yy}, {x})"),
                cx,
                |c| c.atan2(&yy, &x),
                expr,
            )?;
        }
    }
    Ok(())
}

#[test]
fn atan2_max_precision_subnormal_midpoints() -> Test {
    // Regression test: exact subnormal midpoints at MAX_PRECISION sit at etiny - 1,
    // which overflows UNLIMITED.etiny() unless probed with ACCUMULATOR and rounded
    // without allocating MAX_PRECISION guard bits.
    let cx = Context::new(Context::MAX_PRECISION)?;
    let etiny = cx.etiny();
    let x = Float::from_parts(false, BigUint::ONE, Context::MAX_PRECISION as i64)?;
    let three = BigUint::from(3u8);
    // Scale the subnormal grid (etiny -> -6) into a small 4-bit context to get an
    // independent rounded multiple k * 2^etiny without exceeding Float::from_parts bounds.
    let model = Context::new(4)?.with_exponents(-3, 3)?;
    let m_etiny = model.etiny(); // -6
    let tiny_flags = Status::SUBNORMAL | Status::UNDERFLOW | Status::INEXACT | Status::ROUNDED;
    let trap_mask = traps();

    for (y_sig, y_exp, m_val) in [
        (
            BigUint::ONE,
            -MAX_EXPONENT,
            &pow2(m_etiny - 1) - &pow2(m_etiny - 5),
        ),
        (
            three.clone(),
            -MAX_EXPONENT,
            &(&pow2(m_etiny) + &pow2(m_etiny - 1)) - &pow2(m_etiny - 5),
        ),
        (
            three,
            -MAX_EXPONENT + 1,
            &(Float::from(3) * &pow2(m_etiny)) - &pow2(m_etiny - 5),
        ),
    ] {
        for neg in [false, true] {
            let y = Float::from_parts(neg, y_sig.clone(), y_exp)?;
            let probe_val = m_val.clone().with_sign(neg);
            for mode in MODES {
                let mut mc = model.with_rounding(mode);
                let mr = mc.round(&probe_val);
                assert_eq!(mc.status(), tiny_flags);
                let expected = if mr.is_zero() {
                    Float::ZERO.with_sign(neg)
                } else {
                    Float::from_parts(
                        neg,
                        mr.significand().clone(),
                        mr.exponent() - m_etiny + etiny,
                    )?
                };
                let mut c = cx.with_rounding(mode).with_traps(trap_mask);
                let got = c.atan2(&y, &x);
                assert!(
                    got.total_cmp(&expected).is_eq(),
                    "max_prec atan2({y}, {x}) ({mode:?}): got {got}, want {expected}"
                );
                assert_eq!(c.status(), tiny_flags, "max_prec flags ({mode:?})");
                assert_eq!(c.check(), Err(tiny_flags & trap_mask));
            }
        }
    }
    Ok(())
}

#[test]
fn unlimited_context_and_nonfinite_atan2_flags() -> Test {
    // Context::UNLIMITED should consistently signal INSUFFICIENT_STORAGE on irrational
    // results, including all near shortcuts.
    let tiny = Float::from_parts(false, BigUint::ONE, -MAX_EXPONENT)?;
    let huge = Float::from(MAX_EXPONENT);
    type UnaryCase<'a> = (&'a str, fn(&mut Context, &Float) -> Float, &'a Float);
    let mut u = Context::UNLIMITED;
    let ops: [UnaryCase<'_>; 18] = [
        ("exp", Context::exp, &tiny),
        ("exp_m1_tiny", Context::exp_m1, &tiny),
        ("exp_m1_neg_huge", Context::exp_m1, &-&huge),
        ("ln_1p", Context::ln_1p, &tiny),
        ("sin", Context::sin, &tiny),
        ("cos", Context::cos, &tiny),
        ("tan", Context::tan, &tiny),
        ("sin_pi", Context::sin_pi, &Float::from(0.125)),
        ("cos_pi", Context::cos_pi, &Float::from(0.125)),
        ("asin", Context::asin, &tiny),
        ("atan", Context::atan, &tiny),
        ("sinh", Context::sinh, &tiny),
        ("cosh", Context::cosh, &tiny),
        ("tanh_tiny", Context::tanh, &tiny),
        ("tanh_huge", Context::tanh, &huge),
        ("asinh", Context::asinh, &tiny),
        ("atanh", Context::atanh, &tiny),
        ("exp2", Context::exp2, &tiny),
    ];
    for (name, op, arg) in ops {
        let got = op(&mut u, arg);
        assert!(got.is_nan(), "{name} should be NaN");
        assert_eq!(
            u.clear_status(),
            Status::INSUFFICIENT_STORAGE,
            "{name} flags"
        );
    }
    let (s, c) = u.sin_cos(&tiny);
    assert!(s.is_nan() && c.is_nan());
    assert_eq!(u.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(u.atan2(&tiny, &Float::from(3)).is_nan());
    assert_eq!(u.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert!(u.pow(&Float::from(3), &tiny).is_nan());
    assert_eq!(u.clear_status(), Status::INSUFFICIENT_STORAGE);

    // Non-finite atan2 operands must propagate NaN/sNaN signs and flags cleanly.
    let mut cx = Context::BINARY64;
    let qnan = cx.atan2(&Float::NAN, &Float::ONE);
    assert!(qnan.is_nan() && !qnan.is_signaling() && !qnan.is_sign_negative());
    assert_eq!(cx.clear_status(), Status::EMPTY);
    let neg_snan = cx.atan2(&Float::ONE, &-Float::SNAN);
    assert!(neg_snan.is_nan() && !neg_snan.is_signaling() && neg_snan.is_sign_negative());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let pi = cx.pi();
    cx.clear_status();
    assert_eq!(cx.atan2(&Float::ONE, &-Float::INFINITY), pi);
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    let zero = cx.atan2(&-Float::ONE, &Float::INFINITY);
    assert!(zero.is_zero() && zero.is_sign_negative());
    assert_eq!(cx.clear_status(), Status::EMPTY);
    Ok(())
}

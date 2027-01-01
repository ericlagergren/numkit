//! Verify both conversion directions by raising exact rational factors.

use numkit::{Context, ConversionError, Decimal, Rational, Rounding, Status};
use numkit_finance::ContextFinance;

type Test = Result<(), Box<dyn std::error::Error>>;
const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Down,
    Rounding::Up,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

fn effective(j: &Rational, m: u32) -> Result<Rational, ConversionError> {
    let factor = Rational::ONE + j.checked_div(&Decimal::from(m).to_rational()?)?;
    Ok(factor.checked_powi(m as i32)? - Rational::ONE)
}

#[test]
fn compare_fractional_powers() -> Test {
    for (j, m) in [
        ("0.12", 12),
        ("-0.06", 52),
        ("1e-45", 3),
        ("-1e-45", 7),
        ("-1.99999", 2),
        ("51", 365),
    ] {
        let j: Decimal = j.parse()?;
        let expected = effective(&j.to_rational()?, m)?;
        for mode in MODES {
            let mut cx = Context::new(16)?.with_rounding(mode);
            let value = expected.to_decimal(&mut cx);
            let flags = cx.clear_status();
            assert_eq!(cx.effective_rate(&j, m), value, "{j} {m} {mode:?}");
            assert_eq!(cx.status() & Status::INEXACT, flags & Status::INEXACT);
        }
    }
    Ok(())
}

#[test]
fn invert_with_exact_midpoint_comparison() -> Test {
    for (i, m) in [
        ("0.12", 12),
        ("-0.06", 52),
        ("1e-45", 2),
        ("-1e-45", 7),
        ("-0.99999999", 3),
        ("0.01", 365),
    ] {
        let i: Decimal = i.parse()?;
        let target = i.to_rational()?;
        let mut cx = Context::new(16)?.with_rounding(Rounding::Floor);
        let lo = cx.nominal_rate(&i, m);
        let hi = cx.next_plus(&lo);
        let (a, b) = (lo.to_rational()?, hi.to_rational()?);
        assert!(effective(&a, m)? < target);
        assert!(effective(&b, m)? > target);
        let mid = (&a + &b).checked_div(&Decimal::from(2).to_rational()?)?;
        let center = effective(&mid, m)?;
        assert_ne!(center, target);
        // Pick a rational strictly in the same half of the adjacent gap.
        let same_side = if center < target { b } else { a };
        let proxy = (mid + same_side).checked_div(&Decimal::from(2).to_rational()?)?;
        for mode in MODES {
            let mut cx = Context::new(16)?.with_rounding(mode);
            let expected = proxy.to_decimal(&mut cx);
            cx.clear_status();
            assert_eq!(cx.nominal_rate(&i, m), expected, "{i} {m} {mode:?}");
            assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    Ok(())
}

#[test]
fn exact_and_boundary_rates() -> Test {
    let mut cx = Context::UNLIMITED;
    let j = Decimal::new(12, 2);
    let i = cx.effective_rate(&j, 12);
    assert_eq!(i, "0.126825030131969720661201".parse()?);
    assert_eq!(cx.nominal_rate(&i, 12), j);
    assert_eq!(cx.effective_rate(&Decimal::from(-12), 12), -Decimal::ONE);
    assert_eq!(cx.nominal_rate(&-Decimal::ONE, 12), Decimal::from(-12));
    assert_eq!(cx.nominal_rate(&j, 1), j);
    assert_eq!(cx.effective_rate(&j, 1), j);
    assert!(cx.clear_status().is_empty());
    assert!(cx.nominal_rate(&j, 12).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert!(cx.effective_rate(&Decimal::ONE, 3).is_nan());
    assert!(cx.clear_status().contains(Status::INVALID_OPERATION));
    for n in [1, 12, 1024] {
        let zero: Decimal = "-0.00".parse()?;
        assert!(cx.nominal_rate(&zero, n).total_cmp(&zero).is_eq());
        assert!(cx.effective_rate(&zero, n).total_cmp(&zero).is_eq());
    }
    Ok(())
}

#[test]
fn domains_and_limits() -> Test {
    let mut cx = Context::new(6)?;
    for (v, m) in [("-4", 3), ("Infinity", 12), ("1", 0), ("sNaN", 12)] {
        let rate: Decimal = v.parse()?;
        assert!(cx.nominal_rate(&rate, m).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        assert!(cx.effective_rate(&rate, m).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    // Domain errors for m > 1024 still report INVALID_OPERATION in exact contexts.
    let mut exact = Context::UNLIMITED;
    assert!(exact.effective_rate(&Decimal::ONE, 1025).is_nan());
    assert_eq!(exact.clear_status(), Status::INVALID_OPERATION);
    assert!(exact.nominal_rate(&Decimal::ONE, 1025).is_nan());
    assert_eq!(exact.clear_status(), Status::INVALID_OPERATION);
    Ok(())
}

#[test]
fn restricted_context() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-3, 3)?;
    let rate = Decimal::new(-1, 10);
    cx.raise(Status::DIVISION_BY_ZERO);
    let nominal = cx.nominal_rate(&rate, 12);
    assert!(nominal.is_zero() && nominal.is_sign_negative());
    assert!(
        cx.clear_status()
            .contains(Status::UNDERFLOW | Status::DIVISION_BY_ZERO)
    );
    assert!(cx.effective_rate(&Decimal::from(1000), 12).is_infinite());
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn past_old_period_and_precision_limits() -> Test {
    // Squaring (10^60000 + 1) * 10^30000 previously hit the 100,000-digit cap;
    // exact arithmetic now completes within the allocator.
    let mut exact = Context::UNLIMITED;
    let base = exact.add(
        &"1e60000".parse::<Decimal>()?,
        &"1e30000".parse::<Decimal>()?,
    );
    let j = exact.sub(&base, &Decimal::from(2));
    let eff = exact.effective_rate(&j, 2);
    assert!(eff.is_finite());
    assert!(exact.clear_status().is_empty());
    let expected = {
        let mut w = Context::UNLIMITED;
        let half = w.div(&base, &Decimal::from(2));
        let sq = w.mul(&half, &half);
        w.sub(&sq, &Decimal::ONE)
    };
    assert_eq!(eff, expected);

    // Exact round-trip past 1024 periods: (1 + 10.25/1025)^1025 - 1 = 1.01^1025 - 1.
    let j_exact = Decimal::new(1025, 2);
    let i_exact = exact.effective_rate(&j_exact, 1025);
    assert!(i_exact.is_finite() && exact.clear_status().is_empty());
    assert_eq!(
        i_exact.to_string().get(..24),
        Some("26877.691778478071504185")
    );
    assert_eq!(exact.nominal_rate(&i_exact, 1025), j_exact);
    assert!(exact.clear_status().is_empty());

    // Destination precision past 100,000: (1 + 1/3)^3 - 1 = 37/27 = 1.(370).
    let mut wide = Context::new(100_001)?;
    let out = wide.effective_rate(&Decimal::ONE, 3);
    assert!(wide.status().contains(Status::INEXACT));
    let text = out.to_string();
    assert_eq!(text.len(), 100_002); // "1." + 100,000 fractional digits
    assert!(text.starts_with("1.370370370370"));
    assert!(text.ends_with("3704"));

    // Compare m > 1024 against Python decimal (120 digits) across all 10 rounding modes.
    for (r, m, eff_ref, nom_ref) in [
        (
            "0.02",
            1025u32,
            "0.02020114096568853601792516116132114276358473729594426286187349995592077027759995007926099995650710475460925314526701795",
            "0.01980281858719103192240564119599074731724895238009322644392460079558416532506573044290421148213363147018832966513026775",
        ),
        (
            "0.06",
            10_000,
            "0.06183635541556296454654045863315178454904295299032148679636848952178156110925731326785039126931165964381274096033728569",
            "0.05826907788758820472663022393502946176008747785990638569659391172160788426850405670700140434817157531919503083666640000",
        ),
        (
            "0.05",
            1_000_000,
            "0.05127109506193521385175378205158564728601453150342348965977553885885112559265669644736798677766076633464027480768904634",
            "0.04879016535967208226277384464054079429398426031487046276213827453173822085927383840727907377542194657808242720509000000",
        ),
    ] {
        let rate: Decimal = r.parse()?;
        let eff_dec: Decimal = eff_ref.parse()?;
        let nom_dec: Decimal = nom_ref.parse()?;
        for mode in MODES {
            let mut cx = Context::new(40)?.with_rounding(mode);
            let want_eff = cx.round(&eff_dec);
            cx.clear_status();
            assert_eq!(
                cx.effective_rate(&rate, m),
                want_eff,
                "eff {r} {m} {mode:?}"
            );
            assert!(cx.clear_status().contains(Status::INEXACT));

            let want_nom = cx.round(&nom_dec);
            cx.clear_status();
            assert_eq!(cx.nominal_rate(&rate, m), want_nom, "nom {r} {m} {mode:?}");
            assert!(cx.clear_status().contains(Status::INEXACT));
        }
    }
    Ok(())
}

#[test]
fn tiny_huge_and_near_minus_m_past_100k() -> Test {
    // Tiny positive and negative rates past 100,000 digits across all 10 rounding modes.
    // For m >= 2 and 0 < |r| <= 1/2:
    //   r < eff(r, m) < r + r^2   and   r - r^2 < nom(r, m) < r.
    for (s, eff_proxy, nom_proxy) in [
        ("1e-100001", "1.00001e-100001", "0.99999e-100001"),
        ("-1e-100001", "-0.99999e-100001", "-1.00001e-100001"),
        ("1.005e-100001", "1.00501e-100001", "1.00499e-100001"),
        ("-1.005e-100001", "-1.00499e-100001", "-1.00501e-100001"),
        ("1e-1000000", "1.00001e-1000000", "0.99999e-1000000"),
        ("-1e-1000000", "-0.99999e-1000000", "-1.00001e-1000000"),
    ] {
        let rate: Decimal = s.parse()?;
        let eff_p: Decimal = eff_proxy.parse()?;
        let nom_p: Decimal = nom_proxy.parse()?;
        for m in [2u32, 12, 1025] {
            for mode in MODES {
                let mut cx = Context::new(3)?.with_rounding(mode);
                let want_eff = cx.round(&eff_p);
                cx.clear_status();
                assert_eq!(
                    cx.effective_rate(&rate, m),
                    want_eff,
                    "eff {s} {m} {mode:?}"
                );
                assert!(cx.clear_status().contains(Status::INEXACT));

                let want_nom = cx.round(&nom_p);
                cx.clear_status();
                assert_eq!(cx.nominal_rate(&rate, m), want_nom, "nom {s} {m} {mode:?}");
                assert!(cx.clear_status().contains(Status::INEXACT));
            }
        }
    }

    // Huge rate past 100,000 digits:
    //   eff(1e100001, 12) ~ 1e1200012 / 12^12
    //   nom(1e100001, 12) ~ 12 * 100000^(1/12) * 10^8333
    let huge: Decimal = "1e100001".parse()?;
    let eff_proxy: Decimal = "1.1215665478461508427087861117226559486377e1199999".parse()?;
    let nom_proxy: Decimal = "3.1321886588190441424074967835893863995753e8334".parse()?;
    for mode in MODES {
        let mut cx = Context::new(20)?.with_rounding(mode);
        let want_eff = cx.round(&eff_proxy);
        cx.clear_status();
        assert_eq!(cx.effective_rate(&huge, 12), want_eff, "huge eff {mode:?}");
        assert!(cx.clear_status().contains(Status::INEXACT));

        let want_nom = cx.round(&nom_proxy);
        cx.clear_status();
        assert_eq!(cx.nominal_rate(&huge, 12), want_nom, "huge nom {mode:?}");
        assert!(cx.clear_status().contains(Status::INEXACT));
    }

    // Cancellation near -m past 100,000 digits: j = -2 + 1e-100001, m = 2
    // => (1 + j/2)^2 - 1 = (0.5e-100001)^2 - 1 = -1 + 2.5e-200003.
    let mut exact = Context::UNLIMITED;
    let eps: Decimal = "1e-100001".parse()?;
    let near = exact.sub(&eps, &Decimal::from(2));
    let proxy = exact.sub(&"2.5e-200003".parse::<Decimal>()?, &Decimal::ONE);
    for mode in MODES {
        let mut cx = Context::new(5)?.with_rounding(mode);
        let want = cx.round(&proxy);
        cx.clear_status();
        assert_eq!(cx.effective_rate(&near, 2), want, "near -m {mode:?}");
        assert!(cx.clear_status().contains(Status::INEXACT));
    }

    // Restricted exponent underflow for tiny rates past 100,000 digits.
    let tiny: Decimal = "1e-100001".parse()?;
    let neg_tiny: Decimal = "-1e-100001".parse()?;
    for mode in MODES {
        let mut cx = Context::new(3)?.with_exponents(-3, 3)?.with_rounding(mode);
        let want_eff = cx.round(&"1e-7".parse::<Decimal>()?);
        cx.clear_status();
        assert_eq!(cx.effective_rate(&tiny, 12), want_eff, "uf eff+ {mode:?}");
        assert!(
            cx.clear_status()
                .contains(Status::UNDERFLOW | Status::INEXACT)
        );

        let want_nom = cx.round(&"-1e-7".parse::<Decimal>()?);
        cx.clear_status();
        assert_eq!(cx.nominal_rate(&neg_tiny, 12), want_nom, "uf nom- {mode:?}");
        assert!(
            cx.clear_status()
                .contains(Status::UNDERFLOW | Status::INEXACT)
        );
    }
    Ok(())
}

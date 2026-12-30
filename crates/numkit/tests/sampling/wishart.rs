//! Bartlett factors with an exact positive diagonal and deterministic replay.

use numkit::{Context, ConversionError::NonFinite, Decimal as D};

use super::{Invalid, Pcg32, Range, Test};

#[test]
fn dense_cholesky_reference_and_word_order() -> Test {
    let lower = [
        D::from(2),
        D::ZERO,
        D::ZERO,
        D::new(-5, 1),
        D::from(3),
        D::ZERO,
        D::new(25, 2),
        -D::ONE,
        D::new(125, 2),
    ];
    let mut raw = Pcg32::new(42, 54)?;
    let mut count = 0;
    // PCG midpoints with inverse erf and 403 bisections of each
    // regularized gamma integral. Form X = L A Aᵀ Lᵀ, then recompute
    // the lower factor by dense Cholesky at 160 and 255 digits.
    for line in include_str!("wishart.txt").lines() {
        let references = line
            .split('|')
            .map(str::parse)
            .collect::<Result<Vec<D>, _>>()?;
        let mut next = raw.clone();
        next.advance(12);
        for p in [1, 16, 72, 73] {
            let mut c = Context::new(p)?;
            let mut g = raw.clone();
            let b = g.wishart_cholesky(3, &D::new(45, 1), &lower, p)?;
            assert_eq!(b, references.iter().map(|v| c.round(v)).collect::<Vec<_>>());
            assert_eq!(g, next);
        }
        raw = next;
        count += 1;
    }
    assert_eq!(count, 3);
    Ok(())
}

#[test]
fn identity_factor_matches_scalar_replay() -> Test {
    let d = 16;
    let mut lower = vec!["-0e-999999999999".parse::<D>()?; d * d];
    for (i, row) in lower.chunks_exact_mut(d).enumerate() {
        row[i] = D::ONE;
    }
    let mut g = Pcg32::new(27, 14)?;
    g.advance(u64::MAX - 5);
    let mut replay = g.clone();
    let b = g.wishart_cholesky(d, &D::from(17), &lower, 6)?;
    let mut work = Context::new(30)?;
    let mut out = Context::new(6)?;
    for (i, row) in b.chunks_exact(d).enumerate() {
        for (j, value) in row.iter().enumerate() {
            if j > i {
                assert_eq!(value, &D::ZERO);
            } else if j < i {
                assert_eq!(value, &out.round(&replay.normal(&D::ZERO, &D::ONE, 30)?));
            } else {
                let shape = D::new(5 * (17 - i as i128), 1);
                let chi2 = replay.gamma(&shape, &D::from(2), 30)?;
                assert!(value > &D::ZERO);
                assert_eq!(value, &out.round(&work.sqrt(&chi2)));
            }
        }
    }
    assert_eq!(g, replay);
    Ok(())
}

#[test]
fn dimension_one_scale_and_boundary_degrees() -> Test {
    let mut g = Pcg32::new(42, 54)?;
    let mut replay = g.clone();
    let scale: D = "1e-128".parse()?;
    let b = g.wishart_cholesky(1, &D::from(2), core::slice::from_ref(&scale), 48)?;
    let exponential = replay.exponential(&D::new(5, 1), 72)?;
    let chi = Context::new(72)?.sqrt(&exponential);
    assert_eq!(b, [Context::new(48)?.mul(&scale, &chi)]);
    assert_eq!(g, replay);
    // df is distinct from the lower bound only in low-order places.
    let lower = [D::ONE, D::ZERO, D::ZERO, D::ONE];
    let df: D = "1.0000000000000002".parse()?;
    let b = g.wishart_cholesky(2, &df, &lower, 8)?;
    assert!(b[3] > D::ZERO);
    assert!(b[3].adjusted() < -100_000);
    replay.advance(6);
    assert_eq!(g, replay);
    Ok(())
}

#[test]
fn late_cancellation_and_invalid_parameters_restore_stream() -> Test {
    let initial = Pcg32::new(42, 54)?;
    let mut g = initial.clone();
    let df = D::from(2);
    let lower = [D::ONE, D::ZERO, D::ZERO, D::ONE];
    assert_eq!(g.wishart_cholesky(0, &df, &[], 3), Err(Invalid));
    assert_eq!(g.wishart_cholesky(usize::MAX, &df, &[], 3), Err(Range));
    assert_eq!(g.wishart_cholesky(2, &df, &lower[..3], 3), Err(Invalid));
    let upper = [D::ONE, D::new(1, 99), D::ZERO, D::ONE];
    assert_eq!(g.wishart_cholesky(2, &df, &upper, 3), Err(Invalid));
    for p in [0, Context::MAX_PRECISION + 1, usize::MAX] {
        assert_eq!(g.wishart_cholesky(2, &df, &lower, p), Err(Range));
    }
    for (invalid, error) in [
        (D::NAN, NonFinite),
        (D::INFINITY, NonFinite),
        (D::ONE, Invalid),
        (-D::ONE, Invalid),
    ] {
        assert_eq!(g.wishart_cholesky(2, &invalid, &lower, 16), Err(error));
    }
    // Genuine arithmetic underflow on row 1 leaves the stream unchanged.
    let underflow_df: D = "1.0000000000000000000000002".parse()?;
    assert_eq!(g.wishart_cholesky(2, &underflow_df, &lower, 16), Err(Range));
    assert_eq!(g, initial);
    // Genuine overflow on row 1 leaves the stream unchanged.
    let max_scale = D::from_parts(false, 1u8.into(), numkit::MAX_EXPONENT)?;
    let overflow_lower = [D::ONE, D::ZERO, D::ZERO, max_scale];
    assert_eq!(
        g.wishart_cholesky(2, &D::from(100), &overflow_lower, 16),
        Err(Range)
    );
    assert_eq!(g, initial);

    // L[1,0] approximates −A[1,0]/A[0,0] to 100 digits. Directed refinement
    // resolves the cancellation using the same six raw words.
    let slope:D="-0.03267321194717603493357210237490394379725144121403270375689134596269888617194208857773136866177656953".parse()?;
    let lower = [D::ONE, D::ZERO, slope.clone(), D::ONE];
    let b = g.wishart_cholesky(2, &df, &lower, 34)?;
    assert!(b[0] > D::ZERO && b[3] > D::ZERO && b[1].is_zero());
    let mut replay = initial.clone();
    let chi0 = Context::new(200)?.sqrt(&replay.gamma(&D::ONE, &D::from(2), 200)?);
    let z10 = replay.normal(&D::ZERO, &D::ONE, 200)?;
    let _ = replay.gamma(&D::new(5, 1), &D::from(2), 40)?;
    assert_eq!(g, replay);
    let mut dot = numkit::DecimalDot::new();
    dot.add_product(&slope, &chi0)?;
    dot.add_product(&D::ONE, &z10)?;
    assert_eq!(b[2], dot.finish_round(&mut Context::new(34)?));
    Ok(())
}

#[test]
fn dimensions_degrees_and_scales_beyond_former_limits() -> Test {
    // Dimension 17 (one step past old d = 16) with identity factor.
    let d = 17usize;
    let mut lower = vec![D::ZERO; d * d];
    for i in 0..d {
        lower[i * d + i] = D::ONE;
    }
    let initial = Pcg32::new(11, 29)?;
    let mut g = initial.clone();
    let mut replay = initial.clone();
    let b = g.wishart_cholesky(d, &D::from(18), &lower, 6)?;
    let mut work = Context::new(30)?;
    let mut out = Context::new(6)?;
    for (i, row) in b.chunks_exact(d).enumerate() {
        for (j, value) in row.iter().enumerate() {
            if j > i {
                assert_eq!(value, &D::ZERO);
            } else if j < i {
                assert_eq!(value, &out.round(&replay.normal(&D::ZERO, &D::ONE, 30)?));
            } else {
                let shape = D::new(5 * (18 - i as i128), 1);
                let chi2 = replay.gamma(&shape, &D::from(2), 30)?;
                assert!(value > &D::ZERO);
                assert_eq!(value, &out.round(&work.sqrt(&chi2)));
            }
        }
    }
    assert_eq!(g, replay);

    // One step below old 10^-16 derived shape cutoff (shape = 5e-17).
    let lower2 = [D::ONE, D::ZERO, D::ZERO, D::ONE];
    let mut g = initial.clone();
    let df_below_old: D = "1.0000000000000001".parse()?;
    let b = g.wishart_cholesky(2, &df_below_old, &lower2, 8)?;
    assert!(b[0] > D::ZERO && b[3] > D::ZERO && b[1].is_zero());
    let mut expected = initial.clone();
    expected.advance(6);
    assert_eq!(g, expected);

    // One step above old df = 1_000_000 cutoff and 129-digit df + 1e-129 scale.
    let mut g = initial.clone();
    let b_large = g.wishart_cholesky(2, &D::from(1_000_001), &lower2, 12)?;
    assert!(b_large[0] > D::ZERO && b_large[3] > D::ZERO && b_large[1].is_zero());
    assert_eq!(g, expected);

    let wide_df: D = format!("2.{}", "0".repeat(128)).parse()?;
    let scale_129 = D::new(1, 129);
    let mut g = initial.clone();
    let b_wide = g.wishart_cholesky(1, &wide_df, core::slice::from_ref(&scale_129), 24)?;
    let mut replay = initial.clone();
    let exp_draw = replay.exponential(&D::new(5, 1), 60)?;
    let chi = Context::new(60)?.sqrt(&exp_draw);
    assert_eq!(b_wide, [Context::new(24)?.mul(&scale_129, &chi)]);
    assert_eq!(g, replay);
    Ok(())
}

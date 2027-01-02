//! Exact Kalman filters, singular innovations and resource limits.
#![cfg(feature = "stats")]

use numkit::{
    ConversionError::{DivisionByZero, Invalid},
    KalmanInnovation, Rational as R, RationalKalman as Filter,
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn int(n: i128) -> R {
    R::from_integer(n)
}

#[test]
fn constant_velocity_prediction_and_noisy_observation() -> Test {
    // Position and velocity, one time step plus a known velocity change.
    let mut f = Filter::new(&[0, 2].map(int), &[2, 1, 1, 1].map(int))?;
    f.predict(
        &[1, 1, 0, 1].map(int),
        &[0, -1].map(int),
        &[1, 0, 0, 0].map(int),
    )?;
    assert_eq!(f.mean(), &[2, 1].map(int));
    assert_eq!(f.covariance(), &[6, 2, 2, 1].map(int));
    let update = f.observe(&[1, 0].map(int), &int(6), &int(2))?;
    assert_eq!(
        update,
        KalmanInnovation {
            residual: int(4),
            variance: int(8),
            gain: vec![R::new(3, 4)?, R::new(1, 4)?]
        }
    );
    assert_eq!(f.mean(), &[5, 2].map(int));
    assert_eq!(
        f.covariance(),
        &[R::new(3, 2)?, R::new(1, 2)?, R::new(1, 2)?, R::new(1, 2)?]
    );
    // A sensor with a zero observation row contributes no information.
    let prior = f.clone();
    let update = f.observe(&[0, 0].map(int), &int(-2), &int(1))?;
    assert_eq!(update.gain, [0, 0].map(int));
    assert_eq!(f, prior);
    Ok(())
}

#[test]
fn noiseless_observations_and_duplicates() -> Test {
    let mut f = Filter::new(&[0, 0].map(int), &[1, 0, 0, 1].map(int))?;
    let h = [1, 1].map(int);
    let update = f.observe(&h, &int(8), &R::ZERO)?;
    assert_eq!(update.variance, int(2));
    assert_eq!(f.mean(), &[4, 4].map(int));
    let half = R::new(1, 2)?;
    assert_eq!(f.covariance(), &[half.clone(), -&half, -&half, half]);
    let prior = f.clone();
    for z in [8, 9] {
        assert_eq!(f.observe(&h, &int(z), &R::ZERO), Err(DivisionByZero));
        assert_eq!(f, prior);
    }
    f.observe(&[1, -1].map(int), &int(2), &R::ZERO)?;
    assert_eq!(f.mean(), &[5, 3].map(int));
    assert_eq!(f.covariance(), &[0; 4].map(int));
    Ok(())
}

#[test]
fn zero_pivots_and_indefinite_covariances() -> Test {
    let mean = [0; 3].map(int);
    // A zero first row and a positive, rank-one trailing block.
    let covariance = [0, 0, 0, 0, 4, -2, 0, -2, 1].map(int);
    let mut f = Filter::new(&mean, &covariance)?;
    let identity = [1, 0, 0, 0, 1, 0, 0, 0, 1].map(int);
    for q in [
        [-1, 0, 0, 0, 1, 0, 0, 0, 1],
        [1, 0, 1, 0, 1, 0, 0, 0, 1],
        [0, 0, 1, 0, 2, 0, 1, 0, 3],
        // Second pivot vanishes only after the first Schur complement.
        [1, 1, 1, 1, 1, 0, 1, 0, 1],
        [1, 0, 0, 0, 1, 2, 0, 2, 1],
    ] {
        let invalid = q.map(int);
        assert_eq!(Filter::new(&mean, &invalid), Err(Invalid));
        let prior = f.clone();
        assert_eq!(f.predict(&identity, &mean, &invalid), Err(Invalid));
        assert_eq!(f, prior);
    }
    f.predict(&identity, &mean, &covariance)?;
    assert_eq!(f.covariance(), &[0, 0, 0, 0, 8, -4, 0, -4, 2].map(int));
    Ok(())
}

#[test]
fn sequential_measurements_against_joint_information_solution() -> Test {
    // Solve a weighted least squares problem in information form using
    // the inverse of a two-by-two matrix. The prior is diagonal and the
    // two independent measurement rows are (1,2) and (2,-1).
    for p in 1..=3 {
        for q in 1..=3 {
            let prior = Filter::new(&[3, -1].map(int), &[p, 0, 0, q].map(int))?;
            for r in 1..=4 {
                for s in 1..=4 {
                    let x = int(-5);
                    let y = int(11);
                    let (ip, iq, ir, is) = (
                        R::ONE / int(p),
                        R::ONE / int(q),
                        R::ONE / int(r),
                        R::ONE / int(s),
                    );
                    let a = &ip + &ir + int(4) * &is;
                    let b = int(2) * (&ir - &is);
                    let c = &iq + int(4) * &ir + &is;
                    let d = int(3) * &ip + &x * &ir + int(2) * &y * &is;
                    let e = -&iq + int(2) * &x * &ir - &y * &is;
                    let det = &a * &c - &b * &b;
                    let expected = [(&c * &d - &b * &e) / &det, (&a * &e - &b * &d) / &det];
                    let covariance = [&c / &det, -&b / &det, -&b / &det, &a / &det];
                    let first = ([1, 2].map(int), x, int(r));
                    let second = ([2, -1].map(int), y, int(s));
                    for order in [[&first, &second], [&second, &first]] {
                        let mut f = prior.clone();
                        for (h, z, v) in order {
                            f.observe(h, z, v)?;
                        }
                        assert_eq!(f.mean(), &expected);
                        assert_eq!(f.covariance(), &covariance);
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn dimension_limits_and_invalid_updates() -> Test {
    let n = Filter::MAX_DIMENSION;
    assert_eq!(Filter::new(&[], &[]), Err(Invalid));
    assert_eq!(Filter::new(&[R::ONE], &[]), Err(Invalid));
    assert_eq!(Filter::new(&vec![R::ZERO; n + 1], &[]), Err(Invalid));
    let mut identity = vec![R::ZERO; n * n];
    for x in identity.iter_mut().step_by(n + 1) {
        *x = R::ONE;
    }
    let mean = vec![R::ZERO; n];
    let mut f = Filter::new(&mean, &identity)?;
    f.predict(&identity, &mean, &identity)?;
    let prior = f.clone();
    assert_eq!(f.predict(&mean, &mean, &identity), Err(Invalid));
    assert_eq!(f.predict(&identity, &[], &identity), Err(Invalid));
    assert_eq!(f.predict(&identity, &mean, &mean), Err(Invalid));
    assert_eq!(f.observe(&[], &R::ZERO, &R::ONE), Err(Invalid));
    assert_eq!(f.observe(&mean, &R::ZERO, &int(-1)), Err(Invalid));
    assert_eq!(f, prior);
    let update = f.observe(&vec![R::ONE; n], &R::ONE, &R::ONE)?;
    assert_eq!(update.variance, int(33));
    assert_eq!(update.gain, vec![R::new(2, 33)?; n]);
    Ok(())
}

#[test]
fn numerator_denominator_and_intermediate_budgets() -> Test {
    let bits = i32::try_from(Filter::MAX_COMPONENT_BITS)?;
    let last = int(2).checked_powi(bits - 1)?;
    let huge = int(2).checked_powi(bits)?;
    let tiny = huge.checked_recip()?;
    let wide = int(2).checked_powi(bits + 1000)?;
    let mut f = Filter::new(core::slice::from_ref(&wide), core::slice::from_ref(&tiny))?;
    f.predict(&[int(2)], &[-&wide], &[R::ZERO])?;
    assert_eq!(f.mean(), core::slice::from_ref(&wide));
    assert_eq!(f.covariance(), &[int(4) * &tiny]);

    // Components well above 4096 bits and intermediate cancellations remain exact.
    let mut f = Filter::new(core::slice::from_ref(&last), &[R::ONE])?;
    f.predict(&[int(2)], &[-&last], &[R::ZERO])?;
    assert_eq!(f.mean(), &[last]);
    let small = huge.checked_recip()?;
    let update = f.observe(core::slice::from_ref(&small), &R::ONE, &R::ONE)?;
    let p1 = int(4);
    let expected_s = &p1 * &small * &small + R::ONE;
    let expected_k = (&p1 * &small) / &expected_s;
    assert_eq!(update.variance, expected_s);
    assert_eq!(update.gain, [expected_k]);
    Ok(())
}

#[test]
fn twenty_dimensions_and_wide_components_match_matrix_equations() -> Test {
    let n = 20usize;
    let mu0: Vec<R> = (0..n)
        .map(|i| R::new(i as i128 - 9, 3))
        .collect::<Result<_, _>>()?;
    // Strictly diagonally dominant tridiagonal matrix: 4 on diagonal, 1 on sub/super-diagonal.
    let mut p0 = vec![R::ZERO; n * n];
    for i in 0..n {
        p0[i * n + i] = int(4);
        if i + 1 < n {
            p0[i * n + (i + 1)] = R::ONE;
            p0[(i + 1) * n + i] = R::ONE;
        }
    }
    let mut f = Filter::new(&mu0, &p0)?;

    // Upper bidiagonal transition F, offset b, diagonal process noise Q.
    let mut trans = vec![R::ZERO; n * n];
    for i in 0..n {
        trans[i * n + i] = R::ONE;
        if i + 1 < n {
            trans[i * n + (i + 1)] = R::new(1, 2)?;
        }
    }
    let offset: Vec<R> = (0..n)
        .map(|i| R::new(i as i128 + 1, 5))
        .collect::<Result<_, _>>()?;
    let mut q = vec![R::ZERO; n * n];
    for i in 0..n {
        q[i * n + i] = R::new(1, (i + 2) as u128)?;
    }

    // Independent matrix equations: mu1 = F * mu0 + b, P1 = F * P0 * F^T + Q.
    let mut mu1 = vec![R::ZERO; n];
    for i in 0..n {
        let mut s = offset[i].clone();
        for j in 0..n {
            s += &trans[i * n + j] * &mu0[j];
        }
        mu1[i] = s;
    }
    let mut fp = vec![R::ZERO; n * n];
    for i in 0..n {
        for j in 0..n {
            let mut s = R::ZERO;
            for k in 0..n {
                s += &trans[i * n + k] * &p0[k * n + j];
            }
            fp[i * n + j] = s;
        }
    }
    let mut p1 = vec![R::ZERO; n * n];
    for i in 0..n {
        for j in 0..n {
            let mut s = q[i * n + j].clone();
            for k in 0..n {
                s += &fp[i * n + k] * &trans[j * n + k];
            }
            p1[i * n + j] = s;
        }
    }
    f.predict(&trans, &offset, &q)?;
    assert_eq!(f.mean(), mu1.as_slice());
    assert_eq!(f.covariance(), p1.as_slice());

    // Observation with wide (> 4096-bit) measurement and noise.
    let h: Vec<R> = (0..n)
        .map(|i| R::new(1, (i + 1) as u128))
        .collect::<Result<_, _>>()?;
    let wide = int(2).checked_powi(5000)?;
    let z = &wide + R::new(3, 7)?;
    let r = int(2).checked_powi(-4500)?;

    let mut ph = vec![R::ZERO; n];
    for i in 0..n {
        for j in 0..n {
            ph[i] += &p1[i * n + j] * &h[j];
        }
    }
    let mut s = r.clone();
    let mut h_mu = R::ZERO;
    for i in 0..n {
        s += &h[i] * &ph[i];
        h_mu += &h[i] * &mu1[i];
    }
    let residual = &z - &h_mu;
    let gain: Vec<R> = ph.iter().map(|v| v / &s).collect();
    let mu2: Vec<R> = mu1
        .iter()
        .zip(&gain)
        .map(|(m, k)| m + k * &residual)
        .collect();
    let mut p2 = vec![R::ZERO; n * n];
    for i in 0..n {
        for j in 0..n {
            p2[i * n + j] = &p1[i * n + j] - &gain[i] * &ph[j];
        }
    }
    let update = f.observe(&h, &z, &r)?;
    assert_eq!(update.residual, residual);
    assert_eq!(update.variance, s);
    assert_eq!(update.gain, gain);
    assert_eq!(f.mean(), mu2.as_slice());
    assert_eq!(f.covariance(), p2.as_slice());
    Ok(())
}

#[test]
fn all_principal_minors_oracle() {
    // 27 diagonal triples in 0..=2 and 125 off-diagonal triples in
    // -2..=2. Check every principal minor independently of elimination.
    let mean = [0; 3].map(int);
    for diag in 0..27 {
        let (a, b, c) = (diag % 3, diag / 3 % 3, diag / 9);
        for cross in 0..125 {
            let (x, y, z) = (cross % 5 - 2, cross / 5 % 5 - 2, cross / 25 - 2);
            let matrix = [a, x, y, x, b, z, y, z, c];
            let det = a * b * c + 2 * x * y * z - a * z * z - b * y * y - c * x * x;
            let psd = a * b >= x * x && a * c >= y * y && b * c >= z * z && det >= 0;
            assert_eq!(
                Filter::new(&mean, &matrix.map(int)).is_ok(),
                psd,
                "{matrix:?}"
            );
        }
    }
}

#[test]
fn failure_in_the_last_state_component_is_atomic() -> Test {
    // Updates past the former component bit limit succeed, and singular
    // observations or invalid predictions retain the exact prior filter state.
    let last = int(2).checked_powi(i32::try_from(Filter::MAX_COMPONENT_BITS)? - 1)?;
    let mut f = Filter::new(&[R::ZERO, last.clone()], &[1; 4].map(int))?;
    f.observe(&[1, 0].map(int), &last, &R::ZERO)?;
    assert_eq!(f.mean(), &[last.clone(), &last + &last]);
    let prior = f.clone();
    assert_eq!(
        f.observe(&[1, 0].map(int), &int(1), &R::ZERO),
        Err(DivisionByZero)
    );
    assert_eq!(f, prior);
    assert_eq!(
        f.predict(
            &[1, 0, 0, 2].map(int),
            &[1, 0].map(int),
            &[1, 0, 0, -1].map(int)
        ),
        Err(Invalid)
    );
    assert_eq!(f, prior);
    Ok(())
}

//! Uniform time enclosures and independent coefficient witnesses.
use numkit::{
    Context, ConversionError, Decimal as D, MAX_EXPONENT,
    real::{
        Bounds, RealError,
        trajectory::{self, enclose_affine},
    },
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn point(n: i32) -> Result<Bounds, ConversionError> {
    Bounds::singleton(D::from(n))
}

fn span(a: i32, b: i32) -> Result<Bounds, ConversionError> {
    Bounds::new(D::from(a), D::from(b))
}

// Generated with python-flint, ctx.dps = 95. Each entry is
// (f(x) * 10**60).floor().unique_fmpz(), independently checking
// n / 10**60 < f(x) < (n+1) / 10**60 with Arb at the same precision.
// Rows x = 1/2, 1. Columns sin x, cos x, exp x, exp(-x).
const ARB: [[&str; 4]; 2] = [
    [
        "479425538604203000273287935215571388081803367940600675188616",
        "877582561890372716116281582603829651991645197109744052997610",
        "1648721270700128146848650787814163571653776100710148011575079",
        "606530659712633423603799534991180453441918135487186955682892",
    ],
    [
        "841470984807896506652502321630298999622563060798371065672751",
        "540302305868139717400936607442976603732310420617922227670097",
        "2718281828459045235360287471352662497757247093699959574966967",
        "367879441171442321595523770161460867445811131031767834507836",
    ],
];

fn witness(n: &str) -> Test<Bounds> {
    let lo: D = format!("{n}e-60").parse()?;
    Ok(Bounds::new(lo.clone(), lo + D::new(1, 60))?)
}

#[test]
fn uniform_translation_and_acceleration() -> Test {
    let zero = point(0)?;
    let r = enclose_affine(
        &[[zero.clone()]],
        &[span(-1, 3)?],
        &[span(1, 2)?],
        &span(-2, 1)?,
        1,
        12,
    )?;
    assert_eq!(r.state, [span(-5, 5)?]);
    assert_eq!((r.remainder, r.ratio), (D::ZERO, None));
    // With independent time products, the first component could have a
    // spurious negative lower endpoint. Squaring the time excludes it.
    let a = [[zero.clone(), point(100)?], [zero.clone(), zero.clone()]];
    let x = [zero.clone(), zero.clone()];
    let r = enclose_affine(&a, &[zero, point(1)?], &x, &span(-1, 2)?, 2, 16)?;
    assert_eq!(r.state, [span(0, 200)?, span(-1, 2)?]);
    // The omitted vector vanishes although ||S||/(m+2) = 50.
    assert_eq!((r.remainder, r.ratio), (D::ZERO, None));
    Ok(())
}

#[test]
fn signed_rotation_and_damped_forcing() -> Test {
    let zero = point(0)?;
    let a = [
        [zero.clone(), point(-1)?, zero.clone()],
        [point(1)?, zero.clone(), zero.clone()],
        [zero.clone(), zero.clone(), point(-1)?],
    ];
    let b = [zero.clone(), zero.clone(), point(1)?];
    let x = [point(1)?, zero.clone(), zero];
    // y(t) = (cos t, sin t, 1-exp(-t)).
    let whole = enclose_affine(&a, &b, &x, &span(-1, 1)?, 52, 32)?;
    for (i, t) in [D::new(5, 1), D::ONE].into_iter().enumerate() {
        for reverse in [false, true] {
            let time = if reverse { -&t } else { t.clone() };
            let sine = witness(ARB[i][0])?;
            let exponential = witness(ARB[i][if reverse { 2 } else { 3 }])?;
            let mut cx = Context::new(80)?;
            let exact = [
                witness(ARB[i][1])?,
                if reverse { sine.try_neg()? } else { sine },
                point(1)?.sub_with(&exponential, &mut cx)?,
            ];
            for p in [1, 16, 48] {
                let r = enclose_affine(&a, &b, &x, &Bounds::singleton(time.clone())?, 52, p)?;
                assert!(r.ratio.as_ref().is_some_and(|q| *q < D::ONE));
                assert!(r.remainder > D::ZERO && r.remainder < D::new(1, 68));
                for ((interval, path), expected) in r.state.iter().zip(&whole.state).zip(&exact) {
                    assert!(
                        interval.encloses(expected.clone()),
                        "{interval} misses {expected}"
                    );
                    assert!(path.encloses(expected.clone()));
                    assert!(interval.width_with(&mut cx)? <= D::new(2, p as i32 - 1));
                }
            }
        }
    }
    for (interval, initial) in whole.state.iter().zip(x) {
        assert!(interval.encloses(initial));
    }
    Ok(())
}

#[test]
fn independently_uncertain_coefficients_and_initial_data() -> Test {
    // y₂(t) = y₂(0); y₁(t) = x exp(at) + (k y₂ + b)(exp(at)−1)/a
    // with the continuous limit at a=0.
    let r = enclose_affine(
        &[[span(-1, 1)?, span(-3, 2)?], [point(0)?, point(0)?]],
        &[span(-1, 4)?, point(0)?],
        &[span(-2, 3)?, span(-1, 2)?],
        &span(-1, 1)?,
        34,
        18,
    )?;
    let mut cx = Context::new(80)?;
    for a in [-1, 0, 1] {
        for j in -2_i32..=2 {
            let z = a * j;
            let e = if z == 0 {
                point(1)?
            } else {
                let row = z.unsigned_abs() as usize - 1;
                witness(ARB[row][if z < 0 { 3 } else { 2 }])?
            };
            let integral = if a == 0 {
                Bounds::singleton(D::new(i128::from(j) * 5, 1))?
            } else {
                e.sub_with(&point(1)?, &mut cx)?
                    .div_with(&point(a)?, &mut cx)?
            };
            for k in [-3, 2] {
                for b in [-1, 4] {
                    for x in [-2, 3] {
                        for y in [-1, 2] {
                            let exact = e.mul_with(&point(x)?, &mut cx)?;
                            let exact =
                                integral.mul_add_with(&point(k * y + b)?, &exact, &mut cx)?;
                            assert!(r.state[0].encloses(exact));
                            assert!(r.state[1].contains(D::from(y)));
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn first_omitted_term_and_geometric_threshold() -> Test {
    let eval = |a: Bounds, m| {
        enclose_affine(
            &[[a]],
            &[Bounds::singleton(D::ZERO)?],
            &[Bounds::singleton(D::from(6))?],
            &Bounds::singleton(D::ONE)?,
            m,
            3,
        )
    };
    // m=2, first omitted term 1, ratio 1/4, remainder 4/3.
    let r = eval(point(1)?, 2)?;
    assert_eq!(r.ratio, Some(D::new(25, 2)));
    assert_eq!(r.remainder, D::new(134, 2));
    assert_eq!(r.state, [Bounds::new(D::new(136, 1), D::new(164, 1))?]);
    // m=0, first omitted 6, q=1/2.
    let r = eval(point(1)?, 0)?;
    assert_eq!((r.remainder, r.state), (D::from(12), [span(-6, 18)?]));
    assert_eq!(eval(point(4)?, 2), Err(RealError::Limit));
    assert_eq!(eval(point(-5)?, 2), Err(RealError::Limit));
    // Upward rounding to exactly one refuses the ratio even when
    // the mathematical value is just below the threshold.
    let near = Bounds::singleton(D::from(4) - D::new(1, 30))?;
    assert_eq!(eval(near, 2), Err(RealError::Limit));
    let hi = Bounds::singleton(D::new(399, 2))?;
    let r = eval(hi, 2)?;
    assert!(r.remainder > D::from(25000));
    assert!(r.ratio.is_some_and(|q| q < D::ONE));
    Ok(())
}

#[test]
fn row_sum_not_entry_maximum_and_dimension_bound() -> Test {
    let one = point(1)?;
    let zero = point(0)?;
    let a = [[one.clone(), one.clone()], [zero.clone(), zero.clone()]];
    let x = [one.clone(), one.clone()];
    // Every entry is below two, while the first row sum equals two.
    assert_eq!(
        enclose_affine(&a, &[zero.clone(), zero.clone()], &x, &one, 0, 16),
        Err(RealError::Limit)
    );
    let mut x: [Bounds; 8] = core::array::from_fn(|_| zero.clone());
    let b = x.clone();
    let mut a: [_; 8] = core::array::from_fn(|_| x.clone());
    for (i, row) in a.iter_mut().take(7).enumerate() {
        row[i + 1] = one.clone();
    }
    x[7] = point(5040)?;
    let r = enclose_affine(&a, &b, &x, &one, 7, 16)?;
    for (y, k) in r.state.iter().zip([1, 7, 42, 210, 840, 2520, 5040, 5040]) {
        assert_eq!(*y, point(k)?);
    }
    assert_eq!(r.remainder, D::ZERO);
    Ok(())
}

#[test]
fn extreme_scaling_and_underflow_keep_a_nonzero_upper_bound() -> Test {
    let one = point(1)?;
    let zero = point(0)?;
    let large = Bounds::singleton(format!("1e{MAX_EXPONENT}").parse()?)?;
    let small = Bounds::singleton(format!("1e-{MAX_EXPONENT}").parse()?)?;
    for (a, t) in [(&small, &large), (&large, &small)] {
        let r = enclose_affine(
            &[[a.clone()]],
            core::array::from_ref(&zero),
            core::array::from_ref(&one),
            t,
            52,
            24,
        )?;
        assert!(r.state[0].encloses(witness(ARB[1][2])?));
    }
    let r = enclose_affine(
        &[[zero.clone()]],
        core::array::from_ref(&small),
        core::array::from_ref(&zero),
        &small,
        1,
        8,
    )?;
    assert!(r.state[0].contains_zero() && *r.state[0].as_bounds().1 > D::ZERO);
    let err = enclose_affine(
        &[[large.clone()]],
        core::array::from_ref(&zero),
        core::array::from_ref(&one),
        &large,
        2,
        8,
    );
    assert_eq!(err, Err(RealError::Arithmetic(ConversionError::Range)));
    Ok(())
}

#[test]
fn zero_time_and_work_limits() -> Test {
    let zero = point(0)?;
    let x = Bounds::singleton(D::new(125, 2))?;
    let huge = Bounds::singleton("7".repeat(4097).parse()?)?;
    let f = |matrix: Bounds, m, p| {
        enclose_affine(
            &[[matrix]],
            core::array::from_ref(&zero),
            core::array::from_ref(&x),
            &zero,
            m,
            p,
        )
    };
    for (a, m, p) in [
        (point(1)?, 0, 0),
        (point(1)?, 0, trajectory::MAX_PRECISION + 1),
        (point(1)?, usize::MAX - 1, 1),
        (point(1)?, usize::MAX, 1),
    ] {
        assert_eq!(f(a, m, p), Err(RealError::Limit));
    }
    assert_eq!(&f(huge.clone(), 0, 513)?.state, core::array::from_ref(&x));
    let r = enclose_affine(
        &[[zero.clone()]],
        core::array::from_ref(&huge),
        core::array::from_ref(&zero),
        &point(1)?,
        1,
        4097,
    )?;
    assert_eq!(r.state, [huge]);
    let r = f(point(2)?, trajectory::MAX_ORDER, 1)?;
    assert_eq!(
        (r.state, r.remainder, r.ratio),
        ([span(1, 2)?], D::ZERO, None)
    );
    assert_eq!(
        enclose_affine(&[], &[], &[], &zero, 2, 8),
        Err(RealError::Limit)
    );
    Ok(())
}

#[test]
fn nine_and_twelve_coordinate_nilpotent_and_coupled_systems() -> Test {
    // 9 coordinates: nilpotent chain y'ᵢ = yᵢ₊₁ with y₈(0) = 40320 = 8!.
    let zero = point(0)?;
    let one = point(1)?;
    let mut x9: [Bounds; 9] = core::array::from_fn(|_| zero.clone());
    let b9 = x9.clone();
    let mut a9: [[Bounds; 9]; 9] = core::array::from_fn(|_| b9.clone());
    for (i, row) in a9.iter_mut().take(8).enumerate() {
        row[i + 1] = one.clone();
    }
    x9[8] = point(40320)?;
    let r9 = enclose_affine(&a9, &b9, &x9, &one, 8, 16)?;
    for (y, k) in r9
        .state
        .iter()
        .zip([1, 8, 56, 336, 1680, 6720, 20160, 40320, 40320])
    {
        assert_eq!(*y, point(k)?);
    }
    assert_eq!((r9.remainder, r9.ratio), (D::ZERO, None));

    // 12 coordinates: diagonal system y'ᵢ = yᵢ / 2, yᵢ(0) = 1 at t = 1.
    let half = Bounds::singleton(D::new(5, 1))?;
    let x12: [Bounds; 12] = core::array::from_fn(|_| one.clone());
    let b12: [Bounds; 12] = core::array::from_fn(|_| zero.clone());
    let a12: [[Bounds; 12]; 12] = core::array::from_fn(|i| {
        core::array::from_fn(|j| if i == j { half.clone() } else { zero.clone() })
    });
    let r12 = enclose_affine(&a12, &b12, &x12, &one, 40, 24)?;
    let exp_half = witness(ARB[0][2])?;
    assert!(r12.ratio.as_ref().is_some_and(|q| *q < D::ONE));
    for state in &r12.state {
        assert!(state.encloses(exp_half.clone()));
    }
    Ok(())
}

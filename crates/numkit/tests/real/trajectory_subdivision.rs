//! Step composition, accumulated tails and entire path bounds.
use numkit::{
    Context, ConversionError, Decimal as D, MAX_EXPONENT,
    real::{
        Bounds, RealError,
        trajectory::{Subdivision, enclose_affine, enclose_subdivided},
    },
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn point(n: i32) -> Result<Bounds, ConversionError> {
    Bounds::singleton(D::from(n))
}

fn span(a: i32, b: i32) -> Result<Bounds, ConversionError> {
    Bounds::new(D::from(a), D::from(b))
}

fn controls(steps: usize, order: usize) -> Subdivision {
    Subdivision {
        steps,
        order,
        precision: 24,
        include_path: true,
    }
}

// Adjacent decimal bounds n*10^-60 and (n+1)*10^-60 from python-flint
// at ctx.dps=96. Extract n as (x*10**60).floor().unique_fmpz().
fn arb(n: &str) -> Test<Bounds> {
    let low: D = format!("{n}e-60").parse()?;
    Ok(Bounds::new(low.clone(), low + D::new(1, 60))?)
}

#[test]
fn geometric_limit_recovers_on_shorter_segments() -> Test {
    let matrix = [[point(1)?]];
    let b = [point(0)?];
    let x = [point(1)?];
    let t = point(12)?;
    assert_eq!(
        enclose_affine(&matrix, &b, &x, &t, 8, 24),
        Err(RealError::Limit)
    );
    assert_eq!(
        enclose_subdivided(&matrix, &b, &x, &t, &controls(1, 8)),
        Err(RealError::Limit)
    );
    let r = enclose_subdivided(&matrix, &b, &x, &t, &controls(12, 8))?;
    let exact = arb("162754791419003920808005204898486783170209284478720770443556248138")?;
    let mut cx = Context::new(32)?;
    assert!(r.endpoint.state[0].encloses(exact.clone()));
    assert!(r.endpoint.state[0].width_with(&mut cx)? < D::from(10));
    let path = r.path.ok_or("missing path")?;
    assert!(path.state[0].encloses(exact));
    assert!(path.state[0].contains(D::ONE));
    assert!(path.accumulated_remainder >= r.endpoint.accumulated_remainder);
    Ok(())
}

#[test]
fn two_step_truncation_includes_propagated_error_once() -> Test {
    // y'=y, h=1, m=1. G=2. First box [5/4,11/4] from r=3/4.
    // Then r_local=(11/4)(3/4)=33/16. Total truncation bound
    // 2(3/4)+33/16=57/16. The exact linear-step composition gives 4.
    let r = enclose_subdivided(
        &[[point(1)?]],
        &[point(0)?],
        &[point(1)?],
        &point(2)?,
        &controls(2, 1),
    )?;
    let e = arb("7389056098930650227230427460575007813180315570551847324087127")?;
    assert!(r.endpoint.state[0].encloses(e.clone()));
    let delta = r.endpoint.accumulated_remainder;
    assert!(delta >= D::new(35625, 4) && &delta - D::new(35625, 4) < D::new(1, 20));
    assert!(&delta + D::from(4) >= *e.as_bounds().1);
    let (lo, hi) = r.endpoint.state[0].as_bounds();
    assert!((lo - D::new(4375, 4)).abs() < D::new(1, 20));
    assert!((hi - D::new(75625, 4)).abs() < D::new(1, 20));
    let path = r.path.ok_or("missing path")?;
    assert!(path.accumulated_remainder >= delta);
    assert!(path.state[0].encloses(r.endpoint.state[0].clone()));
    Ok(())
}

#[test]
fn path_sees_stationary_points_in_both_directions() -> Test {
    let a = [[point(0)?, point(-1)?], [point(1)?, point(0)?]];
    let b = [point(0)?, point(0)?];
    let x = [point(1)?, point(0)?];
    let cosine = arb("408082061813391986062267860927644957099299510316252822755279")?;
    let sine = arb("912945250727627654376099983845682301297932583708189956305128")?;
    for sign in [-1, 1] {
        let t = point(20 * sign)?;
        let expected = [
            cosine.clone(),
            if sign < 0 {
                sine.clone().try_neg()?
            } else {
                sine.clone()
            },
        ];
        let r = enclose_subdivided(&a, &b, &x, &t, &controls(20, 18))?;
        let endpoint_only = Subdivision {
            include_path: false,
            ..controls(20, 18)
        };
        let same = enclose_subdivided(&a, &b, &x, &t, &endpoint_only)?;
        assert_eq!(same.path, None);
        assert_eq!(same.endpoint, r.endpoint);
        let path = r.path.ok_or("missing path")?;
        for ((end, all), target) in r.endpoint.state.iter().zip(&path.state).zip(expected) {
            assert!(end.encloses(target));
            assert!(!end.contains(D::ONE));
            assert!(all.encloses(span(-1, 1)?));
        }
        assert!(r.endpoint.accumulated_remainder < D::new(1, 6));
    }
    Ok(())
}

#[test]
fn split_nonterminating_times_outward() -> Test {
    let opts = Subdivision {
        precision: 44,
        ..controls(3, 24)
    };
    let r = enclose_subdivided(
        &[[point(1)?]],
        &[point(0)?],
        &[point(1)?],
        &point(1)?,
        &opts,
    )?;
    assert!(r.endpoint.state[0].encloses(arb(
        "2718281828459045235360287471352662497757247093699959574966967"
    )?));
    assert!(r.endpoint.accumulated_remainder < D::new(1, 35));
    // Constant motion integrates exactly in the formal series even
    // when outward subdivision makes the final box nonsingleton.
    let r = enclose_subdivided(
        &[[point(0)?]],
        &[point(1)?],
        &[point(0)?],
        &point(1)?,
        &opts,
    )?;
    assert_eq!(r.endpoint.accumulated_remainder, D::ZERO);
    let (lo, hi) = r.endpoint.state[0].as_bounds();
    assert!(*lo < D::ONE && *hi > D::ONE);
    let path = r.path.ok_or("missing path")?;
    assert!(path.state[0].encloses(span(0, 1)?));
    assert_eq!(path.accumulated_remainder, D::ZERO);
    Ok(())
}

#[test]
fn uncertainty_across_zero_and_exact_nilpotent_composition() -> Test {
    let r = enclose_subdivided(
        &[[point(0)?]],
        &[span(-1, 2)?],
        &[point(1)?],
        &span(-3, 1)?,
        &controls(8, 1),
    )?;
    assert_eq!(r.endpoint.state, [span(-5, 4)?]);
    assert_eq!(r.path, Some(r.endpoint));
    let a = [[point(0)?, point(1)?], [point(0)?, point(0)?]];
    for sign in [-1, 1] {
        let r = enclose_subdivided(
            &a,
            &[point(0)?, point(1)?],
            &[point(0)?, point(0)?],
            &point(sign * 32)?,
            &controls(16, 2),
        )?;
        assert_eq!(r.endpoint.state, [point(512)?, point(32 * sign)?]);
        assert_eq!(r.endpoint.accumulated_remainder, D::ZERO);
        let path = r.path.ok_or("missing path")?;
        assert_eq!(
            path.state,
            [span(0, 512)?, point(0)?.hull(point(32 * sign)?)]
        );
        assert_eq!(path.accumulated_remainder, D::ZERO);
    }
    Ok(())
}

#[test]
fn zero_degree_and_extreme_stationary_equation() -> Test {
    let r = enclose_subdivided(
        &[[point(0)?]],
        &[point(1)?],
        &[point(1)?],
        &point(4)?,
        &controls(4, 0),
    )?;
    assert_eq!(r.endpoint.state, [span(-3, 5)?]);
    assert_eq!(r.endpoint.accumulated_remainder, D::from(4));
    // With zero accumulated tail there is no gain to apply, even
    // when its majorant would overflow at the second degree.
    let huge = Bounds::singleton(format!("1e{MAX_EXPONENT}").parse()?)?;
    let r = enclose_subdivided(
        &[[huge]],
        &[point(0)?],
        &[point(0)?],
        &point(2)?,
        &controls(2, 2),
    )?;
    assert_eq!(r.endpoint.state, [point(0)?]);
    assert_eq!(r.endpoint.accumulated_remainder, D::ZERO);
    Ok(())
}

#[test]
fn large_order_and_vector_count_preserve_the_exponential() -> Test {
    // Four degree-513 steps with path bounds use 4,112 vectors.
    let r = enclose_subdivided(
        &[[point(1)?]],
        &[point(0)?],
        &[point(1)?],
        &point(1)?,
        &controls(4, 513),
    )?;
    let (lo, hi) = r.endpoint.state[0].as_bounds();
    // Adjacent 60-place bounds from Python Decimal.exp at precision 95.
    let e = arb("2718281828459045235360287471352662497757247093699959574966967")?;
    assert!(r.endpoint.state[0].encloses(e));
    assert!(*lo > D::new(27_182_818, 7) && *hi < D::new(27_182_819, 7));
    Ok(())
}

#[test]
fn checked_term_count_includes_optional_path() -> Test {
    let x = [point(1)?];
    let a = [[point(1)?]];
    let b = [point(0)?];
    let t = point(0)?;
    let run = |opts: Subdivision| enclose_subdivided(&a, &b, &x, &t, &opts);
    assert_eq!(
        run(Subdivision {
            precision: Context::MAX_PRECISION - 31,
            ..controls(1, 0)
        }),
        Err(RealError::Limit)
    );
    for (steps, order) in [
        (0, 1),
        (usize::MAX, 1),
        (1, usize::MAX),
        (2, usize::MAX / 2),
        (1, usize::MAX / 2),
    ] {
        assert_eq!(run(controls(steps, order)), Err(RealError::Limit));
    }
    let endpoint = Subdivision {
        include_path: false,
        ..controls(1, usize::MAX / 2)
    };
    for opts in [controls(129, 16), endpoint] {
        let r = run(opts)?;
        assert_eq!(r.endpoint.state, x);
        assert_eq!(r.endpoint.accumulated_remainder, D::ZERO);
        assert_eq!(r.path.is_some(), opts.include_path);
    }
    Ok(())
}

#[test]
fn nine_and_ten_coordinate_subdivided_flows() -> Test {
    // 9 coordinates: independent y'ᵢ = yᵢ, yᵢ(0) = 1 over [0, 12] in 12 degree-8 steps.
    let zero = point(0)?;
    let one = point(1)?;
    let a9: [[Bounds; 9]; 9] = core::array::from_fn(|i| {
        core::array::from_fn(|j| if i == j { one.clone() } else { zero.clone() })
    });
    let b9: [Bounds; 9] = core::array::from_fn(|_| zero.clone());
    let x9: [Bounds; 9] = core::array::from_fn(|_| one.clone());
    let r9 = enclose_subdivided(&a9, &b9, &x9, &point(12)?, &controls(12, 8))?;
    let exact = arb("162754791419003920808005204898486783170209284478720770443556248138")?;
    let path9 = r9.path.ok_or("missing path")?;
    for (end, path) in r9.endpoint.state.iter().zip(&path9.state) {
        assert!(end.encloses(exact.clone()));
        assert!(path.encloses(exact.clone()));
        assert!(path.contains(D::ONE));
    }
    assert!(path9.accumulated_remainder >= r9.endpoint.accumulated_remainder);

    // 10 coordinates: constant forcing y'ᵢ = i + 1 over [0, 4] in 4 steps.
    let a10: [[Bounds; 10]; 10] = core::array::from_fn(|_| core::array::from_fn(|_| zero.clone()));
    let b10: [Bounds; 10] = core::array::from_fn(|i| point((i + 1) as i32).expect("pt"));
    let x10: [Bounds; 10] = core::array::from_fn(|_| zero.clone());
    let r10 = enclose_subdivided(&a10, &b10, &x10, &point(4)?, &controls(4, 1))?;
    let path10 = r10.path.ok_or("missing path")?;
    assert_eq!(r10.endpoint.accumulated_remainder, D::ZERO);
    for (i, (end, path)) in r10
        .endpoint
        .state
        .iter()
        .zip(&path10.state)
        .enumerate()
    {
        assert_eq!(*end, point(4 * (i + 1) as i32)?);
        assert_eq!(*path, span(0, 4 * (i + 1) as i32)?);
    }
    Ok(())
}

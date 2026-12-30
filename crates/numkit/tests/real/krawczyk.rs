//! Exact linear systems, analytic nonlinear examples and an Arb reference.
use numkit::{
    Context, ConversionError, Decimal, Rational,
    real::{
        Bounds, RealError, RealSet, SetImage,
        krawczyk::{
            Outcome::{Certified, Excluded, Unresolved},
            certify,
        },
    },
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn interval(a: &str, b: &str) -> Test<Bounds> {
    Ok(Bounds::new(a.parse()?, b.parse()?)?)
}

fn point(n: i32) -> Result<Bounds, ConversionError> {
    Bounds::singleton(Decimal::from(n))
}

#[test]
fn coupled_quadratic_image_and_norm() -> Test {
    // F = (x² − y − 1, x + y − 2). The exact defect has just one
    // nonzero column, [0.72 − 0.56x, 0.56x − 0.72]ᵀ.
    let a = Decimal::new(28, 2);
    let report = certify(
        &[interval("1.25", "1.35")?, interval("0.65", "0.75")?],
        &[Decimal::new(13, 1), Decimal::new(7, 1)],
        &[[a.clone(), a.clone()], [-a, Decimal::new(72, 2)]],
        20,
        |[x, y], mut cx| {
            let x = Bounds::singleton(x.clone())?;
            let y = Bounds::singleton(y.clone())?;
            Ok([
                x.square_with(&mut cx)?
                    .sub_with(&y, &mut cx)?
                    .sub_with(&point(1)?, &mut cx)?,
                x.add_with(&y, &mut cx)?.sub_with(&point(2)?, &mut cx)?,
            ])
        },
        |[x, _], mut cx| {
            Ok([
                [x.add_with(x, &mut cx)?, point(-1)?],
                [point(1)?, point(1)?],
            ])
        },
    )?;
    assert_eq!(report.defect_bound, Decimal::new(36, 3));
    assert!(report.image_in_box);
    assert_eq!(
        report.outcome,
        Certified([interval("1.301", "1.3046")?, interval("0.6954", "0.699")?])
    );
    Ok(())
}

#[test]
fn coupled_exponential_contains_independent_arb_bounds() -> Test {
    // F = (exp(−y) − x, x − y). Both root coordinates equal W(1).
    let reference = interval(
        "0.56714329040978387299996866221035554975381578718651250813513107922304579308668456",
        "0.56714329040978387299996866221035554975381578718651250813513107922304579308668457",
    )?;
    let r = Decimal::new(-64, 2);
    let inverse = [[r.clone(), Decimal::new(36, 2)], [r.clone(), r]];
    let mut domain = [interval("0", "1")?, interval("0", "1")?];
    let mut cx = Context::new(34)?;
    for _ in 0..8 {
        let (lo, hi) = domain[0].as_bounds();
        let m = cx.mean(&[lo.clone(), hi.clone()])?;
        let report = certify(
            &domain,
            &[m.clone(), m],
            &inverse,
            34,
            |[x, y], mut cx| {
                let x = Bounds::singleton(x.clone())?;
                let y = Bounds::singleton(y.clone())?;
                Ok([
                    y.clone()
                        .try_neg()?
                        .exp_with(&mut cx)?
                        .sub_with(&x, &mut cx)?,
                    x.sub_with(&y, &mut cx)?,
                ])
            },
            |[_, y], mut cx| {
                Ok([
                    [
                        point(-1)?,
                        y.clone().try_neg()?.exp_with(&mut cx)?.try_neg()?,
                    ],
                    [point(1)?, point(-1)?],
                ])
            },
        )?;
        let Certified(next) = report.outcome else {
            return Err("missing exponential certificate".into());
        };
        for component in &next {
            assert!(component.encloses(reference.clone()));
        }
        domain = next;
    }
    for component in domain {
        assert!(component.width_with(&mut cx)? < Decimal::new(1, 15));
    }
    Ok(())
}

#[test]
fn scalar_cosine_and_boundaries() -> Test {
    let domain = [interval("0", "1")?];
    let report = certify(
        &domain,
        &[Decimal::new(5, 1)],
        &[[Decimal::new(-6, 1)]],
        16,
        |[m], mut cx| {
            let m = Bounds::singleton(m.clone())?;
            let SetImage::Defined(c) = RealSet::from(m.clone()).cos_at(cx.precision())? else {
                return Err(RealError::Unresolved);
            };
            Ok([c.sub_with(&m, &mut cx)?])
        },
        |[x], mut cx| {
            let SetImage::Defined(s) = RealSet::from(x.clone()).sin_at(cx.precision())? else {
                return Err(RealError::Unresolved);
            };
            Ok([[s.try_neg()?.sub_with(&point(1)?, &mut cx)?]])
        },
    )?;
    let Certified([x]) = report.outcome else {
        return Err("missing cosine certificate".into());
    };
    assert!(x.contains("0.73908513321516064".parse()?));
    assert!(x.width_with(&mut Context::new(16)?)? < Decimal::new(41, 2));

    // f(x) = x − k at m = 0. The half step for k=2 gives K=[1,1.5]:
    // the intersection is a singleton, yet the actual root lies outside.
    let linear = |k: i32, r| {
        certify(
            &domain,
            &[Decimal::ZERO],
            &[[r]],
            16,
            |_, _| Ok([point(-k)?]),
            |_, _| Ok([[point(1)?]]),
        )
    };
    let touch = linear(2, Decimal::new(5, 1))?;
    assert_eq!(touch.defect_bound, Decimal::new(5, 1));
    assert!(!touch.image_in_box);
    assert_eq!(touch.outcome, Unresolved([point(1)?]));
    assert_eq!(linear(2, Decimal::ONE)?.outcome, Excluded);
    assert_eq!(linear(1, Decimal::ONE)?.outcome, Certified([point(1)?]));
    Ok(())
}

#[test]
fn singular_preconditioners_and_nonunique_systems_do_not_certify() -> Test {
    // R = 0 maps the box to itself, even for a nonzero constant.
    let unit = [interval("0", "1")?];
    let report = certify(
        &unit,
        &[Decimal::ZERO],
        &[[Decimal::ZERO]],
        8,
        |_, _| Ok([point(1)?]),
        |_, _| Ok([[point(0)?]]),
    )?;
    assert!(report.image_in_box);
    assert_eq!(report.defect_bound, Decimal::ONE);
    assert_eq!(report.outcome, Unresolved(unit));

    // F = ((x − y)/2, (y − x)/2). The entire diagonal consists of roots.
    // Each defect entry is just 1/2, but its row sums are one.
    let domain = [interval("-1", "1")?, interval("-1", "1")?];
    let half = Bounds::singleton(Decimal::new(5, 1))?;
    let minus = half.clone().try_neg()?;
    let report = certify(
        &domain,
        &[Decimal::ZERO, Decimal::ZERO],
        &[[Decimal::ONE, Decimal::ZERO], [Decimal::ZERO, Decimal::ONE]],
        8,
        |_, _| Ok([point(0)?, point(0)?]),
        |_, _| Ok([[half.clone(), minus.clone()], [minus, half]]),
    )?;
    assert!(report.image_in_box);
    assert_eq!(report.defect_bound, Decimal::ONE);
    assert_eq!(report.outcome, Unresolved(domain));
    Ok(())
}

#[test]
fn all_small_invertible_matrices_against_cramers_rule() -> Test {
    // F(x) = A x − [1, 1]ᵀ. The supplied inverse is rounded, but
    // membership and every reported enclosure are checked over Q.
    let domain = [interval("-1", "1")?, interval("-1", "1")?];
    let mut counts = [0, 0, 0];
    for mut code in 0..625 {
        let [a, b, c, d] = core::array::from_fn(|_| {
            let n = code % 5 - 2;
            code /= 5;
            n
        });
        let det = a * d - b * c;
        if det == 0 {
            continue;
        }
        let ratio = |n: i32| {
            Rational::from_integer(i128::from(n))
                .checked_div(&Rational::from_integer(i128::from(det)))
        };
        let root = [ratio(d - b)?, ratio(a - c)?];
        let inside = root
            .iter()
            .all(|z| z >= &-Rational::ONE && z <= &Rational::ONE);
        let rounded = |n: i32| -> Test<Decimal> { Ok(ratio(n)?.to_decimal(&mut Context::new(3)?)) };
        let report = certify(
            &domain,
            &[Decimal::ZERO, Decimal::ZERO],
            &[[rounded(d)?, rounded(-b)?], [rounded(-c)?, rounded(a)?]],
            8,
            |_, _| Ok([point(-1)?, point(-1)?]),
            |_, _| Ok([[point(a)?, point(b)?], [point(c)?, point(d)?]]),
        )?;
        let retained = match report.outcome {
            Excluded => {
                counts[0] += 1;
                assert!(!inside);
                continue;
            }
            Certified(x) => {
                counts[1] += 1;
                assert!(inside);
                assert!(report.image_in_box && report.defect_bound < Decimal::ONE);
                x
            }
            Unresolved(x) => {
                counts[2] += 1;
                x
            }
        };
        if inside {
            for (x, z) in retained.iter().zip(root) {
                let (lo, hi) = x.as_bounds();
                assert!(lo.to_rational()? <= z && z <= hi.to_rational()?);
            }
        }
    }
    assert!(counts.iter().all(|n| *n > 0), "{counts:?}");
    Ok(())
}

#[test]
fn bounds_work_and_callback_errors() -> Test {
    let empty = certify::<0>(&[], &[], &[], 8, |_, _| Ok([]), |_, _| Ok([]));
    assert_eq!(empty, Err(RealError::Limit));
    let domain = [interval("0", "1")?];
    let run = |m, r, p| {
        certify(
            &domain,
            &[m],
            &[[r]],
            p,
            |_, _| Err(RealError::Unresolved),
            |_, _| Err(RealError::Domain),
        )
    };
    for p in [0, Context::MAX_PRECISION + 1, usize::MAX] {
        assert_eq!(run(Decimal::ZERO, Decimal::ONE, p), Err(RealError::Limit));
    }
    #[cfg(target_pointer_width = "64")]
    assert_eq!(
        run(Decimal::ZERO, Decimal::ONE, Context::MAX_PRECISION),
        Err(RealError::Limit)
    );
    for (m, r, err) in [
        (Decimal::NAN, Decimal::ONE, ConversionError::NonFinite),
        (Decimal::ZERO, Decimal::INFINITY, ConversionError::NonFinite),
        (Decimal::from(2), Decimal::ONE, ConversionError::Invalid),
    ] {
        assert_eq!(run(m, r, 10), Err(RealError::Arithmetic(err)));
    }
    assert_eq!(
        run(Decimal::ZERO, Decimal::ONE, 10),
        Err(RealError::Unresolved)
    );
    Ok(())
}

#[test]
fn rounding_cannot_turn_a_unit_upper_bound_into_a_certificate() -> Test {
    let domain = [interval("-1", "1")?];
    // F(x) = 0.001 x. R = 1 gives a contraction bound 0.999.
    // At two significant digits its outward upper bound reaches 1.
    let derivative = Bounds::singleton(Decimal::new(1, 3))?;
    let run = |p| {
        certify(
            &domain,
            &[Decimal::ZERO],
            &[[Decimal::ONE]],
            p,
            |_, _| Ok([point(0)?]),
            |_, _| Ok([[derivative.clone()]]),
        )
    };
    let coarse = run(2)?;
    assert_eq!(coarse.defect_bound, Decimal::ONE);
    assert!(coarse.image_in_box);
    assert_eq!(coarse.outcome, Unresolved(domain.clone()));
    let fine = run(3)?;
    assert_eq!(fine.defect_bound, Decimal::new(999, 3));
    assert_eq!(fine.outcome, Certified([interval("-0.999", "0.999")?]));

    // A derivative enclosure spanning zero covers the stationary point
    // of F(x)=x². Both signed endpoint magnitudes matter for the norm.
    let slope = interval("-2", "2")?;
    let ambiguous = certify(
        &domain,
        &[Decimal::ZERO],
        &[[Decimal::ONE]],
        8,
        |_, _| Ok([point(0)?]),
        |_, _| Ok([[slope]]),
    )?;
    assert_eq!(ambiguous.defect_bound, Decimal::from(3));
    assert_eq!(ambiguous.outcome, Unresolved(domain.clone()));

    let huge = Bounds::singleton("1e999999999999999999".parse()?)?;
    let overflow = certify(
        &domain,
        &[Decimal::ZERO],
        &[[Decimal::from(10)]],
        8,
        |_, _| Ok([huge]),
        |_, _| Ok([[point(0)?]]),
    );
    assert_eq!(overflow, Err(RealError::Arithmetic(ConversionError::Range)));
    Ok(())
}

#[test]
fn eight_coordinate_permutation_uses_every_column() -> Test {
    // F_i(x) = x_(i+1) − i with cyclic indices. R is the inverse permutation.
    let span = interval("0", "7")?;
    let domain = core::array::from_fn::<_, 8, _>(|_| span.clone());
    let inverse = core::array::from_fn(|i| {
        core::array::from_fn(|j| {
            if i == (j + 1) % 8 {
                Decimal::ONE
            } else {
                Decimal::ZERO
            }
        })
    });
    let zero = point(0)?;
    let one = point(1)?;
    let jac = core::array::from_fn(|i| {
        core::array::from_fn(|j| {
            if j == (i + 1) % 8 {
                one.clone()
            } else {
                zero.clone()
            }
        })
    });
    let values = [
        point(0)?,
        point(-1)?,
        point(-2)?,
        point(-3)?,
        point(-4)?,
        point(-5)?,
        point(-6)?,
        point(-7)?,
    ];
    let report = certify(
        &domain,
        &[const { Decimal::ZERO }; 8],
        &inverse,
        1,
        |_, _| Ok(values),
        |_, _| Ok(jac),
    )?;
    assert_eq!(report.defect_bound, Decimal::ZERO);
    let Certified(root) = report.outcome else {
        return Err("missing permutation certificate".into());
    };
    for (j, entry) in root.iter().enumerate() {
        assert_eq!(entry, &point(((j + 7) % 8) as i32)?);
    }
    Ok(())
}

#[test]
fn beyond_old_dimension_and_precision_limits() -> Test {
    // 12-coordinate (> 8) cyclic permutation: F_i(x) = x_{(i+1)%12} - i.
    const N: usize = 12;
    let span = interval("0", "11")?;
    let domain = core::array::from_fn::<_, N, _>(|_| span.clone());
    let inverse = core::array::from_fn(|i| {
        core::array::from_fn(|j| {
            if i == (j + 1) % N {
                Decimal::ONE
            } else {
                Decimal::ZERO
            }
        })
    });
    let zero = point(0)?;
    let one = point(1)?;
    let jac = core::array::from_fn(|i| {
        core::array::from_fn(|j| {
            if j == (i + 1) % N {
                one.clone()
            } else {
                zero.clone()
            }
        })
    });
    let values: [_; N] = core::array::from_fn(|i| point(-(i as i32)));
    let mut vals_vec = Vec::with_capacity(N);
    for v in values {
        vals_vec.push(v?);
    }
    let values: [Bounds; N] = vals_vec
        .try_into()
        .map_err(|_| "unexpected value vector length")?;
    let report = certify(
        &domain,
        &[const { Decimal::ZERO }; N],
        &inverse,
        8,
        |_, _| Ok(values),
        |_, _| Ok(jac),
    )?;
    assert_eq!(report.defect_bound, Decimal::ZERO);
    let Certified(root) = report.outcome else {
        return Err("missing 12-coordinate certificate".into());
    };
    for (j, entry) in root.iter().enumerate() {
        assert_eq!(entry, &point(((j + N - 1) % N) as i32)?);
    }

    // 4,200 significant digits (> 4,096): F(x) = 3x - 1 on [0, 1], exact root 1/3.
    let mut hi_cx = Context::new(4200)?;
    let inv3 = hi_cx.div(&Decimal::ONE, &Decimal::from(3));
    let report = certify(
        &[interval("0", "1")?],
        &[Decimal::ZERO],
        &[[inv3]],
        4200,
        |_, _| Ok([point(-1)?]),
        |_, _| Ok([[point(3)?]]),
    )?;
    assert!(report.image_in_box);
    assert!(report.defect_bound < Decimal::new(1, 4195));
    let Certified([x]) = report.outcome else {
        return Err("missing 4200-digit certificate".into());
    };
    let (lo, hi) = x.as_bounds();
    assert!(lo * Decimal::from(3) <= Decimal::ONE && Decimal::ONE <= hi * Decimal::from(3));
    assert!(x.width_with(&mut hi_cx)? < Decimal::new(1, 4195));
    Ok(())
}

#[test]
fn invalid_precision_on_large_box_is_rejected_before_workspace_or_callbacks() -> Test {
    // Keep the input matrix on the heap. Rejecting invalid precision before
    // entering the solver avoids allocating any workspace or invoking callbacks.
    const N: usize = 256;
    let domain = vec![point(0)?; N];
    let point = vec![Decimal::ZERO; N];
    let matrix = vec![[const { Decimal::ZERO }; N]; N];
    let called = core::cell::Cell::new(false);
    let result = certify::<N>(
        domain.as_slice().try_into()?,
        point.as_slice().try_into()?,
        matrix.as_slice().try_into()?,
        0,
        |_, _| {
            called.set(true);
            Err(RealError::Domain)
        },
        |_, _| {
            called.set(true);
            Err(RealError::Domain)
        },
    );
    assert_eq!(result, Err(RealError::Limit));
    assert!(!called.get());
    Ok(())
}

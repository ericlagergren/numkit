//! Residual, budget and linearization checks for square systems.
#![cfg(feature = "alloc")]
use numkit::{
    Context, ConversionError, Decimal as D, Rounding, Status,
    nonlinear::{Options, Stop},
};

type Test = Result<(), ConversionError>;
fn controls() -> Options {
    Options {
        precision: 48,
        tolerance: D::new(1, 38),
        max_iterations: 50,
        max_halvings: 16,
    }
}

fn circle(cx: &mut Context, [x, y]: &[D; 2]) -> Result<[D; 2], ConversionError> {
    let squared = cx.mul_add_mul(x, x, y, y);
    Ok([cx.sub(&squared, &D::ONE), cx.sub(x, y)])
}

fn derivative(cx: &mut Context, [x, y]: &[D; 2]) -> Result<[[D; 2]; 2], ConversionError> {
    Ok([[cx.add(x, x), cx.add(y, y)], [D::ONE, -D::ONE]])
}

#[test]
fn two_methods_and_exact_residuals() -> Test {
    let cfg = controls();
    let start = [D::from(2), D::ONE];
    let newton = cfg.newton(start.clone(), circle, derivative)?;
    let broyden = cfg.broyden(start, [[D::from(4), D::from(2)], [D::ONE, -D::ONE]], circle)?;
    assert_eq!(newton.jacobians, newton.iterations);
    assert_eq!(broyden.jacobians, 0);
    for result in [newton, broyden] {
        assert!(
            matches!(result.stop, Stop::Tolerance | Stop::Zero),
            "{result:?}"
        );
        let [x, y] = &result.point;
        assert!(x > &D::ZERO && y > &D::ZERO);
        assert!((x * x + y * y - D::ONE).abs() < D::new(2, 38));
        assert!((x - y).abs() < D::new(2, 38));
        assert_eq!(
            result.residual,
            circle(
                &mut Context::new(48).map_err(|_| ConversionError::Range)?,
                &result.point
            )?
        );
    }
    Ok(())
}

#[test]
fn jacobian_pivot_and_exact_secant_update() -> Test {
    let cfg = controls();
    // The system starts with a zero first pivot.
    let r = cfg.newton(
        [D::ZERO, D::ZERO],
        |_, [x, y]| Ok([y - D::from(3), x + x + y - D::from(7)]),
        |_, _| Ok([[D::ZERO, D::ONE], [D::from(2), D::ONE]]),
    )?;
    assert_eq!(r.stop, Stop::Zero);
    assert_eq!(r.point, [D::from(2), D::from(3)]);
    assert_eq!((r.evaluations, r.iterations, r.jacobians), (2, 1, 1));

    // The initial linear model has slope 4, the exact slope is 2.
    // With the rank-one update, 0 -> 1 -> 2. A fixed model gives 1.5.
    let r = cfg.broyden([D::ZERO], [[D::from(4)]], |_, [x]| Ok([x + x - D::from(4)]))?;
    assert_eq!(r.point, [D::from(2)]);
    assert_eq!(r.stop, Stop::Zero);
    assert_eq!(r.iterations, 2);
    Ok(())
}

#[test]
fn backtracking_and_fresh_callbacks() -> Test {
    let cfg = Options {
        max_iterations: 1,
        ..controls()
    };
    let mut seen = Vec::new();
    let check = |cx: &mut Context| {
        assert_eq!(cx.precision(), 48);
        assert_eq!(cx.status(), Status::EMPTY);
        assert_eq!(cx.rounding, Rounding::HalfEven);
        cx.rounding = Rounding::Floor;
        cx.raise(Status::INEXACT);
    };
    // The derivative supplied is deliberately too small. The first
    // two proposals fail to reduce the residual. The third is a zero.
    let r = cfg.newton(
        [D::ZERO],
        |cx, [x]| {
            check(cx);
            seen.push(x.clone());
            Ok([x - D::ONE])
        },
        |cx, _| {
            check(cx);
            Ok([[D::new(25, 2)]])
        },
    )?;
    assert_eq!(seen, [D::ZERO, D::from(4), D::from(2), D::ONE]);
    assert_eq!(r.evaluations, 4);
    assert_eq!(r.stop, Stop::Zero);
    let cfg = Options {
        max_halvings: 1,
        ..cfg
    };
    let r = cfg.broyden([D::ZERO], [[D::new(25, 2)]], |_, [x]| Ok([x - D::ONE]))?;
    assert_eq!(r.stop, Stop::NoDecrease);
    assert_eq!(r.point, [D::ZERO]);
    assert_eq!(r.residual, [-D::ONE]);
    assert_eq!(r.iterations, 0);
    assert_eq!(r.evaluations, 3);
    Ok(())
}

#[test]
fn budgets_singular_and_resolution() -> Test {
    let cfg = Options {
        max_iterations: 0,
        ..controls()
    };
    let r = cfg.newton(
        [D::ONE],
        |_, x| Ok(x.clone()),
        |_, _| Err(ConversionError::Invalid),
    )?;
    assert_eq!(r.stop, Stop::Limit);
    assert_eq!(r.evaluations, 1);
    assert_eq!(r.jacobians, 0);
    let cfg = controls();
    let r = cfg.broyden(
        [D::ONE, D::ONE],
        [[D::ONE, D::ONE], [D::from(2), D::from(2)]],
        circle,
    )?;
    assert_eq!(r.stop, Stop::Singular);
    assert_eq!(r.iterations, 0);
    let cfg = Options {
        precision: 3,
        tolerance: D::ZERO,
        ..cfg
    };
    let r = cfg.broyden([D::ONE], [[D::ONE]], |_, [x]| Ok([x - D::new(10001, 4)]))?;
    assert_eq!(r.stop, Stop::Resolution);
    assert_eq!(r.evaluations, 1);
    assert_eq!(r.point, [D::ONE]);
    assert_eq!(r.residual, [D::new(-1, 4)]);
    Ok(())
}

#[test]
fn invalid_input_and_callback_errors() {
    use ConversionError::{DivisionByZero, Invalid, NonFinite, Range};
    assert_eq!(
        controls().broyden([], [], |_, _| Err(DivisionByZero)),
        Err(Invalid)
    );
    for (precision, max_halvings, tolerance, err) in [
        (0, 0, D::ZERO, Range),
        (4097, 0, D::ZERO, Range),
        (20, 65, D::ZERO, Range),
        (20, 4, -D::ONE, Invalid),
        (20, 4, -D::INFINITY, NonFinite),
    ] {
        let cfg = Options {
            precision,
            max_halvings,
            tolerance,
            ..controls()
        };
        assert_eq!(
            cfg.broyden([D::ZERO], [[D::ONE]], |_, _| Err(DivisionByZero)),
            Err(err)
        );
    }
    let cfg = controls();
    assert_eq!(
        cfg.broyden([D::ZERO], [[D::NAN]], |_, _| Err(Invalid)),
        Err(NonFinite)
    );
    assert_eq!(
        cfg.newton([D::ONE], |_, x| Ok(x.clone()), |_, _| Ok([[D::INFINITY]])),
        Err(NonFinite)
    );
    assert_eq!(
        cfg.broyden([D::ZERO], [[D::ONE]], |_, _| Ok([D::NAN])),
        Err(NonFinite)
    );
    assert_eq!(
        cfg.broyden([D::ONE], [[D::ONE]], |_, [x]| {
            if x.is_zero() {
                Err(DivisionByZero)
            } else {
                Ok([x.clone()])
            }
        }),
        Err(DivisionByZero)
    );
}

#[test]
fn update_after_a_shortened_step_and_largest_order() -> Test {
    // The full step overshoots and the half-step reduces the residual. The
    // secant update then reaches 1 with the actual displacement.
    let r = controls().broyden([D::ZERO], [[D::new(4, 1)]], |_, [x]| Ok([x - D::ONE]))?;
    assert_eq!(r.stop, Stop::Zero);
    assert_eq!(r.iterations, 2);
    assert_eq!(r.evaluations, 4);
    let mut a = [const { [const { D::ZERO }; 16] }; 16];
    for (i, row) in a.iter_mut().enumerate() {
        row[15 - i] = D::ONE;
    }
    let start = core::array::from_fn(D::from);
    let r = controls().broyden(start, a, |_, x| {
        let mut f = x.clone();
        f.reverse();
        Ok(f)
    })?;
    assert_eq!(r.stop, Stop::Zero);
    assert_eq!(r.iterations, 1);
    assert_eq!(r.point, [const { D::ZERO }; 16]);
    let bad = controls().broyden(
        [const { D::ZERO }; 17],
        [const { [const { D::ZERO }; 17] }; 17],
        |_, _| Err(ConversionError::Invalid),
    );
    assert_eq!(bad, Err(ConversionError::Range));
    Ok(())
}

#[test]
fn one_digit_backtracking_keeps_the_exact_halves() -> Test {
    let cfg = Options {
        precision: 1,
        max_iterations: 1,
        max_halvings: 2,
        tolerance: D::ZERO,
    };
    // At one digit the factor 1/4 rounds to 0.2. Preserve it through
    // the fused trial calculation so the third trial lands on 1.
    let r = cfg.newton(
        [D::ZERO],
        |cx, [x]| Ok([cx.sub(x, &D::ONE)]),
        |_, _| Ok([[D::new(25, 2)]]),
    )?;
    assert_eq!(r.point, [D::ONE]);
    assert_eq!(r.stop, Stop::Zero);
    assert_eq!(r.evaluations, 4);
    Ok(())
}

#[test]
fn oversized_newton_rejects_before_allocating_a_jacobian() {
    let result = controls().newton(
        [const { D::ZERO }; 512],
        |_, _| Err(ConversionError::Invalid),
        |_, _| Err(ConversionError::Invalid),
    );
    assert_eq!(result, Err(ConversionError::Range));
}

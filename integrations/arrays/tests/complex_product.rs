//! Exact Gaussian rational corners, final rounding and matrix views.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]

use numkit::{
    Ball, Complex, Context, ConversionError, Decimal as D, Interval, Rational as Q, Rounding,
    Status,
};
use numkit_arrays::ComplexBoxDot;

type Bounds = Complex<Interval<D>>;
type Balls = Complex<Ball<D>>;

// Each endpoint is expressed in hundredths.
#[derive(Clone, Copy)]
struct Axis(i128, i128);

impl Axis {
    fn interval(self) -> Interval<D> {
        Interval::new(D::new(self.0, 2), D::new(self.1, 2)).unwrap()
    }

    fn ball(self) -> Ball<D> {
        Ball::new(
            D::new(5 * (self.0 + self.1), 3),
            D::new(5 * (self.1 - self.0), 3),
        )
        .unwrap()
    }

    fn points(self) -> [Q; 2] {
        [Q::new(self.0, 100).unwrap(), Q::new(self.1, 100).unwrap()]
    }
}

#[derive(Clone, Copy)]
struct Rect(Axis, Axis);

impl Rect {
    fn bounds(self) -> Bounds {
        Complex::new(self.0.interval(), self.1.interval())
    }

    fn balls(self) -> Balls {
        Complex::new(self.0.ball(), self.1.ball())
    }

    fn products(self, other: Self) -> Vec<Complex<Q>> {
        let mut values = Vec::new();
        for a in self.0.points() {
            for b in self.1.points() {
                for c in other.0.points() {
                    for d in other.1.points() {
                        values.push(Complex::new(&a * &c - &b * &d, &a * &d + &b * &c));
                    }
                }
            }
        }
        values
    }
}

fn verify_axis(sum: &ComplexBoxDot, imaginary: bool, lo: &Q, hi: &Q) {
    let axis = |z: Bounds| if imaginary { z.im } else { z.re };
    let mut work = Context::UNLIMITED;
    let exact = axis(sum.finish_bounds(&mut work).unwrap());
    let (a, b) = exact.as_bounds();
    assert_eq!(&a.to_rational().unwrap(), lo);
    assert_eq!(&b.to_rational().unwrap(), hi);
    let mut cx = Context::new(2).unwrap().with_rounding(Rounding::Down);
    let rounded = axis(sum.finish_bounds(&mut cx).unwrap());
    let (a, b) = rounded.as_bounds();
    assert_eq!(a, &lo.to_decimal(&mut cx.with_rounding(Rounding::Floor)));
    assert_eq!(b, &hi.to_decimal(&mut cx.with_rounding(Rounding::Ceiling)));
    let balls = sum.finish_balls(&mut cx).unwrap();
    let ball = if imaginary { balls.im } else { balls.re };
    let center = ball.center().to_rational().unwrap();
    let radius = ball.radius().to_rational().unwrap();
    assert!(&center - &radius <= *lo && &center + &radius >= *hi);
    assert_eq!(cx.rounding, Rounding::Down);
}

#[test]
fn two_product_hulls_match_every_corner() {
    let mut seed = 973_u64;
    let mut axis = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let lo = ((seed >> 32) % 801) as i128 - 500;
        Axis(lo, lo + (seed % 451) as i128)
    };
    for _ in 0..64 {
        let [a, b, c, d] = core::array::from_fn(|_| Rect(axis(), axis()));
        let left = a.products(b);
        let right = c.products(d);
        let mut re = Vec::new();
        let mut im = Vec::new();
        for z in &left {
            for w in &right {
                re.push(&z.re + &w.re);
                im.push(&z.im + &w.im);
            }
        }
        let mut sum = ComplexBoxDot::default();
        sum.add_product(&a.bounds(), &b.bounds()).unwrap();
        sum.add_ball_product(&c.balls(), &d.balls()).unwrap();
        #[cfg(feature = "ndarray")]
        {
            use ndarray::arr2;
            use numkit_arrays::VerifiedComplexMatMul;
            let mut cx = Context::new(2).unwrap();
            let row = arr2(&[[a.bounds(), c.bounds()]]);
            let col = arr2(&[[b.bounds()], [d.bounds()]]);
            let product = row.verified_complex_matmul(&col, &mut cx).unwrap();
            assert_eq!(product[(0, 0)], sum.finish_bounds(&mut cx).unwrap());
        }
        #[cfg(feature = "nalgebra")]
        {
            use nalgebra::{RowVector2, Vector2};
            use numkit_arrays::VerifiedComplexMatMul;
            let mut cx = Context::new(2).unwrap();
            let row = RowVector2::new(a.balls(), c.balls());
            let col = Vector2::new(b.balls(), d.balls());
            let product = row.verified_complex_matmul(&col, &mut cx).unwrap();
            assert_eq!(product[(0, 0)], sum.finish_balls(&mut cx).unwrap());
        }
        for (imaginary, values) in [(false, re), (true, im)] {
            verify_axis(
                &sum,
                imaginary,
                values.iter().min().unwrap(),
                values.iter().max().unwrap(),
            );
        }
    }
}

fn point(re: D, im: D) -> Bounds {
    Complex::new(
        Interval::singleton(re).unwrap(),
        Interval::singleton(im).unwrap(),
    )
}

fn z(re: i128, im: i128) -> Bounds {
    point(D::new(re, 0), D::new(im, 0))
}

#[test]
fn independent_draws_extreme_cancellation_and_empty_sum() {
    let mut sum = ComplexBoxDot::default();
    let mut cx = Context::new(2).unwrap().with_exponents(-1, 1).unwrap();
    assert_eq!(sum.finish_bounds(&mut cx).unwrap(), z(0, 0));
    assert!(sum.finish_balls(&mut cx).unwrap().contains_zero());
    let huge = D::new(1, -4096);
    let a = point(huge.clone(), huge.clone());
    sum.add_product(&a, &a).unwrap();
    assert_eq!(sum.finish_bounds(&mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::OVERFLOW));
    sum.add_product(&z(1, 0), &z(1, 0)).unwrap();
    sum.add_product(&point(-&huge, -&huge), &a).unwrap();
    cx.clear_status();
    assert_eq!(sum.finish_bounds(&mut cx).unwrap(), z(1, 0));
    assert!(sum.finish_balls(&mut cx).unwrap().re.is_singleton());
    assert!(!cx.status().contains(Status::INEXACT));
    let s = Rect(Axis(-100, 100), Axis(0, 0)).bounds();
    let mut sum = ComplexBoxDot::default();
    sum.add_product(&s, &s).unwrap();
    assert_eq!(sum.finish_bounds(&mut cx).unwrap(), s);
    let mut sparse = ComplexBoxDot::default();
    let huge = D::from_parts(false, 1u8.into(), 1_000_000_000_000).unwrap();
    let tiny = D::from_parts(false, 1u8.into(), -1_000_000_000_000).unwrap();
    sparse
        .add_product(&point(huge.clone(), tiny.clone()), &z(1, 0))
        .unwrap();
    sparse.add_product(&z(0, 0), &z(1, 0)).unwrap();
    let mut wide_cx = Context::new(8).unwrap();
    assert_eq!(
        sparse.finish_bounds(&mut wide_cx).unwrap(),
        point(huge.clone(), tiny.clone())
    );
    let balls = sparse.finish_balls(&mut wide_cx).unwrap();
    assert_eq!(balls.re.center(), &huge);
    assert_eq!(balls.im.center(), &tiny);
    assert!(balls.re.is_singleton());
    assert!(balls.im.is_singleton());
}

#[test]
fn signed_underflow_and_transactional_limits() {
    let mut sum = ComplexBoxDot::default();
    let extreme_zero = "0E-999999999999999999".parse().unwrap();
    sum.add_product(&point(D::new(1, 10), extreme_zero), &z(1, -1))
        .unwrap();
    let mut cx = Context::new(2)
        .unwrap()
        .with_exponents(-1, 1)
        .unwrap()
        .with_rounding(Rounding::Up)
        .with_traps(Status::INEXACT);
    cx.raise(Status::DIVISION_BY_ZERO);
    let bounds = sum.finish_bounds(&mut cx).unwrap();
    assert_eq!(bounds.re.as_bounds(), (&D::ZERO, &D::new(1, 2)));
    assert_eq!(bounds.im.as_bounds(), (&D::new(-1, 2), &D::ZERO));
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert!(
        cx.status()
            .contains(Status::DIVISION_BY_ZERO | Status::UNDERFLOW)
    );
    assert_eq!(cx.rounding, Rounding::Up);
    let mut exact = Context::UNLIMITED;
    let before = sum.finish_bounds(&mut exact).unwrap();
    let good = Rect(Axis(0, 100), Axis(-100, 0)).balls();
    for wide in [
        D::new(1, 4097),
        D::new(1, -4097),
        "9".repeat(4097).parse().unwrap(),
    ] {
        let mut trial = sum.clone();
        trial
            .add_product(&z(1, 2), &point(D::ZERO, wide.clone()))
            .unwrap();
        let out = trial.finish_bounds(&mut exact).unwrap();
        let two_wide = &wide + &wide;
        assert_eq!(out.re.as_bounds().0, &(before.re.as_bounds().0 - &two_wide));
        assert_eq!(out.im.as_bounds().1, &(before.im.as_bounds().1 + &wide));
        let valid = Complex::new(good.re.clone(), Ball::new(D::ZERO, wide).unwrap());
        let mut ball_trial = ComplexBoxDot::default();
        ball_trial.add_ball_product(&good, &valid).unwrap();
        assert!(ball_trial.finish_bounds(&mut exact).is_ok());
    }
    assert_eq!(sum.finish_bounds(&mut exact).unwrap(), before);
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, arr2, s};
    use numkit_arrays::{CheckedArray, CheckedMatMul, Error, VerifiedComplexMatMul};

    use super::{Balls, Context, ConversionError, D, point, z};

    #[test]
    fn strided_and_aliased_unconjugated_matrix_products() {
        let mut padded = Array2::from_elem((4, 4), point(D::new(1, -4097), D::ZERO));
        let a = arr2(&[[z(1, 1), z(2, -1)], [z(0, 0), z(1, 1)]]);
        padded.slice_mut(s![..;2,..;2]).assign(&a);
        let view = padded.slice(s![..;2,..;2]);
        let mut cx = Context::new(6).unwrap();
        let c = view.verified_complex_matmul(&view.t(), &mut cx).unwrap();
        assert_eq!(c, arr2(&[[z(3, -2), z(3, 1)], [z(3, 1), z(0, 2)]]));
        let dot = view.exact_dot(&view).unwrap();
        assert_eq!(dot.finish_bounds(&mut cx).unwrap(), z(3, 0));
        let balls: Array2<Balls> = view
            .checked_matmul(&view.t(), |s| s.finish_balls(&mut cx))
            .unwrap();
        assert!(balls[(0, 0)].re.is_singleton());
        assert_eq!(balls[(0, 0)].im.center(), &D::from(-2));
    }

    #[test]
    fn empty_shapes_and_row_major_errors() {
        let mut cx = Context::DEFAULT;
        let left = Array2::from_elem((2, 0), z(0, 0));
        let right = Array2::from_elem((0, 3), z(0, 0));
        assert_eq!(
            left.verified_complex_matmul(&right, &mut cx).unwrap(),
            Array2::from_elem((2, 3), z(0, 0))
        );
        let b = arr2(&[[z(1, 0), point(D::new(1, -4097), D::ZERO)]]);
        assert!(matches!(
            left.verified_complex_matmul(&b, &mut cx),
            Err(Error::Shape { .. })
        ));
        let a = Array2::from_elem((2, 1), z(1, 0));
        let wide = a.verified_complex_matmul(&b, &mut cx).unwrap();
        assert_eq!(wide[(0, 1)], point(D::new(1, -4097), D::ZERO));
        let mut narrow = Context::new(2).unwrap().with_exponents(-1, 1).unwrap();
        let over = arr2(&[[z(1, 0), point(D::new(1, -5), D::ZERO)]]);
        assert_eq!(
            a.verified_complex_matmul(&over, &mut narrow),
            Err(Error::Element {
                index: 1,
                source: ConversionError::Range
            })
        );
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix2};
    use numkit_arrays::{CheckedMatMul, Error, VerifiedComplexMatMul};

    use super::{Axis, Bounds, Context, ConversionError, D, Rect, point, z};

    #[test]
    fn static_ball_inputs_and_column_major_errors() {
        let a = Rect(Axis(-100, 200), Axis(0, 100)).balls();
        let one = Rect(Axis(100, 100), Axis(0, 0)).balls();
        let zero = Rect(Axis(0, 0), Axis(0, 0)).balls();
        let matrix = Matrix2::new(a.clone(), one.clone(), zero.clone(), a);
        let identity = Matrix2::new(one.clone(), zero.clone(), zero.clone(), one);
        let mut cx = Context::new(4).unwrap();
        let result = matrix
            .view((0, 0), (2, 2))
            .verified_complex_matmul(&identity, &mut cx)
            .unwrap();
        assert_eq!(matrix, result);
        let intervals: DMatrix<Bounds> = matrix
            .checked_matmul(&identity, |s| s.finish_bounds(&mut cx))
            .unwrap();
        assert_eq!(
            intervals[(0, 0)],
            Rect(Axis(-100, 200), Axis(0, 100)).bounds()
        );
        let a = DMatrix::from_element(2, 1, z(1, 0));
        let b = DMatrix::from_row_slice(1, 2, &[z(1, 0), point(D::new(1, -4097), D::ZERO)]);
        let wide = a.verified_complex_matmul(&b, &mut cx).unwrap();
        assert_eq!(wide[(0, 1)], point(D::new(1, -4097), D::ZERO));
        let mut narrow = Context::new(2).unwrap().with_exponents(-1, 1).unwrap();
        let over = DMatrix::from_row_slice(1, 2, &[z(1, 0), point(D::new(1, -5), D::ZERO)]);
        assert_eq!(
            a.verified_complex_matmul(&over, &mut narrow),
            Err(Error::Element {
                index: 2,
                source: ConversionError::Range
            })
        );
    }
}

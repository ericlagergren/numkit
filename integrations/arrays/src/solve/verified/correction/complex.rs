//! Keep the repeated coordinates of each complex input coupled in R(b−Ay).
use core::ops::Index;

use numkit::{Complex, Decimal, Interval, Rational as Q};

use super::{
    super::kernel::{absolute, split},
    CorrectionError, CorrectionEvidence, CorrectionVerification, VerificationError, kernel,
};

type Axis = Interval<Decimal>;
type Rectangle = Complex<Axis>;
type Point = Complex<Decimal>;
type Z = Complex<Q>;

const ZERO: Z = Z::new(Q::ZERO, Q::ZERO);

struct BoxData {
    center: Z,
    radius: Z,
}

impl BoxData {
    fn read(z: &Rectangle) -> Result<Self, VerificationError> {
        let (a, x) = split(&z.re)?;
        let (b, y) = split(&z.im)?;
        Ok(Self {
            center: Z::new(a, b),
            radius: Z::new(x, y),
        })
    }

    // Maxima of the absolute projections of a closed rectangle.
    fn maxima(&self) -> Z {
        Z::new(absolute(&self.center.re), absolute(&self.center.im)) + self.radius.clone()
    }
}

fn point(z: &Point) -> Result<Z, VerificationError> {
    Ok(Z::new(kernel::point(&z.re)?, kernel::point(&z.im)?))
}

// Half-widths of the coordinate projections after a point rotation
// and scaling. The original two components vary independently.
fn project(x: &Z, radius: &Z) -> Z {
    let a = absolute(&x.re);
    let b = absolute(&x.im);
    Z::new(
        &a * &radius.re + &b * &radius.im,
        &b * &radius.re + &a * &radius.im,
    )
}

fn measure(
    matrix: &[Vec<BoxData>],
    rhs: &[BoxData],
    r: &impl Index<(usize, usize), Output = Point>,
    y: &[Z],
) -> Result<CorrectionEvidence, VerificationError> {
    let n = y.len();
    let mut comparison = Vec::with_capacity(2 * n);
    let mut residual = Vec::with_capacity(2 * n);
    for i in 0..n {
        let mut row: Vec<_> = (0..n)
            .map(|_| BoxData {
                center: ZERO,
                radius: ZERO,
            })
            .collect();
        row[i].center.re = Q::ONE;
        let mut error = BoxData {
            center: ZERO,
            radius: ZERO,
        };
        for (k, entries) in matrix.iter().enumerate() {
            let u = point(&r[(i, k)])?;
            if u == ZERO {
                continue;
            }
            error.center += &u * &rhs[k].center;
            error.radius += project(&u, &rhs[k].radius);
            for (j, a) in entries.iter().enumerate() {
                let d = &mut row[j];
                d.center -= &u * &a.center;
                d.radius += project(&u, &a.radius);
                if a.radius != ZERO {
                    // The coefficient of A_kj in R(b−Ay) is −u y_j.
                    // Multiply first so shared real and imaginary parts
                    // can cancel before taking absolute values.
                    let coefficient = &u * &y[j];
                    error.radius += project(&coefficient, &a.radius);
                }
            }
        }
        let z = error.maxima();
        residual.extend([z.re, z.im]);
        let mut real = Vec::with_capacity(2 * n);
        let mut imag = Vec::with_capacity(2 * n);
        for entry in row {
            // The two rows of the absolute real block are permutations.
            let bound = entry.maxima();
            real.extend([bound.re.clone(), bound.im.clone()]);
            imag.extend([bound.im, bound.re]);
        }
        comparison.extend([real, imag]);
    }
    Ok(CorrectionEvidence {
        comparison,
        residual,
    })
}

pub(super) fn verify<'a, V>(
    shapes: ((usize, usize), (usize, usize)),
    matrix: &impl Index<(usize, usize), Output = Rectangle>,
    rhs: impl ExactSizeIterator<Item = &'a Rectangle>,
    r: &impl Index<(usize, usize), Output = Point>,
    y: impl ExactSizeIterator<Item = &'a Point>,
    precision: usize,
    output: impl FnOnce(Vec<Rectangle>) -> V,
) -> Result<CorrectionVerification<V>, CorrectionError> {
    let cx = kernel::context(shapes, rhs.len(), y.len(), precision)?;
    let n = rhs.len();
    if n > 16 {
        return Err(VerificationError::Limit.into());
    }
    let y = y.map(point).collect::<Result<Vec<_>, _>>()?;
    let mut rows = Vec::with_capacity(n);
    let mut right = Vec::with_capacity(n);
    for (i, b) in rhs.enumerate() {
        let mut b = BoxData::read(b)?;
        let mut row = Vec::with_capacity(n);
        for (j, v) in y.iter().enumerate() {
            let a = BoxData::read(&matrix[(i, j)])?;
            // Shift only the center. The contribution from A's
            // uncertainty enters after multiplying R_ik and y_j.
            b.center -= &a.center * v;
            row.push(a);
        }
        rows.push(row);
        right.push(b);
    }
    let evidence = measure(&rows, &right, r, &y)?;
    let coordinates: Vec<_> = y.into_iter().flat_map(|x| [x.re, x.im]).collect();
    Ok(kernel::enclose(cx, &coordinates, evidence, |data| {
        let mut boxes = Vec::with_capacity(n);
        let mut axes = data.into_iter();
        while let Some(re) = axes.next() {
            let im = axes.next().expect("two bounds per complex coordinate");
            boxes.push(Rectangle::new(re, im));
        }
        output(boxes)
    })?)
}

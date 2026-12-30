//! Compressed storage invariants and exact matrix–vector products.
use numkit::{
    Bid64, Context, ConversionError, Decimal, Rational as Q, RationalDot, Rounding, Scaled128,
    Status,
};
use numkit_arrays::{CscMatrix, CsrMatrix, SparseError};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn malformed_storage_in_both_directions() {
    use SparseError::{Capacity, Index, Offset, OffsetCount, Order, ValueCount};
    let inspect = |offsets: Vec<usize>, indices: Vec<usize>, values: Vec<i32>| {
        let r = CsrMatrix::new(2, 3, offsets.clone(), indices.clone(), values.clone()).unwrap_err();
        let c = CscMatrix::new(3, 2, offsets, indices, values).unwrap_err();
        assert_eq!(r, c);
        r
    };
    assert_eq!(
        inspect(vec![], vec![], vec![]),
        OffsetCount {
            expected: 3,
            actual: 0
        }
    );
    assert_eq!(
        inspect(vec![0, 1, 1], vec![0], vec![]),
        ValueCount {
            expected: 1,
            actual: 0
        }
    );
    assert_eq!(
        inspect(vec![1, 1, 1], vec![0], vec![0]),
        Offset { position: 0 }
    );
    assert_eq!(
        inspect(vec![0, 2, 1], vec![0, 1], vec![1, 2]),
        Offset { position: 2 }
    );
    assert_eq!(
        inspect(vec![0, usize::MAX, 1], vec![0], vec![3]),
        Offset { position: 1 }
    );
    assert_eq!(
        inspect(vec![0, 0, 0], vec![0], vec![3]),
        Offset { position: 2 }
    );
    assert_eq!(
        inspect(vec![0, 0, 1], vec![3], vec![0]),
        Index {
            position: 0,
            index: 3,
            bound: 3
        }
    );
    for pair in [[1, 1], [1, 0]] {
        assert_eq!(
            inspect(vec![0, 1, 3], vec![0, pair[0], pair[1]], vec![0; 3]),
            Order { position: 2 }
        );
    }
    assert_eq!(
        CsrMatrix::<i32>::new(usize::MAX, 1, vec![], vec![], vec![]),
        Err(Capacity)
    );
}

#[test]
fn every_pattern_up_to_four_by_four() -> Test {
    for m in 0..=4 {
        for n in 0..=4 {
            for mask in 0..(1usize << (m * n)) {
                let mut rows = vec![0];
                let mut indices = Vec::new();
                let mut data = Vec::new();
                for i in 0..m {
                    for j in 0..n {
                        let k = i * n + j;
                        if mask & (1 << k) != 0 {
                            indices.push(j);
                            data.push(k);
                        }
                    }
                    rows.push(indices.len());
                }
                let a = CsrMatrix::new(m, n, rows, indices, data)?;
                let c = a.clone().into_csc()?;
                assert_eq!(c.shape(), (m, n));
                assert_eq!(c.nnz(), mask.count_ones() as usize);
                for j in 0..n {
                    let (ix, v) = c.column(j).unwrap();
                    let expected = (0..m).filter(|i| mask & (1 << (i * n + j)) != 0);
                    assert!(ix.iter().copied().eq(expected.clone()));
                    assert!(v.iter().copied().eq(expected.map(|i| i * n + j)));
                }
                assert_eq!(c.column(n), None);
                assert_eq!(a.row(usize::MAX), None);
                assert_eq!(c.into_csr()?, a);
            }
        }
    }
    Ok(())
}

#[test]
fn transpose_reuses_storage_and_conversion_can_move_nonclone_values() -> Test {
    #[derive(Debug, PartialEq)]
    struct Token(u8);
    let a = CsrMatrix::new(
        2,
        3,
        vec![0, 2, 3],
        vec![1, 2, 0],
        vec![Token(5), Token(7), Token(9)],
    )?;
    let storage = (
        a.offsets().as_ptr(),
        a.indices().as_ptr(),
        a.values().as_ptr(),
    );
    let t = a.transpose();
    assert_eq!(t.shape(), (3, 2));
    assert_eq!(
        storage,
        (
            t.offsets().as_ptr(),
            t.indices().as_ptr(),
            t.values().as_ptr()
        )
    );
    let c = t.transpose().into_csc()?;
    assert_eq!(
        c.into_parts(),
        (
            vec![0, 1, 2, 3],
            vec![1, 0, 0],
            vec![Token(9), Token(5), Token(7)]
        )
    );
    Ok(())
}

#[test]
fn dense_reference_for_all_three_by_four_patterns() -> Test {
    let x = [Q::new(5, 7)?, Q::new(-1, 3)?, Q::ZERO, Q::new(9, 2)?];
    for mask in 0..4096 {
        let mut offsets = vec![0];
        let mut indices = Vec::new();
        let mut values = Vec::new();
        let mut expected = vec![Q::ZERO; 3];
        for (i, result) in expected.iter_mut().enumerate() {
            for (j, b) in x.iter().enumerate() {
                let k = 4 * i + j;
                let mut a = Q::ZERO;
                if mask & (1 << k) != 0 {
                    a = Q::new(k as i128 - 5, (j + 2) as u128)?;
                    indices.push(j);
                    values.push(a.clone());
                }
                *result += a * b;
            }
            offsets.push(indices.len());
        }
        let a = CsrMatrix::new(3, 4, offsets, indices, values)?;
        let y = a.exact_matvec(&x)?;
        let z = a.into_csc()?.exact_matvec(&x)?;
        for states in [y, z] {
            let result: Vec<_> = states.into_iter().map(RationalDot::into_inner).collect();
            assert_eq!(result, expected);
        }
    }
    Ok(())
}

#[test]
fn no_intermediate_rounding_or_overflow() -> Test {
    let a = CsrMatrix::new(
        2,
        3,
        vec![0, 0, 3],
        vec![0, 1, 2],
        vec![Bid64::MAX, Bid64::ONE, -Bid64::MAX],
    )?;
    let x = [Bid64::MAX, Bid64::ONE, Bid64::MAX];
    for y in [a.exact_matvec(&x)?, a.into_csc()?.exact_matvec(&x)?] {
        assert!(y[0].is_empty());
        let (one, flags) = y[1].clone().finish_round(Rounding::HalfEven);
        assert_eq!(one, Bid64::ONE);
        assert!(!flags.contains(Status::INEXACT));
    }
    let a = CsrMatrix::new(
        1,
        3,
        vec![0, 3],
        vec![0, 1, 2],
        vec![Decimal::new(1, -500), Decimal::ONE, Decimal::new(-1, -500)],
    )?;
    let y = a.exact_matvec(&[Decimal::ONE, Decimal::ONE, Decimal::ONE])?;
    assert_eq!(
        y.into_iter()
            .next()
            .unwrap()
            .finish_round(&mut Context::new(8)?),
        Decimal::ONE
    );
    let v = vec![Scaled128::new(15, 1), Scaled128::new(-25, 2)];
    let a = CscMatrix::new(1, 2, vec![0, 1, 2], vec![0, 0], v.clone())?;
    let y = a.exact_matvec(&v)?;
    assert_eq!(
        y.into_iter()
            .next()
            .unwrap()
            .finish_to(4, Rounding::HalfEven)?
            .0,
        Scaled128::new(23125, 4)
    );
    Ok(())
}

#[test]
fn structural_zeros_and_nonfinite_inputs() -> Test {
    let a = CsrMatrix::new(1, 2, vec![0, 1], vec![0], vec![Bid64::ONE])?;
    let x = [Bid64::ONE, Bid64::INFINITY];
    assert!(a.exact_matvec(&x).is_ok());
    assert!(a.into_csc()?.exact_matvec(&x).is_ok());
    let zero: Bid64 = "-0.000".parse()?;
    let nan = Bid64::from_bits(Bid64::NAN.to_bits() | 19);
    let a = CsrMatrix::new(2, 2, vec![0, 1, 2], vec![1, 0], vec![zero, nan])?;
    let c = a.clone().into_csc()?;
    assert_eq!(c.values()[0].to_bits(), nan.to_bits());
    assert_eq!(c.values()[1].to_bits(), zero.to_bits());
    // Each reports the first participating failure in its own traversal.
    assert!(matches!(
        a.exact_matvec(&x),
        Err(SparseError::Product {
            row: 0,
            column: 1,
            source: ConversionError::NonFinite
        })
    ));
    assert!(matches!(
        c.exact_matvec(&x),
        Err(SparseError::Product {
            row: 1,
            column: 0,
            source: ConversionError::NonFinite
        })
    ));
    Ok(())
}

#[test]
fn checked_lengths_and_buffer_budgets() -> Test {
    let a = CsrMatrix::new(2, 3, vec![0, 1, 1], vec![1], vec![Q::ONE])?;
    let conversion = 5 * size_of::<usize>();
    assert_eq!(
        a.clone().into_csc_with_limit(conversion - 1),
        Err(SparseError::Limit {
            required: conversion,
            limit: conversion - 1
        })
    );
    let c = a.clone().into_csc_with_limit(conversion)?;
    let size = 2 * size_of::<RationalDot>();
    assert!(matches!(
        a.exact_matvec_with_limit(&[], 0),
        Err(SparseError::Length {
            expected: 3,
            actual: 0
        })
    ));
    let x = vec![Q::ONE; 3];
    assert!(
        matches!(c.exact_matvec_with_limit(&x,size-1),Err(SparseError::Limit{required,..}) if required==size)
    );
    assert_eq!(c.exact_matvec_with_limit(&x, size)?.len(), 2);
    let empty = CsrMatrix::<Q>::new(0, usize::MAX, vec![0], vec![], vec![])?;
    assert_eq!(empty.clone().into_csc(), Err(SparseError::Capacity));
    assert!(matches!(
        empty.transpose().exact_matvec(&[]),
        Err(SparseError::Capacity)
    ));
    let large = CsrMatrix::<Q>::new(0, 256 * 1024 * 1024, vec![0], vec![], vec![])?;
    assert!(matches!(
        large.clone().into_csc_with_limit(1024),
        Err(SparseError::Limit { .. })
    ));
    assert!(matches!(
        large.transpose().exact_matvec_with_limit(&[], 1024),
        Err(SparseError::Limit { .. })
    ));
    Ok(())
}

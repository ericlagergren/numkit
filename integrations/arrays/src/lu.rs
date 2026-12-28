//! Partial-pivoted LU factors for square decimal matrices.

use core::fmt;

use numkit::{Context, Status};

use crate::SolveError;

/// Failure to compute a decimal LU factor or solve with it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum LuError {
    /// A nonsquare matrix or mismatched right-hand side.
    Shape(SolveError),
    /// Matrix order, precision or an arithmetic workspace limit was exceeded.
    Limit,
    /// A matrix or right-hand side entry is infinite or NaN.
    NonFinite,
    /// The active column had no nonzero pivot at the working precision.
    /// This can result from rounding even for an invertible input.
    ZeroPivot {
        /// First offending zero-based column.
        column: usize,
    },
    /// Overflow, underflow or a nonfinite result. Carries the conditions
    /// raised so far by this operation.
    Arithmetic(Status),
}

impl fmt::Display for LuError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Shape(e) => e.fmt(f),
            Self::Limit => f.write_str("LU size, precision or arithmetic limit exceeded"),
            Self::NonFinite => f.write_str("LU requires finite operands"),
            Self::ZeroPivot { column } => write!(f, "zero pivot at column {column}"),
            Self::Arithmetic(status) => write!(f, "LU arithmetic failed with {status:?}"),
        }
    }
}

impl core::error::Error for LuError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Shape(e) => Some(e),
            _ => None,
        }
    }
}

/// Reusable owned factors approximating P A = L U.
#[derive(Clone, Debug)]
pub struct Lu<M> {
    packed: M,
    permutation: Vec<usize>,
}

impl<M> Lu<M> {
    /// Borrow the packed factors. Entries strictly below the diagonal
    /// give L, whose diagonal is implicitly one. The diagonal and
    /// entries above it give U.
    pub fn packed(&self) -> &M {
        &self.packed
    }

    /// Original input row for each row of P A. Use
    /// `(P b)[i] = b[permutation[i]]` to apply the same permutation.
    pub fn permutation(&self) -> &[usize] {
        &self.permutation
    }
}

/// Partial-pivoted LU decomposition of a square matrix of `numkit::Decimal`.
pub trait DecimalLu {
    /// Owned matrix in the input library.
    type Output;

    /// Round entries into the context, choose the first largest-magnitude
    /// pivot in each active column and perform fused elimination updates.
    /// Empty square matrices yield empty factors. Singular or nearly
    /// singular inputs may need a higher precision or exact rank check.
    ///
    /// # Errors
    ///
    /// Rejects nonsquare or nonfinite inputs and zero pivots at working
    /// precision. Order is limited to 128, precision to 1024, and each
    /// nonzero input to 1024 digits and absolute adjusted exponent 1024.
    /// Underflow and overflow return [`LuError::Arithmetic`]. The context
    /// retains new and earlier flags. Traps remain deferred.
    fn decimal_lu(&self, cx: &mut Context) -> Result<Lu<Self::Output>, LuError>;
}

/// Panel factorization of square decimal matrices up to order 512.
///
/// Uses the same pivot rule, working precision, fused updates and
/// factor storage as [`DecimalLu`]. Only independent operations change
/// order. For inputs accepted by both algorithms, successful results
/// agree with the unblocked factors and accumulated conditions.
pub trait DecimalBlockedLu: DecimalLu {
    /// Choose a panel width from 1 through 128. Within each panel
    /// perform pivoted elimination, solve for the remaining U entries
    /// and update tiles of the trailing matrix.
    ///
    /// # Errors
    ///
    /// Order n must be at most 512, precision p at most 1,024 and
    /// n²p at most 16,777,216. Other input and arithmetic limits are as
    /// for [`DecimalLu::decimal_lu`]. The blocked visit order can change
    /// which failure is encountered first and which flags precede it.
    fn decimal_lu_blocked(
        &self,
        block_size: usize,
        cx: &mut Context,
    ) -> Result<Lu<Self::Output>, LuError>;

    /// Factor as in [`Self::decimal_lu_blocked`], scheduling the trailing
    /// rows of each block update on the current Rayon pool.
    ///
    /// # Errors
    ///
    /// Same limits and failure order as [`Self::decimal_lu_blocked`].
    /// Only flags through the first failing row are merged.
    #[cfg(feature = "rayon")]
    fn par_decimal_lu_blocked(
        &self,
        block_size: usize,
        cx: &mut Context,
    ) -> Result<Lu<Self::Output>, LuError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod kernel;

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, ArrayBase, Data, Ix1, Ix2};
    use numkit::Decimal;

    use super::{
        Context, DecimalBlockedLu, DecimalLu, Lu, LuError,
        kernel::{self, Plan},
    };

    fn factor<S: Data<Elem = Decimal>>(
        a: &ArrayBase<S, Ix2>,
        cx: &mut Context,
        plan: Plan,
    ) -> Result<Lu<Array2<Decimal>>, LuError> {
        let (entries, permutation) = kernel::factor(a.dim(), a, cx, plan)?;
        let packed = Array2::from_shape_vec(a.dim(), entries).map_err(|_| LuError::Limit)?;
        Ok(Lu {
            packed,
            permutation,
        })
    }

    impl<S: Data<Elem = Decimal>> DecimalLu for ArrayBase<S, Ix2> {
        type Output = Array2<Decimal>;
        fn decimal_lu(&self, cx: &mut Context) -> Result<Lu<Self::Output>, LuError> {
            factor(self, cx, Plan::Plain)
        }
    }

    impl<S: Data<Elem = Decimal>> DecimalBlockedLu for ArrayBase<S, Ix2> {
        fn decimal_lu_blocked(
            &self,
            block_size: usize,
            cx: &mut Context,
        ) -> Result<Lu<Self::Output>, LuError> {
            factor(self, cx, Plan::Blocked(block_size))
        }

        #[cfg(feature = "rayon")]
        fn par_decimal_lu_blocked(
            &self,
            block_size: usize,
            cx: &mut Context,
        ) -> Result<Lu<Self::Output>, LuError> {
            factor(self, cx, Plan::Parallel(block_size))
        }
    }

    impl Lu<Array2<Decimal>> {
        /// Solve L U x = P b by forward and backward substitution.
        ///
        /// # Errors
        ///
        /// Rejects a length mismatch, nonfinite entries, input limits as
        /// for [`DecimalLu`], residual span above 32,768 places, overflow
        /// and underflow.
        pub fn solve<S: Data<Elem = Decimal>>(
            &self,
            rhs: &ArrayBase<S, Ix1>,
            cx: &mut Context,
        ) -> Result<Array1<Decimal>, LuError> {
            kernel::solve(&self.packed, &self.permutation, rhs.iter(), cx).map(Array1::from_vec)
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Dim, Matrix, Storage, U1, Vector};
    use numkit::Decimal;

    use super::{
        Context, DecimalBlockedLu, DecimalLu, Lu, LuError,
        kernel::{self, Plan},
    };

    fn factor<R: Dim, C: Dim, S: Storage<Decimal, R, C>>(
        a: &Matrix<Decimal, R, C, S>,
        cx: &mut Context,
        plan: Plan,
    ) -> Result<Lu<DMatrix<Decimal>>, LuError> {
        let (entries, permutation) = kernel::factor(a.shape(), a, cx, plan)?;
        let packed = DMatrix::from_row_iterator(a.nrows(), a.ncols(), entries);
        Ok(Lu {
            packed,
            permutation,
        })
    }

    impl<R: Dim, C: Dim, S: Storage<Decimal, R, C>> DecimalLu for Matrix<Decimal, R, C, S> {
        type Output = DMatrix<Decimal>;
        fn decimal_lu(&self, cx: &mut Context) -> Result<Lu<Self::Output>, LuError> {
            factor(self, cx, Plan::Plain)
        }
    }

    impl<R: Dim, C: Dim, S: Storage<Decimal, R, C>> DecimalBlockedLu for Matrix<Decimal, R, C, S> {
        fn decimal_lu_blocked(
            &self,
            block_size: usize,
            cx: &mut Context,
        ) -> Result<Lu<Self::Output>, LuError> {
            factor(self, cx, Plan::Blocked(block_size))
        }

        #[cfg(feature = "rayon")]
        fn par_decimal_lu_blocked(
            &self,
            block_size: usize,
            cx: &mut Context,
        ) -> Result<Lu<Self::Output>, LuError> {
            factor(self, cx, Plan::Parallel(block_size))
        }
    }

    impl Lu<DMatrix<Decimal>> {
        /// Solve L U x = P b by forward and backward substitution.
        ///
        /// # Errors
        ///
        /// Rejects a length mismatch, nonfinite entries, input limits as
        /// for [`DecimalLu`], residual span above 32,768 places, overflow
        /// and underflow.
        pub fn solve<N: Dim, S: Storage<Decimal, N, U1>>(
            &self,
            rhs: &Vector<Decimal, N, S>,
            cx: &mut Context,
        ) -> Result<DVector<Decimal>, LuError> {
            kernel::solve(&self.packed, &self.permutation, rhs.iter(), cx).map(DVector::from_vec)
        }
    }
}

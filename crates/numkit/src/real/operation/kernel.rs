//! Construct only the selected kernel's continuation at the dispatch boundary.

use alloc::boxed::Box;
use core::{future::Future, pin::Pin};

use super::{Bounds, RealError};

/// State for a kernel whose call can be interrupted by a work budget.
pub(in crate::real) type Kernel<'a, T> = Pin<Box<dyn Future<Output = Result<T, RealError>> + 'a>>;

/// Pin the selected kernel in its own stack frame for unrestricted work.
pub(super) fn run<O, F>(make: impl FnOnce() -> F) -> Result<O, RealError>
where
    F: Future<Output = Result<O, RealError>>,
{
    crate::real::adaptive::run!(make())
}

/// Allocate only the selected kernel's suspension state.
pub(super) fn boxed<'a, O, F>(make: impl FnOnce() -> F) -> Kernel<'a, O>
where
    F: Future<Output = Result<O, RealError>> + 'a,
{
    Box::pin(make())
}

/// A point kernel's result before it enters the traversal's proof cache.
pub(in crate::real) type PointKernel<'a, T> = Kernel<'a, Bounds<T>>;

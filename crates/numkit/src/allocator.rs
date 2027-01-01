//! Rust 1.100 added allocator parameters to the stable collections API.
//! Attributes can gate a generic parameter but not a generic argument.

#[cfg(has_allocator_api)]
pub(crate) use alloc::alloc::Global;
#[cfg(has_allocator_api)]
pub(crate) use core::alloc::Allocator;

/// Append the allocator to a collection or to its owning type on Rust 1.100+.
#[cfg(has_allocator_api)]
macro_rules! allocated {
    ($a:ident, $name:ident $(, $arg:tt)*) => { $name<$($arg,)* $a> };
}

/// Keep ordinary collection types on older compilers.
#[cfg(not(has_allocator_api))]
macro_rules! allocated {
    ($a:ident, $name:ident $(, $arg:tt)*) => { $name<$($arg),*> };
}

/// Construct a vector in the caller's allocator.
#[cfg(has_allocator_api)]
macro_rules! vec_in {
    ($capacity:expr, $allocator:expr) => {
        ::alloc::vec::Vec::with_capacity_in($capacity, $allocator)
    };
}

/// On Rust before 1.100 the only available allocator is global.
#[cfg(all(feature = "alloc", not(has_allocator_api)))]
macro_rules! vec_in {
    ($capacity:expr, $allocator:expr) => {
        ::alloc::vec::Vec::with_capacity($capacity)
    };
}

/// Allocators that can own decimal values on Rust 1.100 and later.
///
/// Shared references to any [`Allocator`] work automatically. Pass a reference
/// to keep an arena outside the value. To pass a cloneable local allocator by
/// value, implement this trait with its defaults.
#[cfg(all(has_allocator_api, feature = "apd"))]
pub trait DecimalAllocator: Allocator + Clone {
    /// Access an ordinary decimal without copying its limbs.
    #[doc(hidden)]
    fn global(_value: &crate::Decimal<Self>) -> Option<&crate::Decimal> {
        None
    }

    /// Borrow an unsigned value for global-only conversion kernels.
    #[doc(hidden)]
    fn global_uint(_value: &crate::DecimalUint<Self>) -> Option<&crate::DecimalUint> {
        None
    }

    /// Lend an ordinary result's coefficient directly to the global kernels.
    #[doc(hidden)]
    fn global_mut(_value: &mut crate::Decimal<Self>) -> Option<&mut crate::Decimal> {
        None
    }
}

#[cfg(all(has_allocator_api, feature = "apd"))]
impl DecimalAllocator for Global {
    fn global_uint(value: &crate::DecimalUint) -> Option<&crate::DecimalUint> {
        Some(value)
    }
    fn global(value: &crate::Decimal) -> Option<&crate::Decimal> {
        Some(value)
    }
    fn global_mut(value: &mut crate::Decimal) -> Option<&mut crate::Decimal> {
        Some(value)
    }
}

#[cfg(all(has_allocator_api, feature = "apd"))]
impl<A: Allocator + ?Sized> DecimalAllocator for &A {}

#[cfg(all(has_allocator_api, feature = "apd", feature = "std"))]
impl DecimalAllocator for std::alloc::System {}

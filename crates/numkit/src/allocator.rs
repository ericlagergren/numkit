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

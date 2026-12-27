#![doc = include_str!("../README.md")]

pub mod abi;
pub mod bid;
mod boundary;
#[cfg(feature = "decimal")]
pub mod decimal;
pub mod elementary;
pub mod scaled;
pub mod rational;

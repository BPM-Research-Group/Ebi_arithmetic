use crate::{
    Approximate, Exporter, FractionToReal, Log, MaybeExact, One, Sqrt, Zero,
    fraction::{FractionEnum, FractionExact, FractionF64},
    real::{RealEnum, RealExact, RealF64},
};
use std::{
    fmt::Debug,
    ops::{Add, AddAssign},
};

#[allow(unused)]
/// Summary trait, used to ensure a minimum baseline for implementations.
pub trait EbiReal<F>:
    Clone
    + Sized
    + MaybeExact
    + FractionToReal<F>
    + One
    + Zero
    + Debug
    + PartialEq
    + Approximate
    + Exporter
    + AddAssign
    + for<'a> AddAssign<&'a Self>
    + AddAssign<usize>
    + AddAssign<u128>
    + AddAssign<u64>
    + AddAssign<u32>
    + AddAssign<u16>
    + AddAssign<u8>
    + AddAssign<i128>
    + AddAssign<i64>
    + AddAssign<i32>
    + AddAssign<i16>
    + AddAssign<i8>
    + Add
    + for<'a> Add<&'a Self>
    + Sqrt
    + Log<Self>
{
}

impl EbiReal<FractionEnum> for RealEnum {}
impl EbiReal<FractionExact> for RealExact {}
impl EbiReal<FractionF64> for RealF64 {}

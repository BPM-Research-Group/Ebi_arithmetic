use crate::{
    Approximate, Exporter, LogOf, MaybeExact, One, Sqrt, Zero,
    fraction::{FractionEnum, FractionExact, FractionF64},
    real::{RealEnum, RealExact, RealF64},
};
use std::{
    fmt::Debug,
    ops::{Add, AddAssign, Div, DivAssign, Mul, MulAssign, Sub, SubAssign},
};

#[allow(unused)]
/// Summary trait, used to ensure a minimum baseline for implementations.
pub trait EbiReal<F>:
    Clone
    + Sized
    + MaybeExact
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
    + SubAssign
    + for<'a> SubAssign<&'a Self>
    + SubAssign<usize>
    + SubAssign<u128>
    + SubAssign<u64>
    + SubAssign<u32>
    + SubAssign<u16>
    + SubAssign<u8>
    + SubAssign<i128>
    + SubAssign<i64>
    + SubAssign<i32>
    + SubAssign<i16>
    + SubAssign<i8>
    + Sub
    + for<'a> Sub<&'a Self>
    + MulAssign
    + for<'a> MulAssign<&'a Self>
    + MulAssign<usize>
    + MulAssign<u128>
    + MulAssign<u64>
    + MulAssign<u32>
    + MulAssign<u16>
    + MulAssign<u8>
    + MulAssign<i128>
    + MulAssign<i64>
    + MulAssign<i32>
    + MulAssign<i16>
    + MulAssign<i8>
    + Mul
    + for<'a> Mul<&'a Self>
    + DivAssign
    + for<'a> DivAssign<&'a Self>
    + DivAssign<usize>
    + DivAssign<u128>
    + DivAssign<u64>
    + DivAssign<u32>
    + DivAssign<u16>
    + DivAssign<u8>
    + DivAssign<i128>
    + DivAssign<i64>
    + DivAssign<i32>
    + DivAssign<i16>
    + DivAssign<i8>
    + Div
    + for<'a> Div<&'a Self>
    + Sqrt
    + LogOf<F>
    + LogOf<usize>
    + LogOf<u8>
    + LogOf<u16>
    + LogOf<u32>
    + LogOf<u64>
    + LogOf<u128>
    + LogOf<i8>
    + LogOf<i16>
    + LogOf<i32>
    + LogOf<i64>
    + LogOf<i128>
{
}

impl EbiReal<FractionEnum> for RealEnum {}
impl EbiReal<FractionExact> for RealExact {}
impl EbiReal<FractionF64> for RealF64 {}

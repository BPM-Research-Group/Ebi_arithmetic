use crate::{
    Approximate, Exporter, Log, MaybeExact, One, Sqrt, Zero,
    fraction::{
        fraction_enum::FractionEnum, fraction_exact::FractionExact, fraction_f64::FractionF64,
    },
    real::{real_enum::RealEnum, real_exact::RealExact, real_f64::RealF64},
};
use std::{
    fmt::Debug,
    ops::{Add, AddAssign},
};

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
    + Add
    + Sqrt
    + Log<Self>
{
}

impl EbiReal<FractionEnum> for RealEnum {}
impl EbiReal<FractionExact> for RealExact {}
impl EbiReal<FractionF64> for RealF64 {}

pub trait FractionToReal<T> {
    fn to_real(fraction: &T) -> Self;
}

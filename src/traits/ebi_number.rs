use crate::{
    One, Round, ToNative, Zero,
    fraction::{FractionEnum, FractionExact, FractionF64},
};

/// Summary trait, used to ensure a minimum baseline for implementations.
pub trait EbiNumber: Zero + One + Round + Clone + ToNative + Default {}

impl EbiNumber for FractionEnum {}
impl EbiNumber for FractionF64 {}
impl EbiNumber for FractionExact {}
impl EbiNumber for f32 {}
impl EbiNumber for f64 {}
impl EbiNumber for usize {}
impl EbiNumber for u128 {}
impl EbiNumber for u64 {}
impl EbiNumber for u32 {}
impl EbiNumber for u16 {}
impl EbiNumber for u8 {}
impl EbiNumber for i128 {}
impl EbiNumber for i64 {}
impl EbiNumber for i32 {}
impl EbiNumber for i16 {}
impl EbiNumber for i8 {}

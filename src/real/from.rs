use crate::{
    is_exact_globally,
    real::{RealEnum, RealExact, RealF64},
};

macro_rules! primitive {
    ($t:ty) => {
        impl From<$t> for RealExact {
            fn from(value: $t) -> Self {
                Self(value.into())
            }
        }

        impl From<$t> for RealF64 {
            fn from(value: $t) -> Self {
                Self(value as f64)
            }
        }

        impl From<$t> for RealEnum {
            fn from(value: $t) -> Self {
                if is_exact_globally() {
                    Self::Exact(value.into())
                } else {
                    Self::Approx(value as f64)
                }
            }
        }
    };
}
primitive!(u8);
primitive!(u16);
primitive!(u32);
primitive!(u64);
primitive!(u128);
primitive!(i8);
primitive!(i16);
primitive!(i32);
primitive!(i64);
primitive!(i128);

impl From<usize> for RealExact {
    fn from(value: usize) -> Self {
        Self((value as u64).into())
    }
}

impl From<usize> for RealF64 {
    fn from(value: usize) -> Self {
        Self(value as f64)
    }
}

impl From<usize> for RealEnum {
    fn from(value: usize) -> Self {
        if is_exact_globally() {
            Self::Exact((value as u64).into())
        } else {
            Self::Approx(value as f64)
        }
    }
}

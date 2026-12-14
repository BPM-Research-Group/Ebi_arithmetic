use crate::{
    Zero, is_exact_globally,
    real::{real_enum::RealEnum, real_exact::RealExact, real_f64::RealF64},
};
use hyperreal::Real;

impl Zero for RealExact {
    fn zero() -> Self {
        Self(Real::zero())
    }

    fn is_zero(&self) -> bool {
        self.0.definitely_zero()
    }
}

impl Zero for RealF64 {
    fn zero() -> Self {
        Self(0.0)
    }

    fn is_zero(&self) -> bool {
        self.0.is_zero()
    }
}

impl Zero for RealEnum {
    fn zero() -> Self {
        if is_exact_globally() {
            Self::Exact(Real::zero())
        } else {
            Self::Approx(0.0)
        }
    }

    fn is_zero(&self) -> bool {
        match self {
            Self::Exact(f) => f.definitely_zero(),
            Self::Approx(f) => f.is_zero(),
            Self::CannotCombineExactAndApprox => false,
        }
    }

    fn set_zero(&mut self) {
        match self {
            Self::Exact(f) => *f = Real::zero(),
            Self::Approx(f) => *f = 0.0,
            Self::CannotCombineExactAndApprox => {}
        }
    }
}

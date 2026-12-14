use crate::{
    One, is_exact_globally,
    real::{real_enum::RealEnum, real_exact::RealExact, real_f64::RealF64},
};
use hyperreal::Real;

impl One for RealExact {
    fn one() -> Self {
        RealExact(Real::one())
    }

    fn is_one(&self) -> bool {
        self.0.definitely_one()
    }
}

impl One for RealF64 {
    fn one() -> Self {
        RealF64(1.0)
    }

    fn is_one(&self) -> bool {
        self.0.is_one()
    }
}

impl One for RealEnum {
    fn one() -> Self {
        if is_exact_globally() {
            Self::Exact(Real::one())
        } else {
            Self::Approx(1.0)
        }
    }

    fn is_one(&self) -> bool {
        match self {
            Self::Exact(f) => f.definitely_one(),
            Self::Approx(f) => f.is_one(),
            Self::CannotCombineExactAndApprox => false,
        }
    }

    fn set_one(&mut self) {
        match self {
            Self::Exact(f) => *f = Real::one(),
            Self::Approx(f) => *f = 1.0,
            Self::CannotCombineExactAndApprox => {}
        }
    }
}

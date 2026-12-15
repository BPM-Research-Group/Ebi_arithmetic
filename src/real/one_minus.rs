use crate::{
    OneMinus,
    real::{RealEnum, RealExact, RealF64},
};
use hyperreal::Real;

impl OneMinus for RealF64 {
    fn one_minus(self) -> Self {
        Self(self.0.one_minus())
    }
}

impl OneMinus for RealExact {
    fn one_minus(self) -> Self {
        Self(self.0.one_minus())
    }
}

impl OneMinus for RealEnum {
    fn one_minus(self) -> Self {
        match self {
            RealEnum::Exact(real) => RealEnum::Exact(real.one_minus()),
            RealEnum::Approx(f) => RealEnum::Approx(f.one_minus()),
            RealEnum::CannotCombineExactAndApprox => RealEnum::CannotCombineExactAndApprox,
        }
    }
}

impl OneMinus for Real {
    fn one_minus(self) -> Self {
        Real::one() - self
    }
}

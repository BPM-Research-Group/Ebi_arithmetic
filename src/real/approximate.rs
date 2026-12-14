use crate::{
    Approximate,
    real::{real_enum::RealEnum, real_exact::RealExact, real_f64::RealF64},
};
use anyhow::{Result, anyhow};
use hyperreal::Real;

impl Approximate for RealF64 {
    fn approximate(self) -> Result<f64> {
        self.0.approximate()
    }
}

impl Approximate for RealExact {
    fn approximate(self) -> Result<f64> {
        self.0.approximate()
    }
}

impl Approximate for RealEnum {
    fn approximate(self) -> Result<f64> {
        match self {
            RealEnum::Exact(rational) => Approximate::approximate(rational),
            RealEnum::Approx(f) => Approximate::approximate(f),
            RealEnum::CannotCombineExactAndApprox => {
                Err(anyhow!("cannot combine approximate and exact arithmetic"))
            }
        }
    }
}

impl Approximate for Real {
    fn approximate(self) -> Result<f64> {
        self.to_f64_lossy()
            .ok_or_else(|| anyhow!("Could not approximate, potentially due to overflow."))
    }
}

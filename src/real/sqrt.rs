use crate::{
    Sqrt, SqrtApproximate,
    real::{real_enum::RealEnum, real_exact::RealExact, real_f64::RealF64},
};
use anyhow::{Result, anyhow};

impl Sqrt for RealExact {
    fn sqrt(self) -> Result<Self> {
        Ok(Self(self.0.sqrt()?))
    }
}

impl Sqrt for RealF64 {
    fn sqrt(self) -> Result<Self>
    where
        Self: Sized,
    {
        Ok(Self(self.0.approx_sqrt(0)?))
    }
}

impl Sqrt for RealEnum {
    fn sqrt(self) -> Result<Self>
    where
        Self: Sized,
    {
        match self {
            RealEnum::Exact(f) => Ok(RealEnum::Exact(f.sqrt()?)),
            RealEnum::Approx(f) => Ok(RealEnum::Approx(f.approx_sqrt(0)?)),
            RealEnum::CannotCombineExactAndApprox => {
                Err(anyhow!("cannot combine exact and approximate arithmetic"))
            }
        }
    }
}

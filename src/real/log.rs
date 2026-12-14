use crate::{
    Log, Signed,
    real::{real_enum::RealEnum, real_exact::RealExact, real_f64::RealF64},
};
use anyhow::{Result, anyhow};
use hyperreal::Real;

impl Log<RealExact> for RealExact {
    fn log(self) -> Result<Self>
    where
        Self: Sized,
    {
        Ok(Self(Log::log(self.0)?))
    }

    fn n_log_n(self) -> Result<Self>
    where
        Self: Sized,
    {
        Ok(Self(Log::n_log_n(self.0)?))
    }
}

impl Log<RealF64> for RealF64 {
    fn log(self) -> Result<Self>
    where
        Self: Sized,
    {
        Ok(Self(Log::log(self.0)?))
    }

    fn n_log_n(self) -> Result<Self>
    where
        Self: Sized,
    {
        Ok(Self(Log::n_log_n(self.0)?))
    }
}

impl Log<RealEnum> for RealEnum {
    fn log(self) -> Result<Self>
    where
        Self: Sized,
    {
        match self {
            Self::Exact(f) => Ok(Self::Exact(Log::log(f)?)),
            Self::Approx(f) => Ok(Self::Approx(Log::log(f)?)),
            Self::CannotCombineExactAndApprox => {
                Err(anyhow!("Cannot combine exact and approximate arithmetic."))
            }
        }
    }

    fn n_log_n(self) -> Result<Self>
    where
        Self: Sized,
    {
        match self {
            Self::Exact(f) => Ok(Self::Exact(Log::n_log_n(f)?)),
            Self::Approx(f) => Ok(Self::Approx(Log::n_log_n(f)?)),
            Self::CannotCombineExactAndApprox => {
                Err(anyhow!("Cannot combine exact and approximate arithmetic."))
            }
        }
    }
}

impl Log<Real> for Real {
    fn log(self) -> Result<Real>
    where
        Self: Sized,
    {
        Ok(self.log2()?)
    }

    fn n_log_n(self) -> Result<Real>
    where
        Self: Sized,
    {
        Ok(self.clone().log2()? * self)
    }
}

impl Log<f64> for f64 {
    fn log(self) -> Result<f64>
    where
        Self: Sized,
    {
        if self.is_not_positive() {
            return Err(anyhow!("Can only take a logarithm of a positive number."));
        }
        Ok(self.log2())
    }

    fn n_log_n(self) -> Result<f64>
    where
        Self: Sized,
    {
        if self.is_not_positive() {
            return Err(anyhow!("Can only take a logarithm of a positive number."));
        }
        Ok(self * self.log2())
    }
}

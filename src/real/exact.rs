use crate::{
    exact::MaybeExact,
    is_exact_globally,
    real::{real_enum::RealEnum, real_exact::RealExact, real_f64::RealF64},
};
use anyhow::{Result, anyhow};
use hyperreal::Real;

impl MaybeExact for RealF64 {
    type Approximate = f64;
    type Exact = Real;

    fn is_exact(&self) -> bool {
        false
    }

    fn approx_ref(&self) -> Result<&f64> {
        Ok(&self.0)
    }

    fn exact_ref(&self) -> Result<&Self::Exact> {
        Err(anyhow!("cannot extract a fraction from a float"))
    }

    fn approx(self) -> Result<f64> {
        Ok(self.0)
    }

    fn exact(self) -> Result<Self::Exact> {
        Err(anyhow!("cannot extract a fraction from a float"))
    }

    fn try_to_exact(_: Self::Exact) -> Result<Self> {
        Err(anyhow!("cannot put fraction in a float"))
    }

    fn try_to_approx(approx: Self::Approximate) -> Result<Self> {
        Ok(Self(approx))
    }
}

impl MaybeExact for RealExact {
    type Approximate = f64;
    type Exact = Real;

    fn is_exact(&self) -> bool {
        true
    }

    fn approx_ref(&self) -> Result<&f64> {
        Err(anyhow!("cannot extract a float from a fraction"))
    }

    fn exact_ref(&self) -> Result<&Real> {
        Ok(&self.0)
    }

    fn approx(self) -> Result<f64> {
        Err(anyhow!("cannot extract a float from a fraction"))
    }

    fn exact(self) -> Result<Real> {
        Ok(self.0)
    }

    fn try_to_exact(exact: Self::Exact) -> Result<Self> {
        Ok(Self(exact))
    }

    fn try_to_approx(_: Self::Approximate) -> Result<Self> {
        Err(anyhow!("cannot put float in a fraction"))
    }
}

impl MaybeExact for RealEnum {
    type Approximate = f64;
    type Exact = Real;

    fn is_exact(&self) -> bool {
        match self {
            Self::Exact(_) => true,
            Self::Approx(_) => false,
            Self::CannotCombineExactAndApprox => false,
        }
    }

    fn approx_ref(&self) -> Result<&f64> {
        match self {
            Self::Exact(_) => Err(anyhow!("cannot extract a float from a fraction")),
            Self::Approx(f) => Ok(f),
            Self::CannotCombineExactAndApprox => {
                Err(anyhow!("cannot combine exact and approximate arithmetic"))
            }
        }
    }

    fn exact_ref(&self) -> Result<&Real> {
        match self {
            Self::Exact(f) => Ok(f),
            Self::Approx(_) => Err(anyhow!("cannot extract a fraction from a float")),
            Self::CannotCombineExactAndApprox => {
                Err(anyhow!("cannot combine exact and approximate arithmetic"))
            }
        }
    }

    fn approx(self) -> Result<f64> {
        match self {
            Self::Exact(_) => Err(anyhow!("cannot extract a float from a fraction")),
            Self::Approx(f) => Ok(f),
            Self::CannotCombineExactAndApprox => {
                Err(anyhow!("cannot combine exact and approximate arithmetic"))
            }
        }
    }

    fn exact(self) -> Result<Real> {
        match self {
            Self::Exact(f) => Ok(f),
            Self::Approx(_) => Err(anyhow!("cannot extract a fraction from a float")),
            Self::CannotCombineExactAndApprox => {
                Err(anyhow!("cannot combine exact and approximate arithmetic"))
            }
        }
    }

    fn try_to_exact(exact: <Self as MaybeExact>::Exact) -> Result<Self> {
        if is_exact_globally() {
            Ok(Self::Exact(exact))
        } else {
            Err(anyhow!("cannot put float in a fraction"))
        }
    }

    fn try_to_approx(approx: Self::Approximate) -> Result<Self> {
        if !is_exact_globally() {
            Ok(Self::Approx(approx))
        } else {
            Err(anyhow!("cannot put fraction in a float"))
        }
    }
}

impl MaybeExact for Real {
    type Approximate = f64;
    type Exact = Real;

    fn is_exact(&self) -> bool {
        true
    }

    fn approx_ref(&self) -> Result<&Self::Approximate> {
        Err(anyhow!("cannot extract a float from a fraction"))
    }

    fn exact_ref(&self) -> Result<&Self::Exact> {
        Ok(self)
    }

    fn approx(self) -> Result<Self::Approximate> {
        Err(anyhow!(
            "cannot extract an approximate float from an fraction"
        ))
    }

    fn exact(self) -> Result<Self::Exact> {
        Ok(self)
    }

    fn try_to_exact(exact: Self::Exact) -> Result<Self> {
        Ok(exact)
    }

    fn try_to_approx(_: Self::Approximate) -> Result<Self> {
        Err(anyhow!("cannot put float in a fraction"))
    }
}

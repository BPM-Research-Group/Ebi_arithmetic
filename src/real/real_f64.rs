use anyhow::{Context, Error, anyhow};
use hyperreal::Real;
use std::str::FromStr;

use crate::{ebi_real::FractionToReal, fraction::fraction_f64::FractionF64};

#[derive(Debug, Clone, PartialEq)]
/// An apprixmate real number.
pub struct RealF64(pub(crate) f64);

//======================== from ========================//

impl FromStr for RealF64 {
    type Err = Error;

    fn from_str(s: &str) -> std::prelude::v1::Result<Self, Self::Err> {
        //parse as float
        if let Ok(f) = s.parse::<f64>() {
            return Ok(Self(f));
        }

        //parse as exact real
        let real = s
            .parse::<Real>()
            .with_context(|| anyhow!("{s} was not recognised as a real number."))?;

        Ok(Self(real.to_f64_lossy().with_context(|| {
            anyhow!("Could not convert {s} into a f64 number.")
        })?))
    }
}

impl FractionToReal<FractionF64> for RealF64 {
    fn to_real(fraction: &FractionF64) -> Self {
        Self(fraction.0)
    }
}

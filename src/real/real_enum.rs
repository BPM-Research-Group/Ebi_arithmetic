use crate::{
    FractionToReal,
    fraction::FractionEnum,
    is_exact_globally,
    real::{
        real_exact::{RealExact, malachite_rational_to_hyperreal_rational},
        real_f64::RealF64,
    },
};
use anyhow::Error;
use hyperreal::Real;
use std::str::FromStr;

#[derive(Clone, Debug, PartialEq)]
#[allow(clippy::large_enum_variant)]
pub enum RealEnum {
    Exact(Real),
    Approx(f64),
    CannotCombineExactAndApprox,
}

impl RealEnum {
    /// Returns whether the two given reals are either both exact or both approximate
    pub(crate) fn matches(&self, rhs: &Self) -> bool {
        matches!(
            (self, rhs),
            (Self::Exact(_), Self::Exact(_)) | (Self::Approx(_), Self::Approx(_))
        )
    }
}

//======================== from ========================//

impl FromStr for RealEnum {
    type Err = Error;

    fn from_str(s: &str) -> std::prelude::v1::Result<Self, Self::Err> {
        if is_exact_globally() {
            Ok(RealEnum::Exact(RealExact::from_str(s)?.0))
        } else {
            Ok(RealEnum::Approx(RealF64::from_str(s)?.0))
        }
    }
}

impl FractionToReal<FractionEnum> for RealEnum {
    fn to_real(fraction: &FractionEnum) -> Self {
        match fraction {
            FractionEnum::Exact(rational) => {
                RealEnum::Exact(malachite_rational_to_hyperreal_rational(rational).into())
            }
            FractionEnum::Approx(f) => RealEnum::Approx(*f),
            FractionEnum::CannotCombineExactAndApprox => RealEnum::CannotCombineExactAndApprox,
        }
    }
}

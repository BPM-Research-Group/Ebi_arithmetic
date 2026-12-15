use anyhow::{Context, Error, anyhow};
use hyperreal::Real;
use std::str::FromStr;

#[derive(Debug, PartialEq, Clone)]
/// An exact real number.
pub struct RealExact(pub(crate) Real);

//======================== from ========================//

impl FromStr for RealExact {
    type Err = Error;

    fn from_str(s: &str) -> std::prelude::v1::Result<Self, Self::Err> {
        s.parse()
            .with_context(|| anyhow!("{s} was not recognised as a real number."))
    }
}

use anyhow::{Context, Error, anyhow};
use hyperreal::{Rational, Real};
use malachite::base::num::arithmetic::traits::Sign;
use num_bigint::{BigInt, BigUint};
use std::{cmp::Ordering, str::FromStr};

use crate::{ebi_real::FractionToReal, fraction::fraction_exact::FractionExact};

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

impl FractionToReal<FractionExact> for RealExact {
    fn to_real(fraction: &FractionExact) -> Self {
        Self(malachite_rational_to_hyperreal_rational(&fraction.0).into())
    }
}

pub(crate) fn malachite_rational_to_hyperreal_rational(
    malachite_rational: &malachite::Rational,
) -> Rational {
    match malachite_rational.sign() {
        Ordering::Less => {
            //negative
            let num = if let Ok(num) = u128::try_from(malachite_rational.numerator_ref()) {
                BigUint::from(num)
            } else {
                malachite_rational
                    .numerator_ref()
                    .to_string()
                    .parse()
                    .unwrap()
            };

            let den = if let Ok(den) = u128::try_from(malachite_rational.denominator_ref()) {
                BigUint::from(den)
            } else {
                malachite_rational
                    .denominator_ref()
                    .to_string()
                    .parse()
                    .unwrap()
            };

            Rational::from_bigint_fraction(-BigInt::from(num), den)
                .unwrap()
        }
        Ordering::Equal => Rational::zero(),
        Ordering::Greater => {
            //positive
            let num = if let Ok(num) = u128::try_from(malachite_rational.numerator_ref()) {
                BigUint::from(num)
            } else {
                malachite_rational
                    .numerator_ref()
                    .to_string()
                    .parse()
                    .unwrap()
            };

            let den = if let Ok(den) = u128::try_from(malachite_rational.denominator_ref()) {
                BigUint::from(den)
            } else {
                malachite_rational
                    .denominator_ref()
                    .to_string()
                    .parse()
                    .unwrap()
            };

            Rational::from_bigint_fraction(num.into(), den)
                .unwrap()
        }
    }
}

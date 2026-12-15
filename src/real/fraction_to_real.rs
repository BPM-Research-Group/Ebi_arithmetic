use std::cmp::Ordering;

use hyperreal::Rational;
use malachite::base::num::arithmetic::traits::Sign;
use num_bigint::{BigInt, BigUint};

use crate::{
    FractionToReal,
    fraction::{FractionEnum, FractionExact},
    real::{RealEnum, RealExact},
};

impl FractionToReal for FractionEnum {
    type O = RealEnum;

    fn to_real(&self) -> RealEnum {
        match self {
            FractionEnum::Exact(rational) => RealEnum::Exact(rational.to_real().into()),
            FractionEnum::Approx(f) => RealEnum::Approx(*f),
            FractionEnum::CannotCombineExactAndApprox => RealEnum::CannotCombineExactAndApprox,
        }
    }
}

impl FractionToReal for FractionExact {
    type O = RealExact;

    fn to_real(&self) -> RealExact {
        RealExact(self.0.to_real().into())
    }
}

impl FractionToReal for malachite::Rational {
    type O = Rational;

    fn to_real(&self) -> Self::O {
        match self.sign() {
            Ordering::Less => {
                //negative
                let num = if let Ok(num) = u128::try_from(self.numerator_ref()) {
                    BigUint::from(num)
                } else {
                    self.numerator_ref().to_string().parse().unwrap()
                };

                let den = if let Ok(den) = u128::try_from(self.denominator_ref()) {
                    BigUint::from(den)
                } else {
                    self.denominator_ref().to_string().parse().unwrap()
                };

                Rational::from_bigint_fraction(-BigInt::from(num), den).unwrap()
            }
            Ordering::Equal => Rational::zero(),
            Ordering::Greater => {
                //positive
                let num = if let Ok(num) = u128::try_from(self.numerator_ref()) {
                    BigUint::from(num)
                } else {
                    self.numerator_ref().to_string().parse().unwrap()
                };

                let den = if let Ok(den) = u128::try_from(self.denominator_ref()) {
                    BigUint::from(den)
                } else {
                    self.denominator_ref().to_string().parse().unwrap()
                };

                Rational::from_bigint_fraction(num.into(), den).unwrap()
            }
        }
    }
}

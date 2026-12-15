use crate::{
    FractionToReal, Zero,
    fraction::{FractionEnum, FractionExact, FractionF64},
    real::{RealEnum, RealExact, RealF64},
};
use hyperreal::Rational;
use malachite::base::num::arithmetic::traits::Sign;
use num_bigint::{BigInt, BigUint};
use std::cmp::Ordering;

impl FractionToReal for FractionEnum {
    type O = RealEnum;

    fn to_real(&self) -> RealEnum {
        match self {
            FractionEnum::Exact(rational) => RealEnum::Exact(rational.to_real().0),
            FractionEnum::Approx(f) => RealEnum::Approx(*f),
            FractionEnum::CannotCombineExactAndApprox => RealEnum::CannotCombineExactAndApprox,
        }
    }
}

impl FractionToReal for FractionExact {
    type O = RealExact;

    fn to_real(&self) -> RealExact {
        self.0.to_real()
    }
}

impl FractionToReal for malachite::Rational {
    type O = RealExact;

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

                RealExact(
                    Rational::from_bigint_fraction(-BigInt::from(num), den)
                        .unwrap()
                        .into(),
                )
            }
            Ordering::Equal => RealExact::zero(),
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

                RealExact(
                    Rational::from_bigint_fraction(num.into(), den)
                        .unwrap()
                        .into(),
                )
            }
        }
    }
}

impl FractionToReal for FractionF64 {
    type O = RealF64;

    fn to_real(&self) -> RealF64 {
        RealF64(self.0)
    }
}

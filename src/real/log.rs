mod exact {
    use crate::{FractionToReal, LogOf, fraction::FractionExact, real::RealExact};
    use anyhow::Result;
    use hyperreal::{Rational, Real};

    impl LogOf<FractionExact> for RealExact {
        fn log_of(argument: FractionExact) -> Result<Self>
        where
            Self: Sized,
        {
            Self::log_of(argument.to_real())
        }

        fn n_log_n_of(argument: FractionExact) -> Result<Self>
        where
            Self: Sized,
        {
            Self::n_log_n_of(argument.to_real())
        }
    }

    impl LogOf<RealExact> for RealExact {
        fn log_of(argument: RealExact) -> Result<Self>
        where
            Self: Sized,
        {
            Ok(RealExact(hyperreal::Real::log_of(argument.0)?))
        }

        fn n_log_n_of(argument: RealExact) -> Result<Self>
        where
            Self: Sized,
        {
            Ok(RealExact(hyperreal::Real::n_log_n_of(argument.0)?))
        }
    }

    impl LogOf<Real> for Real {
        fn log_of(argument: Real) -> Result<Self>
        where
            Self: Sized,
        {
            Ok(argument.log2()?)
        }

        fn n_log_n_of(argument: Real) -> Result<Self>
        where
            Self: Sized,
        {
            Ok(argument.clone() * argument.log2()?)
        }
    }

    impl LogOf<Rational> for Real {
        fn log_of(argument: Rational) -> Result<Self>
        where
            Self: Sized,
        {
            Ok(Real::from(argument).log2()?)
        }

        fn n_log_n_of(argument: Rational) -> Result<Self>
        where
            Self: Sized,
        {
            Ok(Real::from(argument.clone()) * Real::from(argument).log2()?)
        }
    }

    impl LogOf<malachite::Rational> for Real {
        fn log_of(argument: malachite::Rational) -> Result<Self>
        where
            Self: Sized,
        {
            Real::log_of(argument.to_real())
        }

        fn n_log_n_of(argument: malachite::Rational) -> Result<Self>
        where
            Self: Sized,
        {
            Real::n_log_n_of(argument.to_real())
        }
    }
}

mod approximate {
    use crate::{LogOf, Signed, fraction::FractionF64, real::RealF64};
    use anyhow::{Result, anyhow};

    impl LogOf<FractionF64> for RealF64 {
        fn log_of(argument: FractionF64) -> Result<Self>
        where
            Self: Sized,
        {
            Ok(Self(f64::log_of(argument.0)?))
        }

        fn n_log_n_of(argument: FractionF64) -> Result<Self>
        where
            Self: Sized,
        {
            Ok(Self(f64::n_log_n_of(argument.0)?))
        }
    }

    impl LogOf<f64> for f64 {
        fn log_of(argument: f64) -> Result<Self>
        where
            Self: Sized,
        {
            if argument.is_not_positive() {
                return Err(anyhow!("Can only take a logarithm of a positive number."));
            }
            Ok(argument.log2())
        }

        fn n_log_n_of(argument: f64) -> Result<Self>
        where
            Self: Sized,
        {
            if argument.is_not_positive() {
                return Err(anyhow!("Can only take a logarithm of a positive number."));
            }
            Ok(argument * argument.log2())
        }
    }
}

mod mixed {
    use crate::{LogOf, fraction::FractionEnum, real::RealEnum};
    use anyhow::{Result, anyhow};
    use hyperreal::Real;

    impl LogOf<FractionEnum> for RealEnum {
        fn log_of(argument: FractionEnum) -> Result<Self>
        where
            Self: Sized,
        {
            match argument {
                FractionEnum::Exact(f) => Ok(Self::Exact(Real::log_of(f)?)),
                FractionEnum::Approx(f) => Ok(Self::Approx(f64::log_of(f)?)),
                FractionEnum::CannotCombineExactAndApprox => {
                    Err(anyhow!("Cannot combine exact and approximate arithmetic."))
                }
            }
        }

        fn n_log_n_of(argument: FractionEnum) -> Result<Self>
        where
            Self: Sized,
        {
            match argument {
                FractionEnum::Exact(f) => Ok(Self::Exact(Real::n_log_n_of(f)?)),
                FractionEnum::Approx(f) => Ok(Self::Approx(f64::n_log_n_of(f)?)),
                FractionEnum::CannotCombineExactAndApprox => {
                    Err(anyhow!("Cannot combine exact and approximate arithmetic."))
                }
            }
        }
    }
}

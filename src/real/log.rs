mod exact {
    use crate::{FractionToReal, LogOf, fraction::FractionExact, real::RealExact};
    use anyhow::Result;
    use hyperreal::Real;

    impl LogOf<Real> for RealExact {
        fn log_of(argument: Real) -> Result<RealExact>
        where
            Self: Sized,
        {
            Ok(RealExact(argument.log2()?))
        }

        fn n_log_n_of(argument: Real) -> Result<RealExact>
        where
            Self: Sized,
        {
            Ok(RealExact(argument.clone() * argument.log2()?))
        }
    }

    impl LogOf<FractionExact> for RealExact {
        fn log_of(argument: FractionExact) -> Result<RealExact>
        where
            Self: Sized,
        {
            RealExact::log_of(argument.to_real())
        }

        fn n_log_n_of(argument: FractionExact) -> Result<RealExact>
        where
            Self: Sized,
        {
            RealExact::n_log_n_of(argument.to_real())
        }
    }

    impl LogOf<RealExact> for RealExact {
        fn log_of(argument: Self) -> Result<RealExact>
        where
            Self: Sized,
        {
            RealExact::log_of(argument.0)
        }

        fn n_log_n_of(argument: Self) -> Result<RealExact>
        where
            Self: Sized,
        {
            RealExact::n_log_n_of(argument.0)
        }
    }

    impl LogOf<malachite::Rational> for RealExact {
        fn log_of(argument: malachite::Rational) -> Result<RealExact>
        where
            Self: Sized,
        {
            RealExact::log_of(argument.to_real())
        }

        fn n_log_n_of(argument: malachite::Rational) -> Result<RealExact>
        where
            Self: Sized,
        {
            RealExact::n_log_n_of(argument.to_real())
        }
    }
}

mod approximate {
    use crate::{FractionToReal, LogOf, Signed, fraction::FractionF64, real::RealF64};
    use anyhow::{Result, anyhow};

    impl LogOf<f64> for RealF64 {
        fn log_of(argument: f64) -> Result<RealF64>
        where
            Self: Sized,
        {
            if argument.is_not_positive() {
                return Err(anyhow!("Can only take a logarithm of a positive number."));
            }
            Ok(RealF64(argument.log2()))
        }

        fn n_log_n_of(argument: f64) -> Result<RealF64>
        where
            Self: Sized,
        {
            if argument.is_not_positive() {
                return Err(anyhow!("Can only take a logarithm of a positive number."));
            }
            Ok(RealF64(argument * argument.log2()))
        }
    }

    impl LogOf<RealF64> for RealF64 {
        fn log_of(argument: Self) -> Result<RealF64>
        where
            Self: Sized,
        {
            LogOf::log_of(argument.0)
        }

        fn n_log_n_of(argument: Self) -> Result<RealF64>
        where
            Self: Sized,
        {
            LogOf::n_log_n_of(argument.0)
        }
    }

    impl LogOf<FractionF64> for RealF64 {
        fn log_of(argument: FractionF64) -> Result<RealF64>
        where
            Self: Sized,
        {
            RealF64::log_of(argument.to_real())
        }

        fn n_log_n_of(argument: FractionF64) -> Result<RealF64>
        where
            Self: Sized,
        {
            RealF64::log_of(argument.to_real())
        }
    }
}

mod mixed {
    use crate::{FractionToReal, LogOf, Signed, fraction::FractionEnum, real::RealEnum};
    use anyhow::{Result, anyhow};
    use hyperreal::Real;

    impl LogOf<RealEnum> for RealEnum {
        fn log_of(argument: Self) -> Result<RealEnum>
        where
            Self: Sized,
        {
            match argument {
                RealEnum::Exact(real) => LogOf::log_of(real),
                RealEnum::Approx(f) => LogOf::log_of(f),
                RealEnum::CannotCombineExactAndApprox => {
                    Err(anyhow!("Cannot combine exact and approximate arithmetic."))
                }
            }
        }

        fn n_log_n_of(argument: Self) -> Result<RealEnum>
        where
            Self: Sized,
        {
            match argument {
                RealEnum::Exact(real) => LogOf::n_log_n_of(real),
                RealEnum::Approx(f) => LogOf::n_log_n_of(f),
                RealEnum::CannotCombineExactAndApprox => {
                    Err(anyhow!("Cannot combine exact and approximate arithmetic."))
                }
            }
        }
    }

    impl LogOf<FractionEnum> for RealEnum {
        fn log_of(argument: FractionEnum) -> Result<RealEnum>
        where
            Self: Sized,
        {
            match argument {
                FractionEnum::Exact(rational) => LogOf::log_of(rational.to_real().0),
                FractionEnum::Approx(f) => LogOf::log_of(f),
                FractionEnum::CannotCombineExactAndApprox => todo!(),
            }
        }

        fn n_log_n_of(argument: FractionEnum) -> Result<RealEnum>
        where
            Self: Sized,
        {
            match argument {
                FractionEnum::Exact(rational) => LogOf::n_log_n_of(rational.to_real().0),
                FractionEnum::Approx(f) => LogOf::n_log_n_of(f),
                FractionEnum::CannotCombineExactAndApprox => todo!(),
            }
        }
    }

    impl LogOf<Real> for RealEnum {
        fn log_of(argument: Real) -> Result<RealEnum>
        where
            Self: Sized,
        {
            Ok(RealEnum::Exact(argument.log2()?))
        }

        fn n_log_n_of(argument: Real) -> Result<RealEnum>
        where
            Self: Sized,
        {
            Ok(RealEnum::Exact(argument.clone() * argument.log2()?))
        }
    }

    impl LogOf<f64> for RealEnum {
        fn log_of(argument: f64) -> Result<RealEnum>
        where
            Self: Sized,
        {
            if argument.is_not_positive() {
                return Err(anyhow!("Can only take a logarithm of a positive number."));
            }
            Ok(RealEnum::Approx(argument.log2()))
        }

        fn n_log_n_of(argument: f64) -> Result<RealEnum>
        where
            Self: Sized,
        {
            if argument.is_not_positive() {
                return Err(anyhow!("Can only take a logarithm of a positive number."));
            }
            Ok(RealEnum::Approx(argument * argument.log2()))
        }
    }
}

mod primitive {
    use crate::{
        LogOf, is_exact_globally,
        real::{RealEnum, RealExact, RealF64},
    };
    use anyhow::Result;
    use hyperreal::Real;

    macro_rules! primitive {
        ($t:ty) => {
            impl LogOf<$t> for RealExact {
                fn log_of(argument: $t) -> Result<RealExact>
                where
                    Self: Sized,
                {
                    RealExact::log_of(Real::from(argument))
                }

                fn n_log_n_of(argument: $t) -> Result<RealExact>
                where
                    Self: Sized,
                {
                    RealExact::log_of(Real::from(argument))
                }
            }

            impl LogOf<$t> for RealF64 {
                fn log_of(argument: $t) -> Result<Self>
                where
                    Self: Sized,
                {
                    RealF64::log_of(argument as f64)
                }

                fn n_log_n_of(argument: $t) -> Result<Self>
                where
                    Self: Sized,
                {
                    RealF64::n_log_n_of(argument as f64)
                }
            }

            impl LogOf<$t> for RealEnum {
                fn log_of(argument: $t) -> Result<Self>
                where
                    Self: Sized,
                {
                    if is_exact_globally() {
                        RealEnum::log_of(Real::from(argument))
                    } else {
                        RealEnum::log_of(argument as f64)
                    }
                }

                fn n_log_n_of(argument: $t) -> Result<Self>
                where
                    Self: Sized,
                {
                    if is_exact_globally() {
                        RealEnum::n_log_n_of(Real::from(argument))
                    } else {
                        RealEnum::n_log_n_of(argument as f64)
                    }
                }
            }
        };
    }
    primitive!(u8);
    primitive!(u16);
    primitive!(u32);
    primitive!(u64);
    primitive!(u128);
    primitive!(i8);
    primitive!(i16);
    primitive!(i32);
    primitive!(i64);
    primitive!(i128);

    impl LogOf<usize> for RealExact {
        fn log_of(argument: usize) -> Result<Self>
        where
            Self: Sized,
        {
            RealExact::log_of(argument as u64)
        }

        fn n_log_n_of(argument: usize) -> Result<Self>
        where
            Self: Sized,
        {
            RealExact::n_log_n_of(argument as u64)
        }
    }

    impl LogOf<usize> for RealF64 {
        fn log_of(argument: usize) -> Result<Self>
        where
            Self: Sized,
        {
            RealF64::log_of(argument as u64)
        }

        fn n_log_n_of(argument: usize) -> Result<Self>
        where
            Self: Sized,
        {
            RealF64::n_log_n_of(argument as u64)
        }
    }

    impl LogOf<usize> for RealEnum {
        fn log_of(argument: usize) -> Result<Self>
        where
            Self: Sized,
        {
            RealEnum::log_of(argument as u64)
        }

        fn n_log_n_of(argument: usize) -> Result<Self>
        where
            Self: Sized,
        {
            RealEnum::n_log_n_of(argument as u64)
        }
    }
}

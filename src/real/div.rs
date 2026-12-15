mod real_exact {
    use crate::real::real_exact::RealExact;
    use anyhow::Result;
    use std::{
        borrow::Borrow,
        ops::{Div, DivAssign},
    };

    impl Div for RealExact {
        type Output = Result<RealExact>;

        fn div(self, rhs: Self) -> Self::Output {
            Ok(RealExact(self.0.div(rhs.0)?))
        }
    }

    impl Div<&RealExact> for &RealExact {
        type Output = Result<RealExact>;

        fn div(self, rhs: &RealExact) -> Self::Output {
            Ok(RealExact(self.0.clone().div(&rhs.0)?))
        }
    }

    impl Div<&RealExact> for RealExact {
        type Output = Result<RealExact>;

        fn div(self, rhs: &RealExact) -> Self::Output {
            Ok(RealExact(self.0.div(&rhs.0)?))
        }
    }

    impl<T> DivAssign<T> for RealExact
    where
        T: Borrow<RealExact>,
    {
        fn div_assign(&mut self, rhs: T) {
            let rhs = rhs.borrow();
            let (RealExact(x), RealExact(y)) = (self, rhs);
            x.div_assign(y)
        }
    }
}

mod real_f64 {
    use crate::real::real_f64::RealF64;
    use anyhow::Result;
    use std::{
        borrow::Borrow,
        ops::{Div, DivAssign},
    };

    impl Div<&RealF64> for &RealF64 {
        type Output = Result<RealF64>;

        fn div(self, rhs: &RealF64) -> Self::Output {
            Ok(RealF64(self.0.div(rhs.0)))
        }
    }

    impl Div<RealF64> for RealF64 {
        type Output = Result<RealF64>;

        fn div(self, rhs: RealF64) -> Self::Output {
            Ok(RealF64(self.0.div(rhs.0)))
        }
    }

    impl Div<&RealF64> for RealF64 {
        type Output = Result<RealF64>;

        fn div(self, rhs: &RealF64) -> Self::Output {
            Ok(RealF64(self.0.div(rhs.0)))
        }
    }

    impl<T> DivAssign<T> for RealF64
    where
        T: Borrow<RealF64>,
    {
        fn div_assign(&mut self, rhs: T) {
            let rhs = rhs.borrow();
            self.0.div_assign(rhs.0)
        }
    }

    impl DivAssign<f64> for RealF64 {
        fn div_assign(&mut self, rhs: f64) {
            self.0 /= rhs
        }
    }
}

mod real_enum {
    use crate::real::real_enum::RealEnum;
    use anyhow::{Result, anyhow};
    use std::{
        borrow::Borrow,
        ops::{Div, DivAssign},
    };

    impl Div<&RealEnum> for RealEnum {
        type Output = Result<RealEnum>;

        fn div(self, rhs: &RealEnum) -> Self::Output {
            match (self, rhs) {
                (RealEnum::Exact(x), RealEnum::Exact(y)) => Ok(RealEnum::Exact(x.div(y)?)),
                (RealEnum::Approx(x), RealEnum::Approx(y)) => Ok(RealEnum::Approx(x.div(y))),
                _ => Err(anyhow!("Cannot combine exact and approximate arithmetic.")),
            }
        }
    }

    impl Div<&RealEnum> for &RealEnum {
        type Output = Result<RealEnum>;

        fn div(self, rhs: &RealEnum) -> Self::Output {
            match (self, rhs) {
                (RealEnum::Exact(x), RealEnum::Exact(y)) => Ok(RealEnum::Exact(x.div(y)?)),
                (RealEnum::Approx(x), RealEnum::Approx(y)) => Ok(RealEnum::Approx(x.div(y))),
                _ => Err(anyhow!("Cannot combine exact and approximate arithmetic.")),
            }
        }
    }

    impl Div<RealEnum> for RealEnum {
        type Output = Result<RealEnum>;

        fn div(self, rhs: RealEnum) -> Self::Output {
            match (self, rhs) {
                (RealEnum::Exact(x), RealEnum::Exact(y)) => Ok(RealEnum::Exact(x.div(y)?)),
                (RealEnum::Approx(x), RealEnum::Approx(y)) => Ok(RealEnum::Approx(x.div(y))),
                _ => Err(anyhow!("Cannot combine exact and approximate arithmetic.")),
            }
        }
    }

    impl<T> DivAssign<T> for RealEnum
    where
        T: Borrow<RealEnum>,
    {
        fn div_assign(&mut self, rhs: T) {
            let rhs = rhs.borrow();

            if self.matches(rhs) {
                match (self, rhs) {
                    (RealEnum::Exact(x), RealEnum::Exact(y)) => x.div_assign(y),
                    (RealEnum::Approx(x), RealEnum::Approx(y)) => x.div_assign(y),
                    _ => {}
                };
            } else {
                *self = RealEnum::CannotCombineExactAndApprox
            }
        }
    }
}

mod primitives {
    use crate::real::{real_enum::RealEnum, real_exact::RealExact, real_f64::RealF64};
    use std::ops::DivAssign;

    macro_rules! divassign_primitive {
        ($t:ty) => {
            impl DivAssign<$t> for RealExact {
                fn div_assign(&mut self, rhs: $t) {
                    self.0.div_assign(hyperreal::Real::from(rhs))
                }
            }

            impl DivAssign<$t> for RealF64 {
                fn div_assign(&mut self, rhs: $t) {
                    self.div_assign(rhs as f64)
                }
            }

            impl DivAssign<$t> for RealEnum {
                fn div_assign(&mut self, rhs: $t) {
                    match self {
                        Self::Exact(lp) => lp.div_assign(hyperreal::Real::from(rhs)),
                        Self::Approx(lp) => lp.div_assign(rhs as f64),
                        Self::CannotCombineExactAndApprox => {}
                    }
                }
            }
        };
    }
    divassign_primitive!(u128);
    divassign_primitive!(u64);
    divassign_primitive!(u32);
    divassign_primitive!(u16);
    divassign_primitive!(u8);
    divassign_primitive!(i128);
    divassign_primitive!(i64);
    divassign_primitive!(i32);
    divassign_primitive!(i16);
    divassign_primitive!(i8);

    impl DivAssign<usize> for RealEnum {
        fn div_assign(&mut self, rhs: usize) {
            match self {
                Self::Exact(lp) => lp.div_assign(hyperreal::Real::from(rhs as u64)),
                Self::Approx(lp) => lp.div_assign(rhs as f64),
                Self::CannotCombineExactAndApprox => {}
            }
        }
    }

    impl DivAssign<usize> for RealF64 {
        fn div_assign(&mut self, rhs: usize) {
            self.div_assign(rhs as f64)
        }
    }

    impl DivAssign<usize> for RealExact {
        fn div_assign(&mut self, rhs: usize) {
            self.0.div_assign(hyperreal::Real::from(rhs as u64));
        }
    }
}

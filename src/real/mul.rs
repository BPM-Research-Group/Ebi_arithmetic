mod real_exact {
    use crate::real::real_exact::RealExact;
    use std::{
        borrow::Borrow,
        ops::{Mul, MulAssign},
    };

    impl Mul for RealExact {
        type Output = RealExact;

        fn mul(self, rhs: Self) -> Self::Output {
            RealExact(self.0 * rhs.0)
        }
    }

    impl Mul<&RealExact> for &RealExact {
        type Output = RealExact;

        fn mul(self, rhs: &RealExact) -> Self::Output {
            RealExact(&self.0 * &rhs.0)
        }
    }

    impl Mul<&RealExact> for RealExact {
        type Output = RealExact;

        fn mul(self, rhs: &RealExact) -> Self::Output {
            RealExact(&self.0 * &rhs.0)
        }
    }

    impl<T> MulAssign<T> for RealExact
    where
        T: Borrow<RealExact>,
    {
        fn mul_assign(&mut self, rhs: T) {
            let rhs = rhs.borrow();
            let (RealExact(x), RealExact(y)) = (self, rhs);
            x.mul_assign(y)
        }
    }
}

mod real_f64 {
    use crate::real::real_f64::RealF64;
    use std::{
        borrow::Borrow,
        ops::{Mul, MulAssign},
    };

    impl Mul<&RealF64> for &RealF64 {
        type Output = RealF64;

        fn mul(self, rhs: &RealF64) -> Self::Output {
            RealF64(self.0.mul(rhs.0))
        }
    }

    impl Mul<RealF64> for RealF64 {
        type Output = RealF64;

        fn mul(self, rhs: RealF64) -> Self::Output {
            RealF64(self.0.mul(rhs.0))
        }
    }

    impl Mul<&RealF64> for RealF64 {
        type Output = RealF64;

        fn mul(self, rhs: &RealF64) -> Self::Output {
            RealF64(self.0.mul(rhs.0))
        }
    }

    impl<T> MulAssign<T> for RealF64
    where
        T: Borrow<RealF64>,
    {
        fn mul_assign(&mut self, rhs: T) {
            let rhs = rhs.borrow();
            self.0.mul_assign(rhs.0)
        }
    }

    impl MulAssign<f64> for RealF64 {
        fn mul_assign(&mut self, rhs: f64) {
            self.0 *= rhs
        }
    }
}

mod real_enum {
    use crate::real::real_enum::RealEnum;
    use std::{
        borrow::Borrow,
        ops::{Mul, MulAssign},
    };

    impl Mul<&RealEnum> for RealEnum {
        type Output = RealEnum;

        fn mul(self, rhs: &RealEnum) -> Self::Output {
            match (self, rhs) {
                (RealEnum::Exact(x), RealEnum::Exact(y)) => RealEnum::Exact(x.mul(y)),
                (RealEnum::Approx(x), RealEnum::Approx(y)) => RealEnum::Approx(x.mul(y)),
                _ => RealEnum::CannotCombineExactAndApprox,
            }
        }
    }

    impl Mul<&RealEnum> for &RealEnum {
        type Output = RealEnum;

        fn mul(self, rhs: &RealEnum) -> Self::Output {
            match (self, rhs) {
                (RealEnum::Exact(x), RealEnum::Exact(y)) => RealEnum::Exact(x.mul(y)),
                (RealEnum::Approx(x), RealEnum::Approx(y)) => RealEnum::Approx(x.mul(y)),
                _ => RealEnum::CannotCombineExactAndApprox,
            }
        }
    }

    impl Mul<RealEnum> for RealEnum {
        type Output = RealEnum;

        fn mul(self, rhs: RealEnum) -> Self::Output {
            match (self, rhs) {
                (RealEnum::Exact(x), RealEnum::Exact(y)) => RealEnum::Exact(x.mul(y)),
                (RealEnum::Approx(x), RealEnum::Approx(y)) => RealEnum::Approx(x.mul(y)),
                _ => RealEnum::CannotCombineExactAndApprox,
            }
        }
    }

    impl<T> MulAssign<T> for RealEnum
    where
        T: Borrow<RealEnum>,
    {
        fn mul_assign(&mut self, rhs: T) {
            let rhs = rhs.borrow();

            if self.matches(rhs) {
                match (self, rhs) {
                    (RealEnum::Exact(x), RealEnum::Exact(y)) => x.mul_assign(y),
                    (RealEnum::Approx(x), RealEnum::Approx(y)) => x.mul_assign(y),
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
    use std::ops::MulAssign;

    macro_rules! mulassign_primitive {
        ($t:ty) => {
            impl MulAssign<$t> for RealExact {
                fn mul_assign(&mut self, rhs: $t) {
                    self.0.mul_assign(hyperreal::Real::from(rhs))
                }
            }

            impl MulAssign<$t> for RealF64 {
                fn mul_assign(&mut self, rhs: $t) {
                    self.mul_assign(rhs as f64)
                }
            }

            impl MulAssign<$t> for RealEnum {
                fn mul_assign(&mut self, rhs: $t) {
                    match self {
                        Self::Exact(lp) => lp.mul_assign(hyperreal::Real::from(rhs)),
                        Self::Approx(lp) => lp.mul_assign(rhs as f64),
                        Self::CannotCombineExactAndApprox => {}
                    }
                }
            }
        };
    }
    mulassign_primitive!(u128);
    mulassign_primitive!(u64);
    mulassign_primitive!(u32);
    mulassign_primitive!(u16);
    mulassign_primitive!(u8);
    mulassign_primitive!(i128);
    mulassign_primitive!(i64);
    mulassign_primitive!(i32);
    mulassign_primitive!(i16);
    mulassign_primitive!(i8);

    impl MulAssign<usize> for RealEnum {
        fn mul_assign(&mut self, rhs: usize) {
            match self {
                Self::Exact(lp) => lp.mul_assign(hyperreal::Real::from(rhs as u64)),
                Self::Approx(lp) => lp.mul_assign(rhs as f64),
                Self::CannotCombineExactAndApprox => {}
            }
        }
    }

    impl MulAssign<usize> for RealF64 {
        fn mul_assign(&mut self, rhs: usize) {
            self.mul_assign(rhs as f64)
        }
    }

    impl MulAssign<usize> for RealExact {
        fn mul_assign(&mut self, rhs: usize) {
            self.0.mul_assign(hyperreal::Real::from(rhs as u64));
        }
    }
}

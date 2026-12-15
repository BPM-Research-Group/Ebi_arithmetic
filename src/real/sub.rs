mod real_exact {
    use crate::real::real_exact::RealExact;
    use std::{
        borrow::Borrow,
        ops::{Sub, SubAssign},
    };

    impl Sub for RealExact {
        type Output = RealExact;

        fn sub(self, rhs: Self) -> Self::Output {
            RealExact(self.0 - rhs.0)
        }
    }

    impl Sub<&RealExact> for &RealExact {
        type Output = RealExact;

        fn sub(self, rhs: &RealExact) -> Self::Output {
            RealExact(&self.0 - &rhs.0)
        }
    }

    impl Sub<&RealExact> for RealExact {
        type Output = RealExact;

        fn sub(self, rhs: &RealExact) -> Self::Output {
            RealExact(&self.0 - &rhs.0)
        }
    }

    impl<T> SubAssign<T> for RealExact
    where
        T: Borrow<RealExact>,
    {
        fn sub_assign(&mut self, rhs: T) {
            let rhs = rhs.borrow();
            let (RealExact(x), RealExact(y)) = (self, rhs);
            x.sub_assign(y)
        }
    }
}

mod real_f64 {
    use crate::real::real_f64::RealF64;
    use std::{
        borrow::Borrow,
        ops::{Sub, SubAssign},
    };

    impl Sub<&RealF64> for &RealF64 {
        type Output = RealF64;

        fn sub(self, rhs: &RealF64) -> Self::Output {
            RealF64(self.0.sub(rhs.0))
        }
    }

    impl Sub<RealF64> for RealF64 {
        type Output = RealF64;

        fn sub(self, rhs: RealF64) -> Self::Output {
            RealF64(self.0.sub(rhs.0))
        }
    }

    impl Sub<&RealF64> for RealF64 {
        type Output = RealF64;

        fn sub(self, rhs: &RealF64) -> Self::Output {
            RealF64(self.0.sub(rhs.0))
        }
    }

    impl<T> SubAssign<T> for RealF64
    where
        T: Borrow<RealF64>,
    {
        fn sub_assign(&mut self, rhs: T) {
            let rhs = rhs.borrow();
            self.0.sub_assign(rhs.0)
        }
    }

    impl SubAssign<f64> for RealF64 {
        fn sub_assign(&mut self, rhs: f64) {
            self.0 -= rhs
        }
    }
}

mod real_enum {
    use crate::real::real_enum::RealEnum;
    use std::{
        borrow::Borrow,
        ops::{Sub, SubAssign},
    };

    impl Sub<&RealEnum> for RealEnum {
        type Output = RealEnum;

        fn sub(self, rhs: &RealEnum) -> Self::Output {
            match (self, rhs) {
                (RealEnum::Exact(x), RealEnum::Exact(y)) => RealEnum::Exact(x.sub(y)),
                (RealEnum::Approx(x), RealEnum::Approx(y)) => RealEnum::Approx(x.sub(y)),
                _ => RealEnum::CannotCombineExactAndApprox,
            }
        }
    }

    impl Sub<&RealEnum> for &RealEnum {
        type Output = RealEnum;

        fn sub(self, rhs: &RealEnum) -> Self::Output {
            match (self, rhs) {
                (RealEnum::Exact(x), RealEnum::Exact(y)) => RealEnum::Exact(x.sub(y)),
                (RealEnum::Approx(x), RealEnum::Approx(y)) => RealEnum::Approx(x.sub(y)),
                _ => RealEnum::CannotCombineExactAndApprox,
            }
        }
    }

    impl Sub<RealEnum> for RealEnum {
        type Output = RealEnum;

        fn sub(self, rhs: RealEnum) -> Self::Output {
            match (self, rhs) {
                (RealEnum::Exact(x), RealEnum::Exact(y)) => RealEnum::Exact(x.sub(y)),
                (RealEnum::Approx(x), RealEnum::Approx(y)) => RealEnum::Approx(x.sub(y)),
                _ => RealEnum::CannotCombineExactAndApprox,
            }
        }
    }

    impl<T> SubAssign<T> for RealEnum
    where
        T: Borrow<RealEnum>,
    {
        fn sub_assign(&mut self, rhs: T) {
            let rhs = rhs.borrow();

            if self.matches(rhs) {
                match (self, rhs) {
                    (RealEnum::Exact(x), RealEnum::Exact(y)) => x.sub_assign(y),
                    (RealEnum::Approx(x), RealEnum::Approx(y)) => x.sub_assign(y),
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
    use std::ops::SubAssign;

    macro_rules! subassign_primitive {
        ($t:ty) => {
            impl SubAssign<$t> for RealExact {
                fn sub_assign(&mut self, rhs: $t) {
                    self.0.sub_assign(hyperreal::Real::from(rhs))
                }
            }

            impl SubAssign<$t> for RealF64 {
                fn sub_assign(&mut self, rhs: $t) {
                    self.sub_assign(rhs as f64)
                }
            }

            impl SubAssign<$t> for RealEnum {
                fn sub_assign(&mut self, rhs: $t) {
                    match self {
                        Self::Exact(lp) => lp.sub_assign(hyperreal::Real::from(rhs)),
                        Self::Approx(lp) => lp.sub_assign(rhs as f64),
                        Self::CannotCombineExactAndApprox => {}
                    }
                }
            }
        };
    }
    subassign_primitive!(u128);
    subassign_primitive!(u64);
    subassign_primitive!(u32);
    subassign_primitive!(u16);
    subassign_primitive!(u8);
    subassign_primitive!(i128);
    subassign_primitive!(i64);
    subassign_primitive!(i32);
    subassign_primitive!(i16);
    subassign_primitive!(i8);

    impl SubAssign<usize> for RealEnum {
        fn sub_assign(&mut self, rhs: usize) {
            match self {
                Self::Exact(lp) => lp.sub_assign(hyperreal::Real::from(rhs as u64)),
                Self::Approx(lp) => lp.sub_assign(rhs as f64),
                Self::CannotCombineExactAndApprox => {}
            }
        }
    }

    impl SubAssign<usize> for RealF64 {
        fn sub_assign(&mut self, rhs: usize) {
            self.sub_assign(rhs as f64)
        }
    }

    impl SubAssign<usize> for RealExact {
        fn sub_assign(&mut self, rhs: usize) {
            self.0.sub_assign(hyperreal::Real::from(rhs as u64));
        }
    }
}

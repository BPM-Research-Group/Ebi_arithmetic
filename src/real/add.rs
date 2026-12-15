mod real_exact {
    use crate::real::real_exact::RealExact;
    use std::{
        borrow::Borrow,
        ops::{Add, AddAssign},
    };

    impl Add for RealExact {
        type Output = RealExact;

        fn add(self, rhs: Self) -> Self::Output {
            RealExact(self.0 + rhs.0)
        }
    }

    impl Add<&RealExact> for &RealExact {
        type Output = RealExact;

        fn add(self, rhs: &RealExact) -> Self::Output {
            RealExact(&self.0 + &rhs.0)
        }
    }

    impl Add<&RealExact> for RealExact {
        type Output = RealExact;

        fn add(self, rhs: &RealExact) -> Self::Output {
            RealExact(&self.0 + &rhs.0)
        }
    }

    impl<T> AddAssign<T> for RealExact
    where
        T: Borrow<RealExact>,
    {
        fn add_assign(&mut self, rhs: T) {
            let rhs = rhs.borrow();
            let (RealExact(x), RealExact(y)) = (self, rhs);
            x.add_assign(y)
        }
    }
}

mod real_f64 {
    use crate::real::real_f64::RealF64;
    use std::{
        borrow::Borrow,
        ops::{Add, AddAssign},
    };

    impl Add<&RealF64> for &RealF64 {
        type Output = RealF64;

        fn add(self, rhs: &RealF64) -> Self::Output {
            RealF64(self.0.add(rhs.0))
        }
    }

    impl Add<RealF64> for RealF64 {
        type Output = RealF64;

        fn add(self, rhs: RealF64) -> Self::Output {
            RealF64(self.0.add(rhs.0))
        }
    }

    impl Add<&RealF64> for RealF64 {
        type Output = RealF64;

        fn add(self, rhs: &RealF64) -> Self::Output {
            RealF64(self.0.add(rhs.0))
        }
    }

    impl<T> AddAssign<T> for RealF64
    where
        T: Borrow<RealF64>,
    {
        fn add_assign(&mut self, rhs: T) {
            let rhs = rhs.borrow();
            self.0.add_assign(rhs.0)
        }
    }

    impl AddAssign<f64> for RealF64 {
        fn add_assign(&mut self, rhs: f64) {
            self.0 += rhs
        }
    }
}

mod real_enum {
    use crate::real::real_enum::RealEnum;
    use std::{
        borrow::Borrow,
        ops::{Add, AddAssign},
    };

    impl Add<&RealEnum> for RealEnum {
        type Output = RealEnum;

        fn add(self, rhs: &RealEnum) -> Self::Output {
            match (self, rhs) {
                (RealEnum::Exact(x), RealEnum::Exact(y)) => RealEnum::Exact(x.add(y)),
                (RealEnum::Approx(x), RealEnum::Approx(y)) => RealEnum::Approx(x.add(y)),
                _ => RealEnum::CannotCombineExactAndApprox,
            }
        }
    }

    impl Add<&RealEnum> for &RealEnum {
        type Output = RealEnum;

        fn add(self, rhs: &RealEnum) -> Self::Output {
            match (self, rhs) {
                (RealEnum::Exact(x), RealEnum::Exact(y)) => RealEnum::Exact(x.add(y)),
                (RealEnum::Approx(x), RealEnum::Approx(y)) => RealEnum::Approx(x.add(y)),
                _ => RealEnum::CannotCombineExactAndApprox,
            }
        }
    }

    impl Add<RealEnum> for RealEnum {
        type Output = RealEnum;

        fn add(self, rhs: RealEnum) -> Self::Output {
            match (self, rhs) {
                (RealEnum::Exact(x), RealEnum::Exact(y)) => RealEnum::Exact(x.add(y)),
                (RealEnum::Approx(x), RealEnum::Approx(y)) => RealEnum::Approx(x.add(y)),
                _ => RealEnum::CannotCombineExactAndApprox,
            }
        }
    }

    impl<T> AddAssign<T> for RealEnum
    where
        T: Borrow<RealEnum>,
    {
        fn add_assign(&mut self, rhs: T) {
            let rhs = rhs.borrow();

            if self.matches(rhs) {
                match (self, rhs) {
                    (RealEnum::Exact(x), RealEnum::Exact(y)) => x.add_assign(y),
                    (RealEnum::Approx(x), RealEnum::Approx(y)) => x.add_assign(y),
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
    use std::ops::AddAssign;

    macro_rules! addassign_primitive {
        ($t:ty) => {
            impl AddAssign<$t> for RealExact {
                fn add_assign(&mut self, rhs: $t) {
                    self.0.add_assign(hyperreal::Real::from(rhs))
                }
            }

            impl AddAssign<$t> for RealF64 {
                fn add_assign(&mut self, rhs: $t) {
                    self.add_assign(rhs as f64)
                }
            }

            impl AddAssign<$t> for RealEnum {
                fn add_assign(&mut self, rhs: $t) {
                    match self {
                        Self::Exact(lp) => lp.add_assign(hyperreal::Real::from(rhs)),
                        Self::Approx(lp) => lp.add_assign(rhs as f64),
                        Self::CannotCombineExactAndApprox => {}
                    }
                }
            }
        };
    }
    addassign_primitive!(u128);
    addassign_primitive!(u64);
    addassign_primitive!(u32);
    addassign_primitive!(u16);
    addassign_primitive!(u8);
    addassign_primitive!(i128);
    addassign_primitive!(i64);
    addassign_primitive!(i32);
    addassign_primitive!(i16);
    addassign_primitive!(i8);

    impl AddAssign<usize> for RealEnum {
        fn add_assign(&mut self, rhs: usize) {
            match self {
                Self::Exact(lp) => lp.add_assign(hyperreal::Real::from(rhs as u64)),
                Self::Approx(lp) => lp.add_assign(rhs as f64),
                Self::CannotCombineExactAndApprox => {}
            }
        }
    }

    impl AddAssign<usize> for RealF64 {
        fn add_assign(&mut self, rhs: usize) {
            self.add_assign(rhs as f64)
        }
    }

    impl AddAssign<usize> for RealExact {
        fn add_assign(&mut self, rhs: usize) {
            self.0.add_assign(hyperreal::Real::from(rhs as u64));
        }
    }
}

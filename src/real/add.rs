use crate::real::{real_enum::RealEnum, real_exact::RealExact, real_f64::RealF64};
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

impl<T> AddAssign<T> for RealF64
where
    T: Borrow<RealF64>,
{
    fn add_assign(&mut self, rhs: T) {
        let rhs = rhs.borrow();
        self.0.add_assign(rhs.0)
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

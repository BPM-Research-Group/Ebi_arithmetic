use ebi_objects::malachite::{Integer, Rational, base::num::arithmetic::traits::Sign};
use std::cmp::Ordering;

pub trait Numerator {
    fn signed_numerator(&self) -> Integer;
}

impl Numerator for Rational {
    fn signed_numerator(&self) -> Integer {
        if self.sign() == Ordering::Less {
            -self.numerator_ref()
        } else {
            self.to_numerator().into()
        }
    }
}

//======================== set type alias based on compile flags ========================//

/// A fractional number, which can be compiled to exact, approximate or (by default) user-settable mixed arithmetic.
#[cfg(any(
    all(
        not(feature = "exactarithmetic"),
        not(feature = "approximatearithmetic")
    ),
    all(feature = "exactarithmetic", feature = "approximatearithmetic")
))]
pub type Fraction = super::fraction_enum::FractionEnum;

#[cfg(all(not(feature = "exactarithmetic"), feature = "approximatearithmetic"))]
pub type Fraction = super::fraction_f64::FractionF64;

#[cfg(all(feature = "exactarithmetic", not(feature = "approximatearithmetic")))]
pub type Fraction = super::fraction_exact::FractionExact;

//======================== fraction tools ========================//

pub const EPSILON: f64 = 1e-13;
pub const APPROX_DIGITS: usize = 10;

#[macro_export]
/// Convenience short-hand macro to create [Fraction](crate::Fraction)s.
macro_rules! f {
    ($e: expr) => {
        Fraction::from($e)
    };

    ($e: expr, $f: expr) => {
        Fraction::from(($e, $f))
    };
}

#[macro_export]
/// Convenience short-hand macro to create a [Fraction](crate::Fraction) representing zero.
macro_rules! f0 {
    () => {
        Fraction::zero()
    };
}

#[macro_export]
/// Convenience short-hand macro to create a [Fraction](crate::Fraction) representing one.
macro_rules! f1 {
    () => {
        Fraction::one()
    };
}

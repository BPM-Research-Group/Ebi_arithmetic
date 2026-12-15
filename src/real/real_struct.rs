//======================== set type alias based on compile flags ========================//
/// A real number, which can be compiled to exact, approximate or (by default) user-settable mixed arithmetic.
#[cfg(any(
    all(
        not(feature = "exactarithmetic"),
        not(feature = "approximatearithmetic")
    ),
    all(feature = "exactarithmetic", feature = "approximatearithmetic")
))]
pub type Real = super::real_enum::RealEnum;

#[cfg(all(not(feature = "exactarithmetic"), feature = "approximatearithmetic"))]
pub type Real = super::real_f64::RealF64;

#[cfg(all(feature = "exactarithmetic", not(feature = "approximatearithmetic")))]
pub type Real = super::real_exact::RealExact;

//======================== real tools ========================//

#[macro_export]
/// Convenience short-hand macro to create [Real](crate::Real)s.
macro_rules! r {
    ($e: expr) => {
        $crate::Real::from($e)
    };
}

#[macro_export]
/// Convenience short-hand macro to create a [Real](crate::Real) representing zero.
macro_rules! r0 {
    () => {
        <$crate::Real as $crate::Zero>::zero()
    };
}

#[macro_export]
/// Convenience short-hand macro to create a [Real](crate::Real) representing one.
macro_rules! r1 {
    () => {
        <$crate::Real as $crate::One>::one()
    };
}

#[cfg(test)]
mod tests {

    #[test]
    fn macros() {
        let _ = r!(0);
        let _ = r0!();
        let _ = r1!();
    }
}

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

//======================== exactness tools ========================//

use anyhow::Result;
use std::sync::atomic::AtomicBool;

static EXACT: AtomicBool = AtomicBool::new(true);

/// Enables or disables exact arithmetic globally.
/// Exact arithmetic cannot be combined with approximate arithmetic.
///
/// Thread-safe. Has no effect if the requested mode is compiled out.
pub fn set_exact_globally(exact: bool) {
    EXACT.store(exact, std::sync::atomic::Ordering::Relaxed);
}

/// Returns whether the exact arithmetic is enabled globally.
///
/// Thread-safe.
pub fn is_exact_globally() -> bool {
    if cfg!(any(
        all(
            feature = "exactarithmetic",
            feature = "approximatearithmetic"
        ),
        all(
            not(feature = "exactarithmetic"),
            not(feature = "approximatearithmetic")
        )
    )) {
        EXACT.load(std::sync::atomic::Ordering::Relaxed)
    } else {
        cfg!(feature = "exactarithmetic")
    }
}

pub trait MaybeExact {
    type Approximate;
    type Exact;

    fn is_exact(&self) -> bool;

    /**
     * This is a low-level function to extract an approximate value. Will only succeed if the fraction is approximate.
     */
    fn approx_ref(&self) -> Result<&Self::Approximate>;

    /**
     * This is a low-level function to extract an exact value. Will only succeed if the fraction is exact.
     */
    fn exact_ref(&self) -> Result<&Self::Exact>;

    /**
     * This is a low-level function to extract an approximate value. Will only succeed if the fraction is approximate.
     */
    fn approx(self) -> Result<Self::Approximate>;

    /**
     * This is a low-level function to extract an exact value. Will only succeed if the fraction is exact.
     */
    fn exact(self) -> Result<Self::Exact>;

    /// Attempts to create an object, but will fail if the mode is approximate.
    fn try_to_exact(exact: Self::Exact) -> Result<Self>
    where
        Self: Sized;

    /// Attempts to create an object, but will fail if the mode is exact.
    fn try_to_approx(approx: Self::Approximate) -> Result<Self>
    where
        Self: Sized;
}

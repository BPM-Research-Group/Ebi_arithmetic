use anyhow::Result;

pub trait Approximate {
    /// Returns the f64 that is closest to the given number.
    /// Warning: do not convert an object to an f64 and then back to that object. Obviously, exactness is then lost.
    fn approximate(self) -> Result<f64>;
}

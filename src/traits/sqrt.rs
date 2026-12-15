use anyhow::Result;

/// Returns the square root of a number, or returns an error if the number is negative.
pub trait Sqrt {
    /// Returns the square root of a number, or returns an error if the number is negative.
    fn sqrt(self) -> Result<Self>
    where
        Self: Sized;
}

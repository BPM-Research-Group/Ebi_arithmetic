pub trait Round: Sized {
    /// Returns the largest integer less than or equal to `self`.
    fn floor(self) -> Self;

    /// Returns the smallest integer greater than or equal to `self`.
    fn ceil(self) -> Self;

    ///Returns the nearest integer to self. If a value is half-way between two integers, round away from zero.
    fn round_half_away_from_zero(self) -> Self;
}

pub trait ToNative {
    /// Returns the nearest usize to `self`. If a value is half-way between two usizes, rounds away from zero.
    /// In case there is no sensible notion of 'nearest', returns `usize::MAX`.
    fn to_usize(&self) -> usize;
}

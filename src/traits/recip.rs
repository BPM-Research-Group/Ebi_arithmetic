pub trait Recip: Sized {
    /// Takes the reciprocal (inverse) of a number, `1/x`.
    fn recip(self) -> Self;
}

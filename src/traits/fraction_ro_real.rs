pub trait FractionToReal {
    type O;

    fn to_real(&self) -> Self::O;
}

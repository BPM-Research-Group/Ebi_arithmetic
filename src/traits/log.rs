use anyhow::Result;

pub trait Log<T> {
    /// Returns the 2-logarithm of the given argument: `log_2(argument)`.
    /// Returns an error if the argument is not positive.
    ///
    /// This is a potentially expensive operation, as the prime factors of the argument may be computed.
    /// May return an error if the argument is too large, that is, for now, cannot be represented by an u128.
    ///
    /// If a multiplication with argument is foreseen, then the n_log_n function may be more efficient.
    fn log(self) -> Result<T>
    where
        Self: Sized;

    /// Returns the value `argument * log_2(argument)`.
    /// Returns an error if the argument is not positive.
    ///
    /// This is a potentially expensive operation, as the prime factors of the argument may be computed.
    /// May return an error if the argument is too large, that is, for now, cannot be represented by an u128.
    fn n_log_n(self) -> Result<T>
    where
        Self: Sized;
}

impl<T, R> Log<R> for T
where
    R: LogOf<T>,
{
    fn log(self) -> Result<R>
    where
        Self: Sized,
    {
        R::log_of(self)
    }

    fn n_log_n(self) -> Result<R>
    where
        Self: Sized,
    {
        R::n_log_n_of(self)
    }
}

pub trait LogOf<INPUT> {
    /// Returns the 2-logarithm of the given argument: `log_2(argument)`.
    /// Returns an error if the argument is not positive.
    ///
    /// This is a potentially expensive operation, as the prime factors of the argument may be computed.
    /// May return an error if the argument is too large, that is, for now, cannot be represented by an u128.
    ///
    /// If a multiplication with argument is foreseen, then the n_log_n function may be more efficient.
    fn log_of(argument: INPUT) -> Result<Self>
    where
        Self: Sized;

    /// Returns the value `argument * log_2(argument)`.
    /// Returns an error if the argument is not positive.
    ///
    /// This is a potentially expensive operation, as the prime factors of the argument may be computed.
    /// May return an error if the argument is too large, that is, for now, cannot be represented by an u128.
    fn n_log_n_of(argument: INPUT) -> Result<Self>
    where
        Self: Sized;
}

use anyhow::Result;

pub trait GaussJordan {
    /// Applies Gaussian elimination to obtain a matrix in row echelon form.
    fn gauss_jordan(&mut self);

    /// Applies Gaussian elimination to obtain a matrix in reduced row echelon form.
    fn gauss_jordan_reduced(self) -> Result<Self>
    where
        Self: Sized;
}

use anyhow::Result;

pub trait Inversion {
    fn invert(self) -> Result<Self>
    where
        Self: Sized;
}

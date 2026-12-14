use crate::{
    Approximate, Exporter,
    real::{real_enum::RealEnum, real_exact::RealExact, real_f64::RealF64},
};
use anyhow::Result;
use hyperreal::Real;

impl Exporter for RealExact {
    fn export(&self, f: &mut dyn std::io::Write) -> Result<()> {
        self.0.export(f)
    }
}

impl Exporter for RealF64 {
    fn export(&self, f: &mut dyn std::io::Write) -> Result<()> {
        self.0.export(f)
    }
}

impl Exporter for RealEnum {
    fn export(&self, f: &mut dyn std::io::Write) -> Result<()> {
        match self {
            RealEnum::Exact(r) => r.export(f),
            RealEnum::Approx(r) => r.export(f),
            RealEnum::CannotCombineExactAndApprox => Ok(write!(
                f,
                "cannot combine exact and approximate arithmetic"
            )?),
        }
    }
}

impl Exporter for Real {
    fn export(&self, f: &mut dyn std::io::Write) -> Result<()> {
        writeln!(f, "Approximately {}", self.clone().approximate()?)?;
        Ok(writeln!(f, "{}", self)?)
    }
}

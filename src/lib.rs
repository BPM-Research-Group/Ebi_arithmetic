#![allow(clippy::doc_overindented_list_items, clippy::needless_range_loop)]
#![deny(rustdoc::broken_intra_doc_links)]
#![cfg_attr(not(doctest), doc = include_str!("../README.md"))]

//! ## Sister crates
//!
//! Ebi has several sister crates:
//! 1. The crate [Ebi](https://docs.rs/ebi/latest/ebi/) contains the framework, surfaces (CLI and libraries for other languages), traits, documentation and manual.
//! 1. The crate [Ebi_objects](https://docs.rs/ebi_objects/latest/ebi_objects/) contains the logs, models and other object structs, as well as conversions between them.
//! 1. The crate [Ebi_bpmn](https://docs.rs/ebi_bpmn/latest/ebi_bpmn/) takes care of BPMN models.
//! 1. The crate [Ebi_arithmetic](https://docs.rs/ebi_arithmetic/latest/ebi_arithmetic/) contains exact and approximate arithmetic machinery.
//! 1. The crate [Ebi_activity_key](https://docs.rs/ebi_activity_key/latest/ebi_activity_key/) contains a string-deduplication abstraction.
//! 1. The crate [Ebi_optimisation](https://docs.rs/ebi_optimisation/latest/ebi_optimisation/) contains optimisation routines.
//! 1. The crate [Ebi_derive](https://docs.rs/ebi_derive/latest/ebi_derive/) contains derivation macros.
//!
//! # Feature flags
#![doc = document_features::document_features!()]

/// Low-level access to fractions.
///
/// For most convienient access, use the [Fraction] type alias.
/// In essence, wraps [malachite::Rational].
pub mod fraction {
    mod approximate;
    mod choose_randomly;
    mod exporter;
    mod fraction_enum;
    mod fraction_exact;
    mod fraction_f64;
    pub(super) mod fraction_struct;
    mod maybe_exact;
    mod numerator;
    mod one;
    mod one_minus;
    mod random;
    mod recip;
    mod round;
    mod signed;
    mod sqrt;
    mod to_native;
    mod zero;

    pub use choose_randomly::FractionRandomCache;
    pub use choose_randomly::FractionRandomCacheEnum;
    pub use choose_randomly::FractionRandomCacheExact;
    pub use choose_randomly::FractionRandomCacheF64;
    pub use fraction_enum::FractionEnum;
    pub use fraction_exact::FractionExact;
    pub use fraction_f64::FractionF64;
    pub use fraction_struct::APPROX_DIGITS;
    pub use numerator::Numerator;
}

/// Low-level access to store logarithms.
///
/// For most convienient access, use the [LogPolynomial] type alias.
pub mod log_polynomial {
    mod add;
    mod approximate;
    mod div;
    mod from;
    mod log;
    mod log_polynomial_enum;
    mod log_polynomial_exact;
    mod log_polynomial_f64;
    pub(crate) mod log_polynomial_struct;
    mod maybe_exact;
    mod mul;
    mod neg;
    mod one;
    mod sub;
    mod zero;

    pub use log_polynomial_enum::LogPolynomialEnum;
    pub use log_polynomial_exact::LogPolynomialExact;
    pub use log_polynomial_f64::LogPolynomialF64;
}

/// Low-level access to store a matrix of [Fraction]s.
///
/// For most convienient access, use the [FractionMatrix] type alias.
pub mod matrix {
    mod fraction_matrix_enum;
    mod fraction_matrix_exact;
    mod fraction_matrix_f64;
    pub(super) mod fraction_matrix_struct;
    mod gauss_jordan;
    mod identity_minus;
    mod inversion;
    mod maybe_exact;
    mod mul;

    pub use fraction_matrix_enum::FractionMatrixEnum;
    pub use fraction_matrix_exact::FractionMatrixExact;
    pub use fraction_matrix_f64::FractionMatrixF64;
}

/// Low-level access to real numbers.
///
/// For most convienient access, use the [Real] type alias.
/// In essence, wraps the [hyperreal::Real] struct.
pub mod real {
    mod add;
    mod approximate;
    mod div;
    mod exporter;
    mod fraction_to_real;
    mod from;
    mod log;
    mod maybe_exact;
    mod mul;
    mod one;
    mod one_minus;
    mod real_enum;
    mod real_exact;
    mod real_f64;
    pub(crate) mod real_struct;
    mod sqrt;
    mod sub;
    mod zero;

    pub use real_enum::RealEnum;
    pub use real_exact::RealExact;
    pub use real_f64::RealF64;
}

pub(crate) mod traits {
    pub(super) mod approximate;
    pub(super) mod choose_randomly;
    pub(super) mod ebi_log_polynomial;
    pub(super) mod ebi_matrix;
    pub(super) mod ebi_number;
    pub(super) mod ebi_real;
    pub(super) mod exporter;
    pub(super) mod fraction_ro_real;
    pub(super) mod gauss_jordan;
    pub(super) mod identity_minus;
    pub(super) mod inversion;
    pub(super) mod log;
    pub(super) mod maybe_exact;
    pub(super) mod one;
    pub(super) mod one_minus;
    pub(super) mod random;
    pub(super) mod recip;
    pub(super) mod round;
    pub(super) mod signed;
    pub(super) mod sqrt;
    pub(super) mod sqrt_approximate;
    pub(super) mod to_native;
    pub(super) mod zero;
}
mod constant_fraction;
mod parsing;

pub use crate::constant_fraction::ConstFraction;
pub use crate::fraction::FractionRandomCache;
pub use crate::fraction::fraction_struct::Fraction;
pub use crate::log_polynomial::log_polynomial_struct::LogPolynomial;
pub use crate::matrix::fraction_matrix_struct::FractionMatrix;
pub use crate::parsing::FractionNotParsedYet;
pub use crate::real::real_struct::Real;
pub use crate::traits::approximate::Approximate;
pub use crate::traits::choose_randomly::ChooseRandomly;
pub use crate::traits::ebi_log_polynomial::EbiLogPolynomial;
pub use crate::traits::ebi_matrix::EbiMatrix;
pub use crate::traits::ebi_number::EbiNumber;
pub use crate::traits::ebi_real::EbiReal;
pub use crate::traits::exporter::Exporter;
pub use crate::traits::fraction_ro_real::FractionToReal;
pub use crate::traits::gauss_jordan::GaussJordan;
pub use crate::traits::identity_minus::IdentityMinus;
pub use crate::traits::inversion::Inversion;
pub use crate::traits::log::*;
pub use crate::traits::maybe_exact::*;
pub use crate::traits::one::One;
pub use crate::traits::one_minus::OneMinus;
pub use crate::traits::random::Random;
pub use crate::traits::recip::Recip;
pub use crate::traits::round::Round;
pub use crate::traits::signed::Signed;
pub use crate::traits::sqrt::Sqrt;
pub use crate::traits::sqrt_approximate::SqrtApproximate;
pub use crate::traits::to_native::ToNative;
pub use crate::traits::zero::Zero;
pub use anyhow;
pub use hyperreal;
pub use malachite;
pub use rand;

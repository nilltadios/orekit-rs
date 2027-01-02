//! Tables in the form of those of the IERS conventions, read from files of the user: polynomials, the arguments of the nutation and sums of periodic terms.
//! The tables of the conventions themselves are part of the library ([`crate::frames`]) and are not read again.
mod arguments;
mod poisson;
mod polynomial;

pub use crate::frames::poisson::Arguments;
pub use arguments::{FieldArguments, NutationArguments};
pub use poisson::{Columns, Compiled, PoissonSeries, Term};
pub use polynomial::{Polynomial, PolynomialUnit};

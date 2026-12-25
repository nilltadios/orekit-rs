//! Numbers that carry their first and second time derivatives, with the rounding of Hipparchus' `UnivariateDerivative2`.
use super::scalar::Derivative2;

pub(crate) type Second = Derivative2<f64>;

//! A gravity field file that has been read, up to a lower degree and order.
use super::{index, GravityFile, Varying};
use crate::errors::{Error, Orekit};

/// Whether the coefficients of a gravity field contain the permanent tide.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum TideSystem {
    TideFree,
    ZeroTide,
    #[default]
    Unknown,
}

impl TideSystem {
    /// As Orekit takes it from the path of a file of an EGM model: also from the names of its folders.
    pub fn of_egm(path: &str) -> Self {
        let path = path.to_lowercase();
        if path.contains("zerotide") { Self::ZeroTide } else if path.contains("tidefree") { Self::TideFree } else if path.contains("2008") { Self::ZeroTide } else { Self::TideFree }
    }
}

impl GravityFile {
    /// The coefficients of the file up to a degree and order, normalized or not. An error if the file has been read only up to lower ones.
    pub(crate) fn limited(&self, degree: usize, order: usize, normalized: bool) -> Result<Self, Error> {
        if degree > self.degree { return Err(Error::new(Orekit::TooLargeDegreeForGravityField, [degree.into(), self.degree.into()])); }
        if order > self.order { return Err(Error::new(Orekit::TooLargeOrderForGravityField, [order.into(), self.order.into()])); }
        let size = index(degree + 1, 0);
        let Varying { spans, containers, parts } = &self.varying;
        let mut varying = Varying { spans: spans.clone(), containers: containers.iter().map(|c| c[..size].to_vec()).collect(), parts: parts.clone() };
        let mut constant = self.constant[..size].to_vec();
        // the first degrees are not in all files
        let fill = |i: usize, cs: &mut [f64; 2]| {
            if i == 0 && (cs[0].is_nan() || cs[0] == 0.0) { cs[0] = 1.0; }
            for x in cs { if x.is_nan() { *x = 0.0; } }
        };
        for (i, cs) in constant.iter_mut().take(3).enumerate() { fill(i, cs); }
        // with drifts for a whole file they are there
        if !self.drifts.is_empty() { for i in 0..size.min(3) { if let Some(part) = varying.containers[0][i] { fill(i, &mut varying.parts[part].base); } } }
        let file = Self { degree, order: order.min(degree), constant, varying, drifts: self.drifts[..size.min(self.drifts.len())].to_vec(), ..*self };
        match (self.normalized, normalized) { (true, false) => file.scaled(|x, f| x * f), (false, true) => file.scaled(|x, f| x / f), _ => Ok(file) }
    }
}

//! The parameters of a model that is fitted, besides the elements of its orbit.
use super::Model;
use crate::dsst::{self, Averaged};
use crate::errors::{Error, Orekit};
use crate::forces::{Adjustable, ATTRACTION, CENTRAL_ATTRACTION};
use crate::parameters::Driver;
use crate::propagation::{self, consistent, Parameter};

/// The drag coefficient of Brouwer-Lyddane.
pub const M2: &str = "M2";
const M2_SCALE: f64 = 1.0 / ATTRACTION;

/// They keep their values from one orbit that is tried to the next, as in Orekit's builders of propagators: a date of a burn is moved by the changes, not set anew.
pub(super) enum Parameters<'a> {
    /// Of an analytical model, in the order of the names.
    Formula(Vec<Driver>),
    Forces(propagation::Named<'a>),
    /// Also what the equations have decided about bodies, sunlight and drag for the first orbit, which Orekit keeps as long as its forces exist.
    Mean(dsst::Named<'a>, Option<Averaged<'a>>),
}

impl<'a> Parameters<'a> {
    /// All that the model has, joined by their names. None is to be found yet.
    pub fn new(model: &Model<'a>, mu: f64) -> Self {
        let attraction = Driver::of(CENTRAL_ATTRACTION, mu, ATTRACTION, Driver::POSITIVE);
        let mut all = match model {
            Model::Impelled(model, ..) => return Self::new(model, mu),
            Model::BrouwerLyddane(_, m2) => Self::Formula(vec![Driver::of(M2, *m2, M2_SCALE, Driver::FREE), attraction]),
            Model::Keplerian | Model::EcksteinHechler(_) => Self::Formula(vec![attraction]),
            Model::Dsst(forces, ..) => { let mut named = dsst::Named::of_orbits(*forces); named.join(); Self::Mean(named, None) }
            Model::Numerical(forces, ..) | Model::Watched(forces, ..) => { let mut named = propagation::Named::of_orbits(forces); named.join(); Self::Forces(named) }
        };
        for driver in all.all() { all.select(&driver.name, false); }
        all
    }

    /// One for each name, in the order of the names.
    pub fn all(&self) -> Vec<Driver> {
        let drivers = |all: Vec<Adjustable>| all.into_iter().map(|a| a.driver).collect();
        match self { Self::Formula(all) => all.clone(), Self::Forces(named) => drivers(named.joined()), Self::Mean(named, _) => drivers(named.joined()) }
    }

    /// One of an analytical model.
    pub fn formula(&self, name: &str) -> Option<&Driver> { if let Self::Formula(all) = self { all.iter().find(|d| d.name == name) } else { None } }

    fn select(&mut self, name: &str, on: bool) {
        match self {
            Self::Formula(all) => for d in all.iter_mut().filter(|d| d.name == name) { d.selected = on; },
            Self::Forces(named) => named.select(name, on),
            Self::Mean(named, _) => named.select(name, on),
        }
    }

    /// Those of these names are to be found.
    pub fn find(&mut self, names: &[&str]) -> Result<(), Error> {
        let all = self.all();
        for &name in names {
            if !all.iter().any(|d| d.name == name) {
                let known: Vec<&str> = all.iter().map(|d| d.name.as_str()).collect();
                return Err(Error::new(Orekit::UnsupportedParameterName, [name.into(), known.join(", ").into()]));
            }
            self.select(name, true);
            if let Self::Forces(named) = self {
                let found: Vec<Parameter> = named.columns().iter().map(|a| a.parameter).collect();
                if found.iter().any(|p| matches!(p, Parameter::Timing(b, _) if !consistent(*b, &found))) {
                    // the name is that of the burn and of this end, its middle or its duration
                    let burn = name.rsplit_once('_').map_or(name, |n| n.0);
                    return Err(Error::new(Orekit::InconsistentSelection, ["START", "STOP", "MEDIAN", "DURATION"].map(|end| format!("{burn}_{end}").into())));
                }
            }
        }
        Ok(())
    }

    /// Those that are to be found, in the order of the names, by which they follow the elements.
    pub fn found(&self) -> Vec<Driver> { self.all().into_iter().filter(|d| d.selected).collect() }

    /// Gives them other values, how many of their scales they are away from their references.
    pub fn set_normalized(&mut self, values: &[f64]) {
        match self {
            Self::Formula(all) => for (d, &x) in all.iter_mut().filter(|d| d.selected).zip(values) { d.set_normalized(x); },
            // nothing moves then
            _ if values.is_empty() => {}
            Self::Forces(named) => named.set_normalized(values),
            Self::Mean(named, _) => named.set_normalized(values),
        }
    }
}

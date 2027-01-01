//! Fits an orbit model to states that another one gives, as Orekit's package `propagation.conversion`.
mod least_squares;
mod navigation;
mod parameters;
pub use least_squares::{mean_elements, Mean, Theory};
pub use parameters::M2;
pub(crate) use least_squares::with_derivatives;

use crate::analytical::flight::{self, Flight, Theory as Path};
use crate::analytical::{brouwer_lyddane, BrouwerLyddane, Circular, EcksteinHechler, Zonal};
use crate::dsst::{self, Averaged, Kind};
use crate::errors::{Error, Hipparchus, Orekit};
use crate::events::{fly, Detector, Scene, Watch, Watching};
use crate::forces::CENTRAL_ATTRACTION;
use crate::frames::{Frame, Tree};
use crate::math::fast::normalize_angle;
use crate::math::levenberg_marquardt::{minimize, Optimum, Rule, Sample};
use crate::math::lanes::Lanes;
use crate::math::Vector3;
use crate::parameters::Driver;
use crate::orbits::{Anomaly, Elements, Keplerian, Orbit};
use crate::propagation::{pass_with_partials, propagate_watching, Forces, Named, Parameter, Steps, Variables};
use crate::time::Epoch;
use crate::tle::{Sgp4, Tle};
use parameters::Parameters;
use std::f64::consts::PI;

/// Where the satellite is to be, in the frame of the model that is fitted.
#[derive(Clone, Copy, Debug)]
#[repr(C)]
pub struct Place { pub date: Epoch, pub position: Vector3, pub velocity: Vector3,
    /// Attraction of the central body that goes with it, on which the weight of the velocity depends.
    pub mu: f64 }

impl Place {
    /// The same place seen from another frame of a tree, for a model whose orbit is there.
    pub fn seen_from(self, tree: &Tree, own: Frame, other: Frame) -> Self {
        let [position, velocity, _] = tree.state(own, other, self.date, [self.position, self.velocity, Vector3::ZERO]);
        Self { position, velocity, ..self }
    }
}

/// The dates at which Orekit asks another propagator for the places if it gets one with a time span (s) and a number of points; the propagator goes on from each to the next. They begin at the state it has,
/// and the last point is mostly left out: only rounding decides whether there is one just before the end. There are none if the span is not positive, and the search is without end, here `None`, if no point is wanted in a positive span.
pub fn sample_dates(start: Epoch, span: f64, points: i32) -> Option<Vec<Epoch>> {
    if points < 1 && span > 0.0 { return None; }
    let step = span / (f64::from(points) - 1.0);
    Some(std::iter::successors(Some(0.0), |t| Some(t + step)).take_while(|&t| t < span).map(|t| start.shifted(t)).collect())
}

/// How to fit.
#[derive(Clone, Copy, Debug)]
pub struct Request {
    /// The fit ends when no residual changes by more than this (m).
    pub threshold: f64,
    pub iterations: usize,
    /// Whether to leave the velocities out.
    pub only_positions: bool,
}

#[derive(Clone, Debug)]
pub struct Fit {
    /// The elements that were looked for, then the other parameters.
    pub values: Vec<f64>,
    /// Root mean square of the residuals, with their weights.
    pub rms: f64,
    pub evaluations: usize,
    /// All parameters of an orbit model besides its elements, one for each name and in the order of the names.
    pub parameters: Vec<Driver>,
}

/// With integrated derivatives, Orekit goes from the start to 10 s after the last place. If that is before the start, or places in between are later than that, it compares them with zeros or with a step that is far away.
pub(crate) const UNREACHED: &str = "places that the integration of derivatives does not reach";

#[cold]
fn no_places() -> Error { Error::unchecked("no places to fit") }

/// Orekit writes the derivatives into a matrix without columns then.
#[cold]
fn nothing_to_find() -> Error { Error::new(Hipparchus::AtLeastOneColumn, []) }

/// A parameter to look for: where to start, how much is a small change, and between what it has to be.
#[derive(Clone, Copy, Debug)]
struct Unknown { first: f64, scale: f64, least: f64, most: f64 }

impl Unknown {
    fn at(&self, x: f64) -> f64 {
        let value = self.first + self.scale * x;
        if value > self.most { self.most } else if value < self.least { self.least } else { value }
    }
}

fn at(unknowns: &[Unknown], x: &[f64]) -> Vec<f64> { unknowns.iter().zip(x).map(|(u, &x)| u.at(x)).collect() }

fn free(first: f64, scale: f64) -> Unknown { Unknown { first, scale, least: f64::NEG_INFINITY, most: f64::INFINITY } }

/// The numbers with the smallest residuals, how large these are, and how many were tried.
struct Best { point: Vec<f64>, rms: f64, evaluations: usize }

/// Positions and velocities at the dates of some places.
type Places = Result<Vec<[Vector3; 2]>, Error>;
/// Coordinates and their derivatives, one column for each unknown.
type Slopes = Result<(Vec<f64>, Vec<Vec<f64>>), Error>;

fn rms(residuals: &[f64]) -> f64 { (residuals.iter().fold(0.0, |sum, r| sum + r * r) / residuals.len() as f64).sqrt() }

impl Request {
    fn width(&self) -> usize { if self.only_positions { 3 } else { 6 } }

    fn coordinates(&self, places: impl IntoIterator<Item = [Vector3; 2]>) -> Vec<f64> {
        places.into_iter().flat_map(|[p, v]| [p.x, p.y, p.z, v.x, v.y, v.z].into_iter().take(self.width())).collect()
    }

    fn fit(&self, unknowns: &[Unknown], places: &[Place], model: impl FnMut(&[f64], &[Place]) -> Slopes) -> Result<Fit, Error> {
        self.fit_from(&vec![0.0; unknowns.len()], unknowns, places, model)
    }

    /// `start` says how many small changes away from their first guesses the unknowns are.
    fn fit_from(&self, start: &[f64], unknowns: &[Unknown], places: &[Place], model: impl FnMut(&[f64], &[Place]) -> Slopes) -> Result<Fit, Error> {
        let Best { point, rms, evaluations } = self.best(start, places, model)?;
        Ok(Fit { values: at(unknowns, &point), rms, evaluations, parameters: Vec::new() })
    }

    /// First with as few places as the unknowns need, then with all.
    fn best(&self, start: &[f64], places: &[Place], mut model: impl FnMut(&[f64], &[Place]) -> Slopes) -> Result<Best, Error> {
        let needed = start.len().div_ceil(self.width()).max(2);
        let apart = places.len().checked_sub(1).ok_or_else(no_places)? / (needed - 1);
        let few: Vec<Place> = (0..needed).map(|i| places[apart * i]).collect();
        let (first, ..) = self.search(start, &few, &mut model)?;
        let (Sample { point, residuals, .. }, evaluations, _) = self.search(&first.point, places, &mut model)?;
        Ok(Best { point, rms: rms(&residuals), evaluations })
    }

    /// The best sample, and how many evaluations and iterations that took. There has to be something to find.
    fn search(&self, start: &[f64], places: &[Place], mut model: impl FnMut(&[f64], &[Place]) -> Slopes) -> Result<(Sample<()>, usize, usize), Error> {
        let target = self.coordinates(places.iter().map(|p| [p.position, p.velocity]));
        let weights: Vec<f64> = places.iter().flat_map(|p| {
            let w = (p.velocity.norm() * p.position.norm_sq() / p.mu).sqrt();
            [1.0, 1.0, 1.0, w, w, w].into_iter().take(self.width())
        }).collect();
        if start.is_empty() { model(start, places)?; return Err(nothing_to_find()); }
        let mut evaluations = 0;
        let evaluate = |_, point: &[f64]| {
            evaluations += 1;
            let (values, mut columns) = model(point, places)?;
            for column in &mut columns { for (x, w) in column.iter_mut().zip(&weights) { *x *= w; } }
            let residuals = target.iter().zip(values).zip(&weights).map(|((t, x), w)| w * (t - x)).collect();
            Ok::<_, Error>(Sample { point: point.to_vec(), residuals, columns, more: () })
        };
        let converged = |before: &Sample<()>, now: &Sample<()>| !before.residuals.iter().zip(&now.residuals).any(|(a, b)| (a - b).abs() > self.threshold);
        let Optimum { sample, iterations } = minimize(start, Rule { iterations: self.iterations, evaluations: usize::MAX, one_matrix: false }, evaluate, converged)?;
        Ok((sample, evaluations, iterations))
    }

    /// Derivatives from the differences that small changes make.
    fn by_differences(&self, unknowns: &[Unknown], mut model: impl FnMut(&[f64], &[Place]) -> Places) -> impl FnMut(&[f64], &[Place]) -> Slopes {
        self.by_changes(move |x, places| model(&at(unknowns, x), places))
    }

    /// The same for a model that knows itself what the numbers mean.
    fn by_changes(&self, mut model: impl FnMut(&[f64], &[Place]) -> Places) -> impl FnMut(&[f64], &[Place]) -> Slopes {
        move |x, places| {
            let mut at = |x: &[f64]| Ok::<_, Error>(self.coordinates(model(x, places)?));
            let now = at(x)?;
            let columns = (0..x.len()).map(|j| {
                let mut near = x.to_vec();
                near[j] += 1.0;
                Ok(at(&near)?.iter().zip(&now).map(|(a, b)| a - b).collect())
            }).collect::<Result<_, Error>>()?;
            Ok((now, columns))
        }
    }
}

/// How the integrator of a model chooses its steps: their limits (s), and the error of the position allowed in one (m).
#[derive(Clone, Copy, Debug)]
pub struct Integrator { pub min_step: f64, pub max_step: f64, pub tolerance: f64 }

/// A model to fit, whose elements at the start are looked for.
#[derive(Clone, Copy)]
pub enum Model<'a> {
    Keplerian,
    /// With the drag coefficient M2.
    BrouwerLyddane(Zonal, f64),
    EcksteinHechler(Zonal),
    /// One of those above with impulses: where each happens and what it does there.
    Impelled(&'a Model<'a>, &'a Scene<'a>, &'a [Watch]),
    /// Only for equinoctial elements, with any longitude. They are of the first kind, and what is compared of the second. The forces have the attraction of the first guess of the orbit.
    Dsst(dsst::Forces<'a>, [Kind; 2], Integrator),
    /// With whether to integrate the derivatives too, for Cartesian coordinates only, instead of taking differences. The attraction as above.
    Numerical(&'a Forces<'a>, Integrator, bool),
    /// The same with detectors that set off impulses of its forces ([`crate::propagation::Trigger::Detector`]) and with what they see. Derivatives by the dates of burns are not known then.
    Watched(&'a Forces<'a>, Integrator, bool, &'a Scene<'a>, &'a [Detector]),
}

impl Model<'_> {
    /// The names of the parameters that can be found, for an orbit with this attraction.
    pub fn names(&self, mu: f64) -> Vec<String> { Parameters::new(self, mu).all().into_iter().map(|d| d.name).collect() }
}

/// How long Orekit goes on after the last place when it integrates derivatives (s).
const AFTER: f64 = 10.0;

/// What to look for: elements in some variables, and the first guess of them.
#[derive(Clone, Copy)]
pub struct Unknowns<'a> {
    pub start: Epoch, pub orbit: Orbit, pub mass: f64,
    /// Size of a small change of the position (m), by which the elements are scaled.
    pub scale: f64,
    /// Whether to look for each of the elements; the others stay as they are.
    pub elements: [bool; 6],
    /// Names of other parameters to look for, in any order: those of the forces, the central attraction, and [`M2`] of Brouwer-Lyddane. All that have the same name get the same value. Of the dates and the duration of a burn
    /// Orekit takes either the start and the stop or the middle and the duration.
    pub free: &'a [&'a str],
}

impl Integrator {
    fn steps(&self, orbit: &Orbit) -> Result<Steps<7>, Error> {
        let absolute = orbit.scales(self.tolerance)?;
        Ok(Steps { min: self.min_step, max: self.max_step, relative: [self.tolerance / orbit.position.norm(); 7], absolute: std::array::from_fn(|i| if i < 6 { absolute[i] } else { 1e-6 }) })
    }
}

/// What looks for events on the way, if anything does.
fn watching<'a>(watched: Option<(&'a Scene<'a>, &'a [Detector])>) -> Result<Option<Watching<'a>>, Error> { watched.map(|(scene, detectors)| Watching::new(scene, None, detectors)).transpose() }

impl Unknowns<'_> {
    /// All six elements.
    fn list(&self) -> Result<Vec<Unknown>, Error> {
        let (y, s) = (self.orbit.values, self.orbit.scales(self.scale)?);
        let within = |i: usize, least, most| Unknown { first: y[i], scale: s[i], least, most };
        Ok((0..6).map(|i| match (self.orbit.variables, i) {
            (Variables::Cartesian, _) => free(y[i], s[i]),
            (_, 0) => within(0, 0.0, f64::INFINITY),
            (Variables::Keplerian(_), 1) => within(1, 0.0, 1.0),
            (Variables::Keplerian(_), 2) | (Variables::Circular(_), 3) => within(i, 0.0, PI),
            (Variables::Circular(_) | Variables::Equinoctial(_), 1 | 2) => within(i, -1.0, 1.0),
            _ => free(y[i], s[i]),
        }).collect())
    }

    /// Splits what is looked for into the elements, with those that stay, and the other parameters.
    fn split<'x>(&self, elements: &[Unknown], x: &'x [f64]) -> ([f64; 6], &'x [f64]) {
        let (mine, others) = x.split_at(self.elements.iter().filter(|e| **e).count());
        let mut mine = mine.iter();
        (std::array::from_fn(|i| if self.elements[i] { mine.next().map_or(f64::NAN, |&x| elements[i].at(x)) } else { elements[i].first }), others)
    }

    /// The model that fits the places best.
    pub fn fit(&self, model: &Model, places: &[Place], request: Request) -> Result<Fit, Error> {
        let elements = self.list()?;
        let (integrating, watched) = match model { Model::Numerical(_, integrator, true) => (Some(integrator), None), Model::Watched(_, integrator, true, scene, detectors) => (Some(integrator), Some((*scene, *detectors))), _ => (None, None) };
        if integrating.is_some() && self.orbit.variables != Variables::Cartesian {
            return Err(Error::new(Orekit::OrbitTypeNotAllowed, [self.orbit.variables.name().into(), Variables::Cartesian.name().into()]));
        }
        let mut parameters = Parameters::new(model, self.orbit.mu);
        parameters.find(self.free)?;
        let start: Vec<f64> = self.elements.iter().filter(|e| **e).map(|_| 0.0).chain(parameters.found().iter().map(Driver::normalized)).collect();
        let Best { point, rms, evaluations } = if let Some(integrator) = integrating {
            let end = places.last().ok_or_else(no_places)?.date.shifted(AFTER);
            if end <= self.start || places.iter().any(|p| p.date > end) { return Err(Error::refused(UNREACHED)); }
            request.best(&start, places, |x, places| {
                let (values, others) = self.split(&elements, x);
                parameters.set_normalized(others);
                let Parameters::Forces(named) = &parameters else { return Err(other_model()) };
                self.integrated(named, integrator, watched, request, &elements, values, places)
            })
        } else {
            request.best(&start, places, request.by_changes(|x, places| {
                let (values, others) = self.split(&elements, x);
                parameters.set_normalized(others);
                self.places(model, &mut parameters, values, places)
            }))
        }?;
        // Orekit builds the model once more
        let (values, others) = self.split(&elements, &point);
        parameters.set_normalized(others);
        Ok(Fit { values: values.into_iter().chain(parameters.found().iter().map(Driver::value)).collect(), rms, evaluations, parameters: parameters.all() })
    }

    fn places<'a>(&self, model: &Model<'a>, parameters: &mut Parameters<'a>, values: [f64; 6], places: &[Place]) -> Places {
        let (variables, (model, impulses)) = (self.orbit.variables, match *model { Model::Impelled(model, scene, watches) => (model, Some((scene, watches))), _ => (model, None) });
        let m2 = parameters.formula(M2).map(Driver::value);
        let mu = match (model, &*parameters) {
            (_, Parameters::Forces(named)) => named.forces().mu,
            (_, Parameters::Mean(named, _)) => named.forces().mu,
            // Orekit gives the orbit the attraction of the field, unless it looks for that
            (Model::BrouwerLyddane(field, _) | Model::EcksteinHechler(field), _) => parameters.formula(CENTRAL_ATTRACTION).filter(|d| d.selected).map_or(field.mu, Driver::value),
            _ => parameters.formula(CENTRAL_ATTRACTION).ok_or_else(other_model)?.value(),
        };
        let orbit = Orbit::new(variables, values, mu)?;
        let dates = places.iter().map(|p| p.date);
        if let Some((scene, watches)) = impulses {
            let path = match *model {
                Model::Keplerian => Path::Kepler(mu),
                Model::BrouwerLyddane(field, _) => Path::BrouwerLyddane(field, m2.ok_or_else(other_model)?),
                Model::EcksteinHechler(field) => Path::EcksteinHechler(field),
                _ => return Err(other_model()),
            };
            // a propagator first asks how the satellite is turned
            if !scene.attitude.is_defined(orbit.position, orbit.velocity) { return Err(crate::attitude::no_axes()); }
            let mut flight = Flight::new(path, &flight::State { date: self.start, orbit, mass: self.mass })?;
            // the satellite goes on from each place, after the impulses up to there
            return dates.map(|date| fly(&mut flight, scene, None, watches, None, date, 0).map(|f| [f.end.orbit.position, f.end.orbit.velocity]).map_err(Error::from)).collect();
        }
        match (model, parameters) {
            (Model::Keplerian, _) => {
                let mut mean = orbit.values;
                if variables != Variables::Cartesian { mean[5] = orbit.angle(Anomaly::Mean)?.0; }
                let mean = Orbit::new(variables.with_angle(Anomaly::Mean), mean, orbit.mu)?;
                dates.map(|d| mean.shifted(d.since(self.start)).map(|o| [o.position, o.velocity])).collect()
            }
            (Model::BrouwerLyddane(field, _), _) => {
                // elements of the same set keep their kind of angle
                let k = orbit.convert(Variables::Keplerian(Anomaly::Mean))?;
                let k = Keplerian::new(k.values, k.variables.angle().ok_or_else(other_model)?);
                let model = BrouwerLyddane::from_osculating(self.start, k, orbit.mu, field, m2.ok_or_else(other_model)?, BrouwerLyddane::SEARCH)?;
                analytical(&model, dates, |dt| brouwer_lyddane::check(&model.osculating(dt)))
            }
            (Model::EcksteinHechler(field), _) => {
                let c = orbit.convert(Variables::Circular(Anomaly::Mean))?;
                let c = Circular::new(c.values, c.variables.angle().ok_or_else(other_model)?);
                analytical(&EcksteinHechler::from_osculating(self.start, c, field, EcksteinHechler::SEARCH)?, dates, |_| Ok(()))
            }
            (&Model::Dsst(forces, [given, wanted], ref integrator), Parameters::Mean(named, kept)) => {
                let steps = integrator.steps(&orbit)?;
                let (first, mut from, mut there) = (dsst::Orbit::given(&orbit).ok_or_else(|| Error::refused("an orbit for mean elements without equinoctial ones"))?, self.start, None);
                let mut averaged = kept.take().unwrap_or_else(|| Averaged::with(forces, self.start, &first.state(self.mass)));
                for a in named.joined() { averaged.set(a.parameter, a.driver.value()); }
                let mut averaged = Some(averaged);
                // from each date to the next, as Orekit does, which shows the orbit at the start as it is given
                let all = dates.map(|date| {
                    if date != from {
                        let (kind, now) = there.map_or((given, first), |y| (wanted, dsst::Orbit::mean(&y)));
                        let (y, again) = dsst::propagate_again(averaged.take().ok_or_else(other_model)?, [kind, wanted], from, now, self.mass, date, &steps)?;
                        (there, averaged, from) = (Some(y), Some(again), date);
                    }
                    let Some(y) = there else { return Ok([orbit.position, orbit.velocity]) };
                    Ok(split(Variables::Equinoctial(Anomaly::Mean).to_cartesian(&y, orbit.mu)?))
                }).collect();
                *kept = averaged;
                all
            }
            (Model::Numerical(_, integrator, _) | Model::Watched(_, integrator, ..), Parameters::Forces(named)) => {
                let (steps, forces) = (integrator.steps(&orbit)?, named.forces());
                let (mut from, mut y) = (self.start, self.state(&orbit));
                let mut watching = watching(if let Model::Watched(.., scene, detectors) = *model { Some((scene, detectors)) } else { None })?;
                dates.map(|date| {
                    if date != from {
                        y = propagate_watching(&forces, variables, from, &y, date, &steps, &[], |_, _| (), watching.as_mut())?.y;
                        from = date;
                    }
                    Ok(split(variables.to_cartesian(&y, forces.mu)?))
                }).collect()
            }
            _ => Err(other_model()),
        }
    }

    fn state(&self, orbit: &Orbit) -> [f64; 7] { std::array::from_fn(|i| if i < 6 { orbit.values[i] } else { self.mass }) }

    /// The derivatives come from the state transition matrix. Orekit goes on for 10 s after the last place, and takes places before the start from the first step.
    #[allow(clippy::too_many_arguments)]
    fn integrated(&self, named: &Named, integrator: &Integrator, watched: Option<(&Scene, &[Detector])>, request: Request, elements: &[Unknown], values: [f64; 6], places: &[Place]) -> Slopes {
        let (forces, columns) = (named.forces(), named.columns());
        let orbit = Orbit::new(Variables::Cartesian, values, forces.mu)?;
        let dates: Vec<Epoch> = places.iter().map(|p| p.date).collect();
        let parameters: Vec<Parameter> = columns.iter().map(|a| a.parameter).collect();
        let looked_for: Vec<usize> = (0..6).filter(|&j| self.elements[j]).collect();
        if looked_for.is_empty() && columns.is_empty() { return Err(nothing_to_find()); }
        // what is not reached stays zero
        let (width, size) = (request.width(), request.width() * places.len());
        let (mut values, mut slopes) = (vec![0.0; size], vec![vec![0.0; size]; looked_for.len() + columns.len()]);
        // Orekit asks at every place for a mass and how the satellite is turned; a place before the start may be anywhere if the first step is short
        let mut possible = Ok(());
        let mut watching = watching(watched)?;
        pass_with_partials(&forces, self.start, &self.state(&orbit), &parameters, dates.last().ok_or_else(no_places)?.shifted(AFTER), &integrator.steps(&orbit)?, &dates, |place, state, tangent| {
            let [p, v] = [Vector3::new(state[0], state[1], state[2]), Vector3::new(state[3], state[4], state[5])];
            if possible.is_ok() {
                if state[6] <= 0.0 { possible = Err(Error::new(Orekit::NotPositiveSpacecraftMass, [state[6].into()])); }
                else if forces.more.is_some_and(|more| !more.scene.attitude.is_defined(p, v)) { possible = Err(crate::attitude::no_axes()); }
            }
            let (matrix, rows) = (tangent.matrix(), width * place..width * (place + 1));
            values[rows.clone()].copy_from_slice(&state[..width]);
            let (by_elements, by_parameters) = slopes.split_at_mut(looked_for.len());
            for (slope, &j) in by_elements.iter_mut().zip(&looked_for) { for (i, to) in slope[rows.clone()].iter_mut().enumerate() { *to = matrix[i][j] * elements[j].scale; } }
            for (k, (slope, a)) in by_parameters.iter_mut().zip(&columns).enumerate() { for (to, x) in slope[rows.clone()].iter_mut().zip(tangent.column(k)) { *to = x * a.driver.scale; } }
        }, watching.as_mut())?;
        possible.map(|()| (values, slopes))
    }
}

fn split(y: [f64; 7]) -> [Vector3; 2] { [Vector3::new(y[0], y[1], y[2]), Vector3::new(y[3], y[4], y[5])] }

/// For parameters that are not those of the model.
#[cold]
fn other_model() -> Error { Error::refused("parameters of another model") }

/// `check` says what is wrong so many seconds after the start, where the model gives no number.
fn analytical(model: &impl crate::analytical::Model, dates: impl Iterator<Item = Epoch>, check: impl Fn(f64) -> Result<(), Error>) -> Places {
    dates.map(|d| {
        let dt = d.since(model.start());
        let [s] = model.states(Lanes([dt]));
        if s[0].is_nan() { check(dt)?; Err(Error::unchecked("a place that is not a number")) } else { Ok([Vector3::new(s[0], s[1], s[2]), Vector3::new(s[3], s[4], s[5])]) }
    }).collect()
}

/// Two-line elements whose SGP4 or SDP4 fits places in TEME best, for the date of others from which the search starts;
/// also with another drag term if `bstar` is true. Orekit counts the new set of elements as the next one.
pub fn fit_tle(template: &Tle, bstar: bool, places: &[Place], request: Request) -> Result<(Tle, Fit), Error> {
    const SMALL: f64 = 1.0 / (1u64 << 22) as f64;
    const TURN: f64 = 1.0 / (1u64 << 32) as f64;
    let mut unknowns = vec![Unknown { first: template.mean_motion, scale: TURN, least: 0.0, most: f64::INFINITY },
        Unknown { first: template.e, scale: SMALL, least: 0.0, most: 1.0 }, Unknown { first: template.i, scale: SMALL, least: 0.0, most: PI },
        free(template.pa, SMALL), free(template.raan, SMALL), free(template.mean_anomaly, SMALL)];
    if bstar { unknowns.push(free(template.bstar, 1.0 / (1u64 << 20) as f64)); }
    let fit = request.fit(&unknowns, places, request.by_differences(&unknowns, |values, places| {
        let model = Sgp4::new(template.with(values));
        model.at(template.epoch)?;
        places.iter().map(|p| model.at(p.date).map(|(p, v)| [p, v]).map_err(Error::from)).collect()
    }))?;
    Ok((template.with(&fit.values), fit))
}

impl Tle {
    /// The same satellite at the same date with other elements, and with another drag term if there is one more value.
    fn with(&self, values: &[f64]) -> Self {
        let [pa, raan, mean_anomaly] = [3, 4, 5].map(|i| normalize_angle(values[i], PI));
        Self { mean_motion: values[0], e: values[1], i: values[2], pa, raan, mean_anomaly, bstar: values.get(6).copied().unwrap_or(self.bstar), element_number: self.element_number + 1, ..self.clone() }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const MU: f64 = 3.986004415e14;
    const START: Epoch = Epoch(crate::time::TimeOffset::ZERO);
    const REQUEST: Request = Request { threshold: 1e-3, iterations: 50, only_positions: false };

    fn orbit(a: f64) -> Orbit { Orbit::new(Variables::Keplerian(Anomaly::Mean), [a, 0.01, 1.0, 0.5, 2.0, 3.0], MU).unwrap() }

    fn places(orbit: &Orbit, step: f64) -> Vec<Place> {
        (0..10).map(|i| { let (t, o) = (step * i as f64, orbit.shifted(step * i as f64).unwrap()); Place { date: START.shifted(t), position: o.position, velocity: o.velocity, mu: MU } }).collect()
    }

    fn unknowns(orbit: Orbit) -> Unknowns<'static> { Unknowns { start: START, orbit, mass: 1000.0, scale: 1.0, elements: [true; 6], free: &[] } }

    #[test]
    fn finds_an_orbit_again() {
        let (truth, guess) = (orbit(7.2e6), orbit(7.201e6));
        let found = unknowns(guess).fit(&Model::Keplerian, &places(&truth, 600.0), REQUEST).unwrap();
        for (x, y) in found.values.iter().zip(truth.values) { assert!((x - y).abs() < 1e-6 * y.abs(), "{x} {y}"); }
        assert!(found.rms < 1e-2);
        assert_eq!(unknowns(guess).fit(&Model::Keplerian, &[], REQUEST).err(), Some(no_places()));
        let nothing = Unknowns { elements: [false; 6], ..unknowns(guess) };
        assert_eq!(nothing.fit(&Model::Keplerian, &places(&truth, 600.0), REQUEST).err(), Some(nothing_to_find()), "nothing to find");
        let once = Request { iterations: 1, ..REQUEST };
        assert_eq!(unknowns(guess).fit(&Model::Keplerian, &places(&truth, 600.0), once).err(), Some(Error::new(Hipparchus::MaxCountExceeded, [1.into()])));
    }

    #[test]
    fn integrated_derivatives_find_the_same_as_differences() {
        let (truth, integrator) = (orbit(7.2e6), Integrator { min_step: 1e-3, max_step: 300.0, tolerance: 1e-3 });
        let guess = orbit(7.2005e6);
        let guess = Orbit::new(Variables::Cartesian, [guess.position.x, guess.position.y, guess.position.z, guess.velocity.x, guess.velocity.y, guess.velocity.z], MU).unwrap();
        let forces = Forces { mu: MU, ..Forces::default() };
        let [a, b] = [false, true].map(|integrated| unknowns(guess).fit(&Model::Numerical(&forces, integrator, integrated), &places(&truth, 300.0), REQUEST).unwrap().values);
        for i in 0..6 { assert!((a[i] - b[i]).abs() < 1e-6 * a[i].abs().max(1.0), "{} {}", a[i], b[i]); }
        assert!((a[0] - truth.position.x).abs() < 1.0);
    }
    #[test]
    fn dates_of_a_sample_leave_out_the_end() {
        let seconds = |span, points| sample_dates(START, span, points).map(|all| all.iter().map(|d| d.since(START)).collect::<Vec<_>>());
        assert_eq!(seconds(1000.0, 5), Some(vec![0.0, 250.0, 500.0, 750.0]));
        // rounding decides
        assert_eq!(seconds(1000.0, 100).unwrap().len(), 100);
        assert_eq!(seconds(1000.0, 1), Some(vec![0.0]));
        assert_eq!(seconds(-1000.0, 5), Some(vec![]));
        assert_eq!(seconds(1000.0, 0), None);
    }

    #[test]
    fn finds_the_attraction_by_its_name() {
        let (truth, integrator) = (orbit(7.2e6), Integrator { min_step: 1e-3, max_step: 300.0, tolerance: 1e-3 });
        let start = Orbit::new(Variables::Cartesian, [truth.position.x, truth.position.y, truth.position.z, truth.velocity.x, truth.velocity.y, truth.velocity.z], MU * (1.0 + 1e-6)).unwrap();
        let forces = Forces { mu: start.mu, ..Forces::default() };
        let wanted = Unknowns { elements: [false; 6], free: &[CENTRAL_ATTRACTION], ..unknowns(start) };
        for integrated in [false, true] {
            let model = Model::Numerical(&forces, integrator, integrated);
            assert_eq!(model.names(start.mu), [CENTRAL_ATTRACTION]);
            let found = wanted.fit(&model, &places(&truth, 300.0), REQUEST).unwrap();
            assert_eq!((found.values.len(), found.values[6]), (7, found.parameters[0].value()));
            assert!((found.values[6] / MU - 1.0).abs() < 1e-9, "{}", found.values[6]);
            let unknown = Unknowns { free: &[CENTRAL_ATTRACTION, "thrust"], ..wanted };
            assert_eq!(unknown.fit(&model, &places(&truth, 300.0), REQUEST).err().map(|e| e.is(Orekit::UnsupportedParameterName)), Some(true));
        }
        // Orekit does not reach these when it integrates derivatives
        let late = Unknowns { start: START.shifted(1e4), ..wanted };
        assert_eq!(late.fit(&Model::Numerical(&forces, integrator, true), &places(&truth, 300.0), REQUEST).err(), Some(Error::refused(UNREACHED)));
        let elements = Unknowns { orbit: truth, ..wanted };
        assert_eq!(elements.fit(&Model::Numerical(&forces, integrator, true), &places(&truth, 300.0), REQUEST).err().map(|e| e.is(Orekit::OrbitTypeNotAllowed)), Some(true));
    }
}

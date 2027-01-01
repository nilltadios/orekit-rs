//! State transition matrices of all propagators: the counterpart of `Propagator.setupMatricesComputation` and `MatricesHarvester`.
use crate::errors::{Error, Hipparchus, Orekit};
use crate::analytical::flight::no_matrices;
use super::formula::Formula;
use super::provided::Provider;
use super::{Path, State, no_numbers, nowhere, unknown_numbers};
use crate::analytical::flight::{Flight, Theory};
use crate::frames::Earth;
use crate::gnss::partials::{matrices_of, Inertial, PARAMETERS};
use crate::tle::ResonanceCursor;
use crate::time::Epoch;
use crate::math::matrix::{dot, least_squares, multiply, solve, Matrix6, IDENTITY};
use crate::propagation::Parameter;
use crate::propagation::Variables;
use std::sync::{Arc, Mutex, MutexGuard};

/// Which matrices a propagator shall compute.
#[derive(Clone, Debug)]
pub struct Wanted {
    /// The name under which its states have them.
    pub name: String,
    /// The first one: how the elements that it uses, or position and velocity, change at the start with whatever they are asked by. The identity if there is none.
    pub first: Option<Matrix6>,
    /// Parameters, each with a column under its own name.
    pub columns: Vec<Column>,
}

/// How the motion changes with a parameter.
#[derive(Clone, Debug)]
pub struct Column {
    pub name: String,
    pub by: By,
    /// The first one, or zeros. A propagator by formula has no use for it.
    pub first: Option<[f64; 6]>,
}

/// What a column is about.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum By {
    /// A parameter of a force that is integrated.
    Force(Parameter),
    /// This parameter of a model: the only one of Brouwer-Lyddane (M2) and of two-line elements (B*), or one of [`PARAMETERS`] of a navigation message, in the order given there.
    Model(usize),
}

impl Wanted {
    /// Only the matrix, from the identity on.
    pub fn plain(name: impl Into<String>) -> Self { Self { name: name.into(), first: None, columns: Vec::new() } }

    /// As Orekit sorts the columns.
    pub(super) fn sorted(mut self) -> Self {
        self.columns.sort_by(|a, b| a.name.encode_utf16().cmp(b.name.encode_utf16()));
        self
    }
    /// The parameters of the forces, if there are no others.
    pub(super) fn forces(&self) -> Result<Vec<Parameter>, Error> { self.columns.iter().map(|c| if let By::Force(p) = c.by { Ok(p) } else { Err(no_matrices()) }).collect() }
    pub(super) fn names(&self) -> Vec<String> { self.columns.iter().map(|c| c.name.clone()).collect() }
}

/// Reads the matrices from states of the propagator that computes them, or of the ephemeris that it leaves.
pub trait Harvester: Send {
    /// The name of the matrix in the states.
    fn name(&self) -> &str;
    /// The names of the parameters, in the order of the columns.
    fn names(&self) -> Vec<String>;
    /// For mean elements whose states are osculating: makes the short-period terms with their derivatives for a mean state (`initializeFieldShortPeriodTerms` and `updateFieldShortPeriodTerms`).
    /// They come from the forces as the last propagation left them, so there are none while one goes on. For all others there is nothing to do.
    fn renew(&mut self, _mean: &State) -> Result<(), Error> { Ok(()) }
    /// Takes what this has to know besides the numbers in a state from this one (`setReferenceState`): for mean elements how these terms change there, which are zeros without [`Self::renew`], and for a
    /// propagator by formula all matrices.
    fn refer_to(&mut self, _reference: &State) -> Result<(), Error> { Ok(()) }
    /// How the elements or position and velocity change with those at the start, a row for each. `None` if the state has no such matrix.
    fn matrix(&self, state: &State) -> Result<Option<Matrix6>, Error>;
    /// How they change with the parameters, a column for each. `None` if there are no parameters.
    fn columns(&self, state: &State) -> Result<Option<Vec<[f64; 6]>>, Error>;
}

/// The matrix in a state.
pub(super) fn stored(state: &State, name: &str) -> Result<Option<Matrix6>, Error> {
    let Some(all) = state.data.get(name) else { return Ok(None) };
    if all.len() < 36 { return Err(no_numbers(name)); }
    Ok(Some(std::array::from_fn(|i| std::array::from_fn(|j| all[6 * i + j]))))
}

/// A column in a state.
pub(super) fn column(state: &State, name: &str) -> Result<[f64; 6], Error> {
    state.data.get(name).ok_or_else(|| unknown_numbers(name))?.first_chunk().copied().ok_or_else(|| no_numbers(name))
}

/// The matrices of a numerical propagation. States have those of position and velocity, whatever is integrated.
pub(super) struct Numerically { pub name: Arc<str>, pub names: Vec<String>, pub variables: Option<Variables> }

impl Numerically {
    /// How the elements change with position and velocity, unless the state itself goes by these.
    fn turning(&self, state: &State) -> Result<Matrix6, Error> {
        let (Path::Orbit(orbit), Some(variables)) = (&state.path, self.variables) else { return Ok(IDENTITY) };
        if orbit.variables == Variables::Cartesian { return Ok(IDENTITY); }
        orbit.jacobian(variables)
    }
}

impl Harvester for Numerically {
    fn name(&self) -> &str { &self.name }
    fn names(&self) -> Vec<String> { self.names.clone() }
    fn matrix(&self, state: &State) -> Result<Option<Matrix6>, Error> {
        let Some(all) = stored(state, &self.name)? else { return Ok(None) };
        Ok(Some(match &state.path { Path::Orbit(orbit) if orbit.variables != Variables::Cartesian => multiply(&self.turning(state)?, &all), _ => all }))
    }
    fn columns(&self, state: &State) -> Result<Option<Vec<[f64; 6]>>, Error> {
        if self.names.is_empty() { return Ok(None); }
        let turning = self.turning(state)?;
        self.names.iter().map(|name| { let c = column(state, name)?; Ok(turning.map(|row| dot(&row, &c))) }).collect::<Result<_, _>>().map(Some)
    }
}

/// The first matrix as it is integrated: by position and velocity, for one of these elements.
pub(super) fn matrix_by_place(state: &State, variables: Option<Variables>, first: &Matrix6) -> Result<Matrix6, Error> {
    let Path::Orbit(orbit) = &state.path else { return Ok(*first) };
    let mut rows = *first;
    if !solve(&mut turned(orbit, variables)?, &mut rows, f64::MIN_POSITIVE) { return Err(Hipparchus::SingularMatrix.into()); }
    Ok(rows)
}

/// The same for a column, which needs an orbit.
pub(super) fn column_by_place(state: &State, variables: Option<Variables>, first: &[f64; 6]) -> Result<[f64; 6], Error> {
    let Path::Orbit(orbit) = &state.path else { return Err(Orekit::UndefinedOrbit.into()) };
    let mut column = [0.0; 6];
    if !least_squares(&mut turned(orbit, variables)?, &mut first.clone(), &mut column, f64::MIN_POSITIVE) { return Err(Hipparchus::SingularMatrix.into()); }
    Ok(column)
}

/// The columns of the matrix by which elements change with position and velocity.
fn turned(orbit: &crate::orbits::Orbit, variables: Option<Variables>) -> Result<Matrix6, Error> {
    let rows = orbit.jacobian(variables.unwrap_or(Variables::Cartesian))?;
    Ok(std::array::from_fn(|j| std::array::from_fn(|i| rows[i][j])))
}

/// The matrices of a propagator by formula, of position and velocity (`AbstractAnalyticalMatricesHarvester`). As in Orekit it keeps those of the date for which it was asked last, whatever happens to the satellite meanwhile.
pub(super) struct Followed<'a> {
    /// The satellite as its propagator has it now.
    pub flight: Flight,
    earth: &'a Earth,
    columns: Vec<usize>,
    date: Epoch, matrix: Matrix6, parameters: Vec<[f64; 6]>,
}

impl<'a> Followed<'a> {
    pub fn new(flight: Flight, earth: &'a Earth, date: Epoch, wanted: &Wanted) -> Result<Self, Error> {
        let count = match flight.theory() { _ if flight.has_effects() => return Err(no_matrices()), Theory::Joined(_) => return Err(no_matrices()), Theory::BrouwerLyddane(..) | Theory::Tle(_) => 1, Theory::Navigation(..) => PARAMETERS, _ => 0 };
        let columns: Vec<usize> = wanted.columns.iter().map(|c| match c.by { By::Model(k) if k < count => Ok(k), _ => Err(no_matrices()) }).collect::<Result<_, _>>()?;
        Ok(Self { flight, earth, date, matrix: wanted.first.unwrap_or(IDENTITY), parameters: vec![[0.0; 6]; columns.len()], columns })
    }

    /// Goes to a date, unless it was there last.
    fn go(&mut self, date: Epoch) -> Result<(), Error> { if date == self.date { Ok(()) } else { self.compute(date) } }

    fn compute(&mut self, date: Epoch) -> Result<(), Error> {
        let rows = match (self.columns.is_empty(), self.flight.theory()) {
            (true, _) => self.rows::<6>(date, |f, earth, dates, out| f.matrices(earth, dates, out)),
            (_, Theory::Navigation(satellite, frame)) => { self.rows::<{ 6 + PARAMETERS }>(date, |_, earth, dates, out| matrices_of(satellite, *frame, earth, dates, out)) }
            _ => self.rows::<7>(date, |f, earth, dates, out| f.matrices_with_drag(earth, dates, out).unwrap_or(Err(no_matrices()))),
        };
        // nothing is left if it cannot go there
        let (matrix, all) = rows.inspect_err(|_| (self.matrix, self.parameters) = ([[0.0; 6]; 6], vec![[0.0; 6]; self.columns.len()]))?;
        (self.date, self.matrix) = (date, matrix);
        self.parameters = self.columns.iter().map(|&k| all[k]).collect();
        Ok(())
    }

    /// The matrix at a date and a column for each parameter that the model gives then, if it can go there. They may be no numbers all the same.
    #[allow(clippy::type_complexity)]
    fn rows<const N: usize>(&self, date: Epoch, of: impl Fn(&Flight, &Earth, &[Epoch], &mut [[[f64; N]; 6]]) -> Result<(), Error>) -> Result<(Matrix6, Vec<[f64; 6]>), Error> {
        let ask = |dates: &[Epoch], out: &mut [[[f64; N]; 6]]| of(&self.flight, self.earth, dates, out);
        // the plain model fails for the same reason
        let why = |date| self.flight.at(date, &mut ResonanceCursor::default(), &|from: Inertial| from.from_earth(self.earth, date)).err().unwrap_or_else(|| nowhere(date));
        // where the model cannot go, it gives no numbers, forgets all and stays where it was, for which it then gives zeros
        let nothing = |rows: &[[f64; N]; 6]| rows.as_flattened().iter().all(|x| *x == 0.0);
        let (start, mut out) = (Formula::start(&self.flight), [[[0.0; N]; 6]; 3]);
        let rows = if date != start {
            ask(&[date], &mut out[..1])?;
            if out[0][0][0].is_nan() {
                ask(&[date, start], &mut out[..2])?;
                if nothing(&out[1]) { return Err(why(date)); }
            }
            out[0]
        } else {
            // it gives the identity for its own first date unless it comes from another one
            let mut there = start.shifted(1.0);
            ask(&[there, start], &mut out[..2])?;
            if nothing(&out[1]) {
                there = start.shifted(-1.0);
                ask(&[there, start], &mut out[..2])?;
                if nothing(&out[1]) { return Err(why(there)); }
            }
            if out[1][0][0].is_nan() {
                ask(&[there, start, there], &mut out)?;
                if nothing(&out[2]) { return Err(why(start)); }
            }
            out[1]
        };
        Ok((std::array::from_fn(|i| std::array::from_fn(|j| rows[i][j])), (6..N).map(|k| rows.map(|row| row[k])).collect()))
    }
}

/// The same as something that is computed for each state, and as what reads it.
#[derive(Clone)]
pub(super) struct Following<'a> { pub name: Arc<str>, pub names: Vec<String>, pub now: Arc<Mutex<Followed<'a>>> }

pub(super) fn open<'x, 'a>(now: &'x Mutex<Followed<'a>>) -> MutexGuard<'x, Followed<'a>> { now.lock().unwrap_or_else(|e| e.into_inner()) }

impl Provider for Following<'_> {
    fn name(&self) -> &str { &self.name }
    fn numbers(&self, state: &State) -> Result<Vec<f64>, Error> {
        let mut now = open(&self.now);
        now.go(state.date)?;
        Ok(now.matrix.as_flattened().to_vec())
    }
}

impl Harvester for Following<'_> {
    fn name(&self) -> &str { &self.name }
    fn names(&self) -> Vec<String> { self.names.clone() }
    fn refer_to(&mut self, reference: &State) -> Result<(), Error> { open(&self.now).compute(reference.date) }
    fn matrix(&self, state: &State) -> Result<Option<Matrix6>, Error> { stored(state, &self.name) }
    fn columns(&self, state: &State) -> Result<Option<Vec<[f64; 6]>>, Error> {
        let mut now = open(&self.now);
        now.go(state.date)?;
        Ok((!self.names.is_empty()).then(|| now.parameters.clone()))
    }
}

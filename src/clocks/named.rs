//! Clock models whose terms are parameters with names, as Orekit has all of them.
use super::{Clock, Offset, Samples, When};
use crate::errors::{Error, Orekit};
use crate::math::gradient::Gradient;
use crate::parameters::{unsupported, Driver, Drivers};
use crate::time::Epoch;

/// The end of the name of each term, after the name of the clock.
pub fn term_suffix(term: usize) -> String {
    match term { 0 => "-clock-bias".into(), 1 => "-clock-drift".into(), 2 => "-clock-acceleration".into(), _ => format!("-clock-term-{term}") }
}

/// Size of a small change of a term.
const SCALE: f64 = 1.0 / 1024.0;

/// A clock model by the numbers that its parameters have among some [`Drivers`]. Models may have parameters in common.
#[derive(Clone, Debug)]
pub enum Model {
    /// Always the same offset. Orekit has no derivatives for it (F406 in `docs/UPSTREAM-FINDINGS.md`).
    Constant(usize),
    /// One for each power of the time since the reference date of the first one. See [`Model::polynomial`].
    Polynomial(Vec<usize>),
    /// Without parameters.
    Sampled(Samples<f64>),
    /// See [`Clock::Aggregated`].
    Aggregated(Vec<(Epoch, Option<Model>)>),
    Sum(Box<[Model; 2]>),
    /// The first minus the second.
    Difference(Box<[Model; 2]>),
}

/// A term of a clock with its value now.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Term {
    pub value: f64,
    /// Which of the numbers that are to be found it is, if it is one.
    pub found: Option<usize>,
    /// Whether there are derivatives for it.
    pub varies: bool,
}

impl Term {
    fn known(value: f64) -> Self { Self { value, found: None, varies: false } }

    /// Its value if `others` has all numbers that are to be found.
    pub fn now(&self, others: &[f64]) -> f64 { self.found.and_then(|k| others.get(k)).copied().unwrap_or(self.value) }

    /// Its number if there are derivatives for it.
    pub fn variable(&self) -> Option<usize> { self.found.filter(|_| self.varies) }
}

/// A clock model with the values that its parameters had when it was read.
#[derive(Clone, Debug)]
pub struct Reading {
    pub clock: Clock<Term>,
    /// The term for the bias, or an error if there is not exactly one with such a name.
    pub bias: Result<Term, Error>,
    /// The names of the first terms of all polynomials if one of these lacks its reference date, otherwise none.
    names: Vec<String>,
}

impl Clock<Term> {
    /// Adds the numbers of all terms for which there are derivatives, in Orekit's order; those that are there more than once also here.
    pub(crate) fn variables(&self, to: &mut Vec<usize>) {
        match self {
            Self::Constant(t) => to.extend(t.found),
            Self::Sampled(_) => {}
            Self::Polynomial { terms, .. } => to.extend(terms.iter().filter_map(Term::variable)),
            Self::Aggregated(spans) => for clock in spans.iter().filter_map(|s| s.1.as_ref()) { clock.variables(to); },
            Self::Sum(pair) | Self::Difference(pair) => for clock in pair.iter() { clock.variables(to); },
        }
    }

    /// The offset with derivatives, for which `variable` tells what a term is now. An error where the model has no offset or Orekit has no derivatives of it: if a polynomial has no terms or no reference date, which one with a single
    /// term does not need otherwise (F407 in `docs/UPSTREAM-FINDINGS.md`), or if any with more terms has none, also where another model counts.
    pub fn offset_with_derivatives<const N: usize>(&self, at: &When<Gradient<N>>, variable: &impl Fn(&Term) -> Gradient<N>) -> Result<Offset<Gradient<N>>, Error> {
        if !self.has_dates() { return Err(super::undated()); }
        self.offset_at(at, variable, true)
    }
}

impl Reading {
    /// The offset with the values that the numbers to be found have now.
    pub fn offset(&self, date: Epoch, others: &[f64]) -> Result<Offset<f64>, Error> {
        self.clock.offset_by(&date.into(), &|t| t.now(others)).map_err(|why| self.named(why, Some(date)))
    }

    /// The same with derivatives, see [`Clock::offset_with_derivatives`].
    pub fn offset_with_derivatives<const N: usize>(&self, at: &When<Gradient<N>>, variable: &impl Fn(&Term) -> Gradient<N>) -> Result<Offset<Gradient<N>>, Error> {
        self.clock.offset_with_derivatives(at, variable).map_err(|why| self.named(why, None))
    }

    /// The error with the name of the parameter that it is about.
    #[cold]
    fn named(&self, why: Error, date: Option<Epoch>) -> Error {
        if !why.is(Orekit::NoReferenceDateForParameter) { return why; }
        let name = self.clock.undated_at(date, &mut 0).and_then(|i| self.names.get(i));
        name.map_or(why, |name| Error::new(Orekit::NoReferenceDateForParameter, [name.as_str().into()]))
    }
}

/// Another parameter of a clock, with the value zero.
fn driver(name: &str, term: usize) -> Driver { Driver::of(&(name.to_owned() + &term_suffix(term)), 0.0, SCALE, Driver::FREE) }

impl Model {
    /// The name of its parameter is always `a0`, so that all models of this kind in an orbit determination have the same offset.
    pub fn constant(all: &mut Drivers, offset: f64) -> Self { Self::Constant(all.insert(Driver::of("a0", 0.0, SCALE, Driver::FREE).with(offset))) }

    /// A polynomial of the time since a date, which only a single term does not need. The names of the parameters begin with that of the clock.
    pub fn polynomial(all: &mut Drivers, reference: Option<Epoch>, name: &str, terms: &[f64]) -> Result<Self, Error> {
        if reference.is_none() && terms.len() != 1 { return Err(Error::new(Orekit::NoReferenceDateForParameter, [(name.to_owned() + &term_suffix(0)).into()])); }
        let reference_date = Some(reference.unwrap_or(Epoch::J2000_TAI));
        let mut insert = |(i, &value): (usize, &f64)| {
            let mut term = driver(name, i).with(value);
            term.reference_date = reference_date;
            all.insert(term)
        };
        Ok(Self::Polynomial(terms.iter().enumerate().map(&mut insert).collect()))
    }

    /// That of a station or satellite for which nothing else is known: three terms, without a reference date until somebody sets one.
    pub fn of_participant(all: &mut Drivers, name: &str) -> Self { Self::Polynomial((0..3).map(|i| all.insert(driver(name, i))).collect()) }

    /// A polynomial whose parameters are there already, with the names that they have in Orekit.
    pub fn from_parameters(all: &Drivers, terms: Vec<usize>) -> Result<Self, Error> {
        let first = terms.first().map_or("", |&id| &all[id].name);
        let name = first.strip_suffix(&term_suffix(0)).unwrap_or(first);
        for (i, &id) in terms.iter().enumerate() {
            let wanted = name.to_owned() + &term_suffix(i);
            if all[id].name != wanted { return Err(Error::new(Orekit::UnsupportedParameterName, [all[id].name.as_str().into(), wanted.into()])); }
        }
        Ok(Self::Polynomial(terms))
    }

    /// All parameters in Orekit's order; those that models have in common are there more than once.
    pub fn parameters(&self) -> Vec<usize> {
        match self {
            Self::Constant(id) => vec![*id],
            Self::Polynomial(terms) => terms.clone(),
            Self::Sampled(_) => Vec::new(),
            Self::Aggregated(spans) => spans.iter().filter_map(|s| s.1.as_ref()).flat_map(Self::parameters).collect(),
            Self::Sum(pair) | Self::Difference(pair) => pair.iter().flat_map(Self::parameters).collect(),
        }
    }

    /// The parameter of a term by its name, of which there must be only one. As in Orekit, a name is enough for the first three terms if it has the usual end somewhere, but
    /// those of later terms never fit, as they begin with the name of the clock.
    pub fn term(&self, all: &Drivers, term: usize) -> Result<usize, Error> {
        let (ids, suffix) = (self.parameters(), term_suffix(term));
        let mut fit = ids.iter().copied().filter(|&id| if term > 2 { all[id].name == suffix } else { all[id].name.contains(&suffix) });
        fit.next().filter(|_| term > 2 || fit.next().is_none()).ok_or_else(|| unsupported(&suffix, ids.iter().map(|&id| all[id].name.as_str())))
    }

    /// The model with the values that the parameters have now. `number` tells which of the numbers that are to be found a parameter is, if it is one.
    pub fn read(&self, all: &Drivers, number: &impl Fn(&Driver) -> Option<usize>) -> Reading {
        let clock = self.clock(all, number);
        let names = if clock.has_dates() { Vec::new() } else { self.firsts(all) };
        Reading { clock, names, bias: self.term(all, 0).map(|id| Term { value: all[id].value(), found: number(&all[id]), varies: true }) }
    }

    /// The names of the first terms of all polynomials.
    fn firsts(&self, all: &Drivers) -> Vec<String> {
        match self {
            Self::Constant(_) | Self::Sampled(_) => Vec::new(),
            Self::Polynomial(terms) => vec![terms.first().map_or(String::new(), |&id| all[id].name.clone())],
            Self::Aggregated(spans) => spans.iter().filter_map(|s| s.1.as_ref()).flat_map(|m| m.firsts(all)).collect(),
            Self::Sum(pair) | Self::Difference(pair) => pair.iter().flat_map(|m| m.firsts(all)).collect(),
        }
    }

    fn clock(&self, all: &Drivers, number: &impl Fn(&Driver) -> Option<usize>) -> Clock<Term> {
        let term = |id: usize, varies: bool| Term { value: all[id].value(), found: number(&all[id]), varies };
        let pair = |[a, b]: &[Self; 2]| Box::new([a.clock(all, number), b.clock(all, number)]);
        match self {
            Self::Constant(id) => Clock::Constant(term(*id, false)),
            Self::Polynomial(terms) => Clock::Polynomial {
                reference: terms.first().and_then(|&id| all[id].reference_date).map(|date| When { date, shift: Term::known(0.0) }),
                terms: terms.iter().map(|&id| term(id, true)).collect(),
            },
            Self::Sampled(samples) => Clock::Sampled(samples.map(&Term::known)),
            Self::Aggregated(spans) => Clock::Aggregated(spans.iter().map(|(start, model)| (*start, model.as_ref().map(|m| m.clock(all, number)))).collect()),
            Self::Sum(p) => Clock::Sum(pair(p)),
            Self::Difference(p) => Clock::Difference(pair(p)),
        }
    }

    /// First and last date, see [`Clock::validity`]. That of a constant or a polynomial is the one of its first parameter.
    pub fn validity(&self, all: &Drivers) -> Result<[Epoch; 2], Error> {
        match self {
            Self::Constant(id) => Ok(all[*id].validity),
            Self::Polynomial(terms) => terms.first().map(|&id| all[id].validity).ok_or_else(|| Error::unchecked("the validity of a polynomial without terms")),
            Self::Sampled(samples) => Ok(samples.validity()),
            // only the spans count here
            Self::Aggregated(_) => self.clock(all, &|_| None).validity(),
            Self::Sum(pair) | Self::Difference(pair) => {
                let ([a, b], [c, d]) = (pair[0].validity(all)?, pair[1].validity(all)?);
                Ok([a.max(c), b.min(d)])
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_of_terms() {
        let mut all = Drivers::new();
        let Ok(Model::Polynomial(terms)) = Model::polynomial(&mut all, Some(Epoch::J2000), "GRSM", &[1.0, 2.0, 3.0, 4.0]) else { panic!() };
        assert_eq!(terms.iter().map(|&id| all[id].name.as_str()).collect::<Vec<_>>(), ["GRSM-clock-bias", "GRSM-clock-drift", "GRSM-clock-acceleration", "GRSM-clock-term-3"]);
        assert!(Model::from_parameters(&all, terms.clone()).is_ok());
        assert_eq!(Model::from_parameters(&all, vec![terms[0], terms[2]]).unwrap_err().to_string(), "unsupported parameter name GRSM-clock-acceleration, supported names: GRSM-clock-drift");
        assert_eq!(Model::polynomial(&mut all, None, "x", &[1.0, 2.0]).unwrap_err(), Error::new(Orekit::NoReferenceDateForParameter, ["x-clock-bias".into()]));
        let model = Model::Polynomial(terms.clone());
        assert_eq!((model.term(&all, 1), model.term(&all, 3).is_err()), (Ok(terms[1]), true));
    }

    #[test]
    fn derivatives_by_what_is_selected() {
        let mut all = Drivers::new();
        let before = Model::constant(&mut all, 7.0);
        let after = Model::polynomial(&mut all, Some(Epoch::J2000), "sat", &[1.0, 2.0, 3.0]).unwrap();
        let ids = after.parameters();
        all.select(ids[1], true);
        let model = Model::Aggregated(vec![(Epoch::PAST_INFINITY, Some(before)), (Epoch::J2000, Some(after))]);
        let clock = model.read(&all, &|d| d.selected.then_some(0)).clock;
        let gradient = |t: &Term| t.variable().map_or(Gradient::constant(t.value), |i| Gradient::<1>::variable(i, t.value));
        let at = |dt: f64| clock.offset_with_derivatives(&Epoch::J2000.shifted(dt).into(), &gradient).unwrap();
        assert_eq!((at(2.0).bias, at(2.0).rate), (Gradient { v: 17.0, d: [2.0] }, Gradient { v: 14.0, d: [1.0] }));
        assert_eq!(at(-2.0).bias, Gradient::constant(7.0));
        // the current value of what is to be found
        assert_eq!(clock.offset_by::<f64>(&Epoch::J2000.shifted(2.0).into(), &|t| t.now(&[5.0])).unwrap().bias, 23.0);
        // a single term without a date
        let one = { let id = Model::of_participant(&mut all, "one").parameters()[0]; Model::from_parameters(&all, vec![id]) }.unwrap().read(&all, &|_| None).clock;
        assert_eq!((one.offset_by::<f64>(&Epoch::J2000.into(), &|t| t.value).unwrap().bias, one.offset_with_derivatives(&Epoch::J2000.into(), &gradient).is_err()), (0.0, true));
        // no derivatives as long as any reference date is missing
        let mut spans = vec![(Epoch::PAST_INFINITY, Some(model.clone()))];
        spans.push((Epoch::J2000.shifted(9.0), Some(Model::of_participant(&mut all, "station"))));
        let clock = Model::Aggregated(spans).read(&all, &|_| None).clock;
        assert!(clock.offset_by::<f64>(&Epoch::J2000.into(), &|t| t.value).is_ok());
        assert!(clock.offset_with_derivatives(&Epoch::J2000.into(), &gradient).unwrap_err().is(Orekit::NoReferenceDateForParameter));
    }
}

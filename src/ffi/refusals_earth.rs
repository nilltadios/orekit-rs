//! What Orekit refuses of clocks, the shape of the Earth, its air and magnetic field and the places of bodies, for [`super::refusals`].
use super::refusals::Words;
use super::Context;
use crate::atmosphere::gradient::{dtm2000, harris_priester, jb2008};
use crate::atmosphere::msis::{Seasons, Settings};
use crate::atmosphere::{dtm2000 as dtm, jacchia_bowman as jb, Activities, Atmosphere, Known, SolarIndices, SpaceWeather};
use crate::bodies::{Body, Ephemeris};
use crate::clocks::{Clock, Model, Offset, Samples};
use crate::coordinates::Triple;
use crate::ellipsoid::field::FieldGeodetic;
use crate::ellipsoid::{Ellipsoid, Triaxial};
use crate::errors::Error;
use crate::frames::StaticTransform;
use crate::ground::Station;
use crate::magnetic::MagneticModels;
use crate::math::field_line::FieldLine;
use crate::math::line::Line;
use crate::math::{Rotation, Vector3};
use crate::parameters::{Driver, Drivers};
use crate::time::Epoch;
use std::sync::OnceLock;

/// The files that questions are about, read by the first one.
struct Files { weather: SpaceWeather, indices: SolarIndices, ephemeris: Ephemeris }

static FILES: OnceLock<Files> = OnceLock::new();

pub(super) fn answer(ctx: &Context, name: &str, mut q: Words) -> Result<(), Error> {
    match name {
        "clock" => clock(q),
        "ellipsoid" => ellipsoid(q),
        "air" => air(ctx, q),
        "body" => { let (body, date) = (Body::ALL[q.whole() as usize], q.date()); files(ctx, &mut q).ephemeris.check(body, date) }
        _ => { let (year, file) = (q.number(), q.text()); MagneticModels::parse(&read(file)).expect("models of the magnetic field").at(year).map(|_| ()) }
    }
}

fn read(file: &str) -> String { String::from_utf8_lossy(&std::fs::read(file).expect("a file")).into_owned() }

fn files(ctx: &Context, q: &mut Words) -> &'static Files {
    FILES.get_or_init(|| {
        let mut folder = || q.text().to_owned();
        let (weather, fluxes, storms, ephemeris) = (folder(), folder(), folder(), folder());
        let utc = &ctx.earth.utc;
        Files {
            weather: SpaceWeather::parse(&read(&weather), utc).expect("space weather"), indices: SolarIndices::parse(&read(&fluxes), &read(&storms), utc).expect("solar indices"),
            ephemeris: Ephemeris::parse(&std::fs::read(ephemeris).expect("an ephemeris"), &Body::ALL, None).expect("an ephemeris"),
        }
    })
}

fn clock(mut q: Words) -> Result<(), Error> {
    let (kind, at) = (q.whole(), Epoch::J2000.shifted(q.number()));
    match kind {
        0 => { let terms: Vec<f64> = (0..q.whole()).map(|_| q.number()).collect(); Offset::from_terms(at.into(), &terms)?; }
        1 => { samples(&mut q)?.offset(&at.into())?; }
        // one or two models with nothing before, between and after them
        2 => {
            let mut spans = vec![(Epoch::PAST_INFINITY, None)];
            for _ in 0..q.whole() {
                let [start, end] = [0; 2].map(|_| Epoch::J2000.shifted(q.number()));
                let model = if q.whole() == 1 { samples(&mut q)? } else { Clock::Constant(1.0) };
                spans.extend([(start, Some(model)), (end, None)]);
            }
            let clock = Clock::Aggregated(spans);
            clock.validity()?;
            clock.offset(&at.into())?;
        }
        3 => { Clock::Sum(Box::new([samples(&mut q)?, samples(&mut q)?])).offset(&at.into())?; }
        4 => { Clock::Difference(Box::new([samples(&mut q)?, samples(&mut q)?])).offset(&at.into())?; }
        5 => {
            let (dated, terms) = (q.whole() == 1, q.whole());
            let terms: Vec<f64> = (0..terms).map(|_| q.number()).collect();
            Model::polynomial(&mut Drivers::new(), dated.then_some(at), q.text(), &terms)?;
        }
        _ => {
            let mut all = Drivers::new();
            let ids = (0..q.whole()).map(|_| all.insert(Driver::of(q.text(), 0.0, 1.0, Driver::FREE))).collect();
            Model::from_parameters(&all, ids)?;
        }
    }
    Ok(())
}

fn samples(q: &mut Words) -> Result<Clock<f64>, Error> {
    let (points, n) = (q.whole(), q.whole());
    let offsets = (0..n).map(|_| { let [dt, bias, rate, acceleration] = q.numbers(); Offset { at: Epoch::J2000.shifted(dt).into(), bias, rate, acceleration } }).collect();
    Ok(Clock::Sampled(Samples::new(offsets, points as usize)?))
}

fn ellipsoid(mut q: Words) -> Result<(), Error> {
    let (kind, with_derivatives, [radius, flattening]) = (q.whole(), q.whole() == 1, q.numbers());
    let earth = Ellipsoid { radius, flattening };
    if kind == 4 {
        let [latitude, longitude, altitude, distance, azimuth, elevation] = q.numbers();
        return Station::new(&earth, latitude, longitude, altitude).limit(&earth, distance, azimuth, elevation).map(|_| ());
    }
    let (a, b, altitude) = (q.vector(), q.vector(), q.number());
    let [x, y] = [a, b].map(|v| Triple([v.x, v.y, v.z]));
    match (kind, with_derivatives) {
        (0, false) => { Triaxial::from(earth).limb(a, b)?; }
        (0, true) => { Triaxial::from(earth).field_limb(x, y)?; }
        (1, false) => { Triaxial::from(earth).plane_section(a, b)?; }
        (1, true) => { Triaxial::from(earth).field_plane_section(x, y)?; }
        (2, false) => { earth.lowest_between(a, b)?; }
        (2, true) => { earth.field_lowest_between(x, y)?; }
        (_, false) => { earth.at_altitude(&Line::through(a, b)?, altitude, a, &StaticTransform { translation: Vector3::ZERO, rotation: Rotation::IDENTITY })?; }
        (_, true) => { earth.field_at_altitude(&FieldLine::through(x, y)?, altitude, x, None)?; }
    }
    Ok(())
}

fn air(ctx: &Context, mut q: Words) -> Result<(), Error> {
    let (kind, earth) = (q.whole(), Ellipsoid::WGS84);
    if kind == 0 { return Settings::USUAL.with_switch(q.whole(), q.whole()).map(|_| ()); }
    if kind == 1 { return harris_priester(&earth, 4.0, Triple(q.numbers()), Triple(q.numbers())).map(|_| ()); }
    if kind < 4 {
        let [latitude, longitude, altitude] = q.numbers();
        let place = FieldGeodetic { latitude, longitude, altitude };
        if kind == 2 { return dtm2000(&dtm::Season::new(100), &place, 1.0, &dtm::Indices { flux: 150.0, mean_flux: 150.0, kp3: 2.0, kp24: 2.0 }).map(|_| ()); }
        let always = jb::Indices { f10: 150.0, f10b: 150.0, s10: 150.0, s10b: 150.0, m10: 150.0, m10b: 150.0, y10: 150.0, y10b: 150.0, storm: 20.0 };
        return jb2008(&ctx.earth.utc, 54_000.25, [1.0, 0.2], &place, &always).map(|_| ());
    }
    let (date, place): (Epoch, Vector3) = (q.date(), q.vector());
    let Files { weather, indices, ephemeris } = files(ctx, &mut q);
    let model = match kind {
        4 => Atmosphere::HarrisPriester { ephemeris, exponent: 4.0 },
        5 => Atmosphere::Dtm2000 { ephemeris, activity: Known::Table(Activities::Measured(weather)) },
        6 => Atmosphere::JacchiaBowman { version: jb::Version::Jb2008, ephemeris, activity: Known::Table(indices) },
        _ => Atmosphere::Nrlmsise00(Activities::Measured(weather)),
    };
    model.density(&ctx.earth, &earth, date, place, &ctx.earth.gcrf_to_itrf(date, None), &mut Seasons::default()).map(|_| ())
}

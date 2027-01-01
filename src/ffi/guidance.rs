//! Attitude laws for propagations with forces, which can follow each other. They arrive in the list of integers of the forces.
use super::attitudes::{self, lof};
use super::events::Reader;
use super::framed::Laws as Framed;
use super::tree::Growing;
use crate::errors::Error;
use crate::attitude::{Blend, Change, Duration, Guidance, Law, Motion, Path, State, Table, TorqueFree, Turning};
use crate::bodies::{Body, Ephemeris};
use crate::ellipsoid::Ellipsoid;
use crate::frames::Frame;
use crate::math::Vector3;
use crate::time::Epoch;
use std::ptr::null;
use std::sync::Arc;

/// A function of the caller, from dates and numbers to numbers. It returns 0 if it succeeds, and may be called by several threads.
type Asked = extern "C" fn(*const Epoch, *const f64, *mut f64) -> i32;

/// Where the attitudes of a propagation go: at the dates that are wanted, then at the end.
#[derive(Clone, Copy)]
struct Output(*mut [f64; 10], usize);
// only the propagation of the satellite writes to it
unsafe impl Send for Output {}
unsafe impl Sync for Output {}

impl Output {
    fn put(&self, k: Option<usize>, motion: Motion) {
        let k = k.unwrap_or(self.1);
        if k <= self.1 { unsafe { *self.0.add(k) = motion.to_array(); } }
    }
}

fn ask<const N: usize>(f: Asked, dates: &[Epoch], numbers: &[f64]) -> Result<[f64; N], Error> {
    let mut out = [f64::NAN; N];
    (f(dates.as_ptr(), if numbers.is_empty() { null() } else { numbers.as_ptr() }, out.as_mut_ptr()) == 0).then_some(out).ok_or_else(|| Error::told("the function of the caller failed"))
}

fn state_numbers(s: State) -> [f64; 9] {
    let (p, v, a) = (s.position, s.velocity, s.acceleration);
    [p.x, p.y, p.z, v.x, v.y, v.z, a.x, a.y, a.z]
}

fn size(c: &mut Reader) -> Option<usize> { usize::try_from(c.int()?).ok() }

/// The address of a function that the caller vouches for, or none if it is 0.
fn function(c: &mut Reader) -> Option<Option<Asked>> {
    let address = size(c)?;
    Some(if address == 0 { None } else { Some(unsafe { std::mem::transmute::<usize, Asked>(address) }) })
}

fn motion(c: &mut Reader) -> Option<Motion> {
    let mut numbers = [0.0; 10];
    for x in &mut numbers { *x = c.double()?; }
    Some(Motion::from_slice(&numbers))
}

/// What laws are read with: the ellipsoid of the Earth, and the frames of a tree if there is one.
pub(super) struct Reading<'r> { pub ellipsoid: Ellipsoid, pub framed: Option<Framed<'r>> }

/// 0 one of `ffi::attitudes` with the body it points at, 1 a table, 2 several laws one after the other, 3 without torque, 4 another one of these that turns about an axis, 5 one of `ffi::framed`.
pub(super) fn law(c: &mut Reader, with: &mut Reading<'_>, depth: u32) -> Option<Law> {
    if depth == 0 { return None; }
    Some(match c.int()? {
        0 => attitudes::Law::read(c, with.ellipsoid)?.law(*Body::ALL.get(size(c)?)?)?,
        1 => {
            let rows = c.list(|c| Some((c.date()?, motion(c)?)))?;
            let table = Table::new(rows, size(c)?, size(c)?).ok()?;
            Law::Table(table, if c.flag()? { Some(lof(i32::try_from(c.int()?).ok()?, i32::try_from(c.int()?).ok()?)?) } else { None })
        }
        2 => Law::Joined(c.list(|c| Some((c.date()?, law(c, with, depth - 1)?)))?),
        3 => {
            let (start, motion) = (c.date()?, motion(c)?);
            let mut axis = || Some((c.double()?, c.vector()?));
            Law::Free(TorqueFree::new(start, motion, [axis()?, axis()?, axis()?]).ok()?)
        }
        4 => Law::Spinning { base: Box::new(law(c, with, depth - 1)?), start: c.date()?, axis: c.vector()?, rate: c.double()? },
        5 => Law::Framed(Box::new(with.framed.as_mut()?.law(c)?)),
        _ => return None,
    })
}

fn turning(c: &mut Reader) -> Option<Turning> {
    let duration = match function(c)? {
        None => Duration::Fixed(c.double()?),
        Some(f) => Duration::Asked(Arc::new(move |date, state, mass, attitude| {
            let mut numbers = state_numbers(state).to_vec();
            numbers.push(mass);
            numbers.extend(attitude.to_array());
            Ok(ask::<1>(f, &[date], &numbers)?[0])
        })),
    };
    let blend = match function(c)? {
        None => Blend::Conditions(size(c)?),
        Some(f) => Blend::Own(Arc::new(move |[(d0, a0), (d1, a1)], date, state| {
            let mut numbers = a0.to_array().to_vec();
            numbers.extend(a1.to_array());
            numbers.extend(state_numbers(state));
            Ok(Motion::from_slice(&ask::<10>(f, &[d0, d1, date], &numbers)?))
        })),
    };
    let path = function(c)?.map(|f| -> Path {
        Arc::new(move |date| {
            let [x, y, z, vx, vy, vz, ax, ay, az] = ask::<9>(f, &[date], &[])?;
            Ok(State { position: Vector3::new(x, y, z), velocity: Vector3::new(vx, vy, vz), acceleration: Vector3::new(ax, ay, az) })
        })
    });
    Some(Turning { duration, blend, path })
}

/// Where the attitudes go and at how many dates, a tree of frames and the frame of the motion in it, or 0, the laws, the first of them, what changes them, and the laws of single engines and
/// impulses after their numbers. The caller vouches for the tree, in which nothing else may happen at the same time.
pub(super) fn read<'a>(c: &mut Reader, ellipsoid: Ellipsoid, ephemeris: Option<&'a Ephemeris>) -> Option<(Guidance, Option<(&'a Growing, Frame)>)> {
    let output = Output(size(c)? as *mut [f64; 10], size(c)?);
    let tree = size(c)? as *mut Growing;
    // it lives as long as the propagation, which is all that the tree is asked for
    let ephemeris = ephemeris.map(|e| unsafe { &*std::ptr::from_ref(e) });
    let mut with = Reading { ellipsoid, framed: unsafe { tree.as_mut() }.map(|tree| Framed::new(tree, ephemeris)) };
    let own = match &with.framed { Some(framed) => Some(framed.frame(c)?), None => None };
    let laws = c.list(|c| law(c, &mut with, 8))?;
    let first = size(c)?;
    let changes = c.list(|c| Some(Change { detector: c.detector()?, increasing: c.flag()?, decreasing: c.flag()?, past: size(c)?, future: size(c)?,
        turning: if c.flag()? { Some(turning(c)?) } else { None } }))?;
    let mut guidance = Guidance::new(laws, first, changes).ok()?;
    for (engine, law) in c.list(|c| Some((size(c)?, law(c, &mut with, 8)?)))? { guidance = guidance.with_engine(engine, law); }
    for (impulse, law) in c.list(|c| Some((size(c)?, law(c, &mut with, 8)?)))? { guidance = guidance.with_impulse(impulse, law); }
    if !output.0.is_null() { guidance = guidance.telling(Arc::new(move |k, motion| output.put(k, motion))); }
    Some((guidance, own.map(|own| (unsafe { &*tree }, own))))
}

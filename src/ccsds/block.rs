//! Groups of keys, each described by a table.
use super::names::{Center, FrameKind, FrameName};
use super::token::*;
use super::times::{read_time_system, Clock, Counter, Reads};
use crate::errors::{Error, Orekit, Part};
use crate::units::Unit;
use crate::math::Rotation;
use crate::time::Epoch;
use std::sync::OnceLock;

/// What the value of a key is.
#[derive(Clone, Copy, Debug)]
pub enum Type {
    /// Text with single blanks instead of underscores and runs of blanks, the same in upper case, and text as it is.
    Text, Upper, Free,
    /// Lists separated by commas.
    TextList, UpperList, FreeList,
    Integer,
    /// Integers separated by commas or blanks.
    Integers(char),
    Character, Flag, Date, TimeSystem,
    /// A number with its unit, or several separated by blanks.
    Number(&'static str), Numbers(&'static str),
    /// Three numbers with their unit.
    Vector(&'static str),
    /// A quaternion with the scalar part last, which gets normalized.
    Quaternion,
    Frame(&'static [FrameKind]),
    Center, Centers, RotationOrder, Units,
    Choice(&'static [&'static str]), Choices(&'static [&'static str]),
    /// YES, NO or N/A.
    Maneuverable,
    /// Method to find the probability of a collision, and a gravity field such as `EGM-96: 36D 36O`, from the text as it is
    /// or with single blanks instead of underscores.
    Method { raw: bool }, Gravity { raw: bool },
    /// Method of an orbit determination, with a tool behind a colon.
    OrbitMethod,
    /// One of some texts, taken as they are, with the names they stand for.
    Named(&'static [(&'static str, &'static str)]),
    /// Whether the text in upper case, with single blanks, has some property; None is an error.
    Test(fn(&str) -> Option<bool>),
    /// Another name of a key.
    Same(&'static str),
}

#[derive(Clone, Copy, Debug)]
pub struct Key {
    pub name: &'static str,
    pub kind: Type,
    /// Whether comments can follow this key, unlike the others of the table, or the other way around.
    exception: bool,
}

impl Key {
    pub const fn new(name: &'static str, kind: Type) -> Self { Self { name, kind, exception: false } }
    /// Comments can still follow after this key.
    pub const fn open(self) -> Self { Self { exception: true, ..self } }
    /// No comments follow after this key, in a table of [`Table::open`].
    pub const fn closing(self) -> Self { Self { exception: true, ..self } }
}

pub const fn number(name: &'static str, unit: &'static str) -> Key { Key::new(name, Type::Number(unit)) }
pub const fn text(name: &'static str) -> Key { Key::new(name, Type::Text) }
pub const fn upper(name: &'static str) -> Key { Key::new(name, Type::Upper) }
pub const fn free(name: &'static str) -> Key { Key::new(name, Type::Free) }
pub const fn integer(name: &'static str) -> Key { Key::new(name, Type::Integer) }
pub const fn date(name: &'static str) -> Key { Key::new(name, Type::Date) }
pub const fn choice(name: &'static str, names: &'static [&'static str]) -> Key { Key::new(name, Type::Choice(names)) }
pub const fn same(name: &'static str, of: &'static str) -> Key { Key::new(name, Type::Same(of)) }

pub struct Table { pub name: &'static str, pub keys: &'static [Key], open: bool, units: OnceLock<Vec<Unit>> }

impl Table {
    pub const fn new(name: &'static str, keys: &'static [Key]) -> Self { Self { name, keys, open: false, units: OnceLock::new() } }
    /// A table where comments can follow any key.
    pub const fn open(name: &'static str, keys: &'static [Key]) -> Self { Self { name, keys, open: true, units: OnceLock::new() } }

    /// Standard unit of a key.
    pub fn unit(&self, i: usize) -> Unit {
        let read = |k: &Key| match k.kind { Type::Number(u) | Type::Numbers(u) | Type::Vector(u) => Unit::parse(u).unwrap_or(Unit::ONE), _ => Unit::ONE };
        self.units.get_or_init(|| self.keys.iter().map(read).collect())[i]
    }

    pub fn position(&self, name: &str) -> Option<usize> {
        let i = self.keys.iter().position(|k| k.name == name)?;
        if let Type::Same(other) = self.keys[i].kind { self.position(other) } else { Some(i) }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Text(String),
    Texts(Vec<String>),
    Integer(i32),
    Integers(Vec<i32>),
    Number(f64),
    Numbers(Vec<f64>),
    Flag(bool),
    Choice(&'static str),
    Choices(Vec<&'static str>),
    Date(Epoch),
    Frame(FrameName),
    Center(Center),
    Centers(Vec<Center>),
    /// A name, with that of the method if Orekit knows it.
    Method(String, Option<&'static str>),
}

/// What dates are given in: the time system and, if dates may be a count from an event, the date of that event, and what the clock of a satellite shows there.
/// Without metadata before the data, `known` is false.
#[derive(Clone, Copy)]
pub struct Context<'u> { pub reads: Reads<'u>, pub system: Option<&'static str>, pub origin: Option<Epoch>, pub counter: Counter, pub known: bool }

impl<'u> Context<'u> {
    /// For dates that may count from that of the mission; `metadata` have the time system.
    pub fn mission(reads: Reads<'u>, metadata: Option<&Block>) -> Self {
        Self { reads, system: metadata.and_then(Block::time_system), origin: reads.times.mission, counter: Counter::PLAIN, known: metadata.is_some() }
    }

    /// The clock for the dates of a part of the message.
    pub fn clock(&self, t: &Token) -> Outcome<Clock<'u>> {
        if !self.known { return Err(Error::unchecked("a date without metadata")); }
        let system = self.system.ok_or_else(|| Error::new(Orekit::CcsdsTimeSystemNotReadYet, [t.line.into(), Part::File]))?;
        self.reads.clock(system, self.origin, self.counter)
    }

    pub fn date(&self, t: &Token) -> Outcome<Epoch> { self.clock(t)?.read(t.content) }

    /// A date that was kept as text until all metadata were known.
    pub fn late_date(&self, text: &str) -> Outcome<Epoch> {
        let system = self.system.ok_or_else(|| Error::unchecked("a date without TIME_SYSTEM"))?;
        self.reads.clock(system, self.origin, self.counter)?.read(text)
    }
}

/// Notes that a block ends which has not begun, after `n` others: Orekit takes it for one without anything, on which it fails only when it checks them all, but has no list without the first.
#[cold]
pub(super) fn no_start(n: usize, lost: &mut Option<usize>) -> Outcome {
    if n == 0 { return Err(Error::unchecked(NO_START)); }
    lost.get_or_insert(n);
    Ok(())
}

/// Checks the blocks before one that had no start, and fails if there is one.
pub(super) fn check_all<T>(all: &[T], lost: Option<usize>, check: impl FnMut(&T) -> Outcome) -> Outcome {
    all[..lost.unwrap_or(all.len())].iter().try_for_each(check)?;
    if lost.is_some() { Err(Error::unchecked(NO_START)) } else { Ok(()) }
}

const NO_START: &str = "a block ends that has not begun";

/// The values found for the keys of a table.
#[derive(Clone)]
pub struct Block {
    pub table: &'static Table,
    pub(super) notes: Comments,
    values: Vec<Option<Value>>,
    /// Where the next key is expected.
    next: usize,
}

impl std::fmt::Debug for Block {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        f.write_str(self.table.name)?;
        f.debug_map().entries(self.entries()).finish()
    }
}

impl Block {
    pub fn new(table: &'static Table) -> Self { Self { table, notes: Comments::default(), values: vec![None; table.keys.len()], next: 0 } }

    /// Reads the value of a key; false if this table has no such key, if comments are not accepted any more, or if Orekit looks for another place for the key.
    pub(super) fn take(&mut self, t: &Token, context: &Context) -> Outcome<bool> { offered(self.take_here(t, context)) }

    /// The same where Orekit does not look for another place.
    pub(super) fn take_here(&mut self, t: &Token, context: &Context) -> Outcome<bool> {
        if t.name == "COMMENT" { return Ok(self.notes.add(t)); }
        let keys = self.table.keys;
        let Some(i) = (self.next..keys.len()).chain(0..self.next).find(|&i| keys[i].name == t.name) else { return Ok(false) };
        let slot = if let Type::Same(other) = keys[i].kind { self.table.position(other).unwrap_or(i) } else { i };
        // Orekit asks the metadata before it looks at the token for some of them
        if !context.known && matches!(keys[slot].kind, Type::Number(_) | Type::Numbers(_) | Type::Vector(_) | Type::Center | Type::Centers) { return Err(Error::unchecked(format!("{} without metadata", t.name))); }
        if t.kind != Kind::Entry { return Ok(true); }
        self.next = i + 1;
        let plain = matches!(keys[slot].kind, Type::Text | Type::Upper | Type::Free | Type::TextList | Type::UpperList | Type::FreeList | Type::Integer | Type::Integers(_) | Type::Character
            | Type::Flag | Type::Choice(_) | Type::Choices(_) | Type::Maneuverable);
        if !context.known && !plain { return Err(Error::unchecked(format!("{} without metadata", t.name))); }
        let value = read(t, keys[slot].kind, || self.table.unit(slot), context)?;
        // a list of nothing but commas is the same as none
        let none = match &value { Value::Texts(v) => v.is_empty() && !matches!(keys[slot].kind, Type::Units), Value::Choices(v) => v.is_empty(), Value::Centers(v) => v.is_empty(), _ => false };
        self.values[slot] = if none { None } else { Some(value) };
        self.notes.closed |= keys[i].exception == self.table.open;
        Ok(true)
    }

    pub(super) fn time_system(&self) -> Option<&'static str> { if let Some(Value::Choice(s)) = self.get("TIME_SYSTEM") { Some(s) } else { None } }

    pub fn comments(&self) -> &[String] { &self.notes.lines }

    /// Keys with a value; a number that is NaN counts as missing.
    pub fn entries(&self) -> impl Iterator<Item = (&'static str, &Value)> {
        self.table.keys.iter().zip(&self.values).filter_map(|(k, v)| Some((k.name, v.as_ref()?))).filter(|(_, v)| !matches!(v, Value::Number(x) if x.is_nan()))
    }

    pub fn get(&self, name: &str) -> Option<&Value> { self.values[self.table.position(name)?].as_ref() }

    pub(super) fn set(&mut self, name: &str, value: Value) { if let Some(i) = self.table.position(name) { self.values[i] = Some(value); } }

    pub(super) fn clear(&mut self, name: &str) { if let Some(i) = self.table.position(name) { self.values[i] = None; } }

    pub fn number(&self, name: &str) -> Option<f64> { if let Some(Value::Number(v)) = self.get(name) && !v.is_nan() { Some(*v) } else { None } }
    pub fn list(&self, name: &str) -> Option<&[f64]> { if let Some(Value::Numbers(v)) = self.get(name) { Some(v) } else { None } }
    pub fn date(&self, name: &str) -> Option<Epoch> { if let Some(Value::Date(v)) = self.get(name) { Some(*v) } else { None } }
    pub fn integer(&self, name: &str) -> Option<i32> { if let Some(Value::Integer(v)) = self.get(name) { Some(*v) } else { None } }
    pub fn text(&self, name: &str) -> Option<&str> {
        match self.get(name)? { Value::Text(t) => Some(t), Value::Choice(t) => Some(t), Value::Frame(f) => Some(&f.name), Value::Center(c) => Some(&c.name), _ => None }
    }
    pub fn center(&self, name: &str) -> Option<&Center> { if let Some(Value::Center(c)) = self.get(name) { Some(c) } else { None } }
    pub fn frame(&self, name: &str) -> Option<&FrameName> { if let Some(Value::Frame(f)) = self.get(name) { Some(f) } else { None } }

    pub fn flag(&self, name: &str) -> Option<bool> { if let Some(Value::Flag(v)) = self.get(name) { Some(*v) } else { None } }

    pub(super) fn require(&self, names: &[&str]) -> Outcome {
        let lacks = |n: &&&str| match self.get(n) { None => true, Some(Value::Number(v)) => v.is_nan(), _ => false };
        names.iter().find(lacks).map_or(Ok(()), |n| Err(missing(n)))
    }

    /// Whether the sum of three numbers is one; `key` is what Orekit calls them together.
    pub(super) fn require_sum(&self, names: [&str; 3], key: &str) -> Outcome {
        let [a, b, c] = self.numbers(names);
        if (a + b + c).is_nan() { Err(missing(key)) } else { Ok(()) }
    }

    /// Whether some keys are there, be it with a number that is NaN, with the other error that Orekit has for some of them.
    pub(super) fn present(&self, names: &[&str]) -> Outcome {
        names.iter().find(|n| self.get(n).is_none()).map_or(Ok(()), |n| Err(Error::new(Orekit::CcsdsMissingKeyword, [(*n).into()])))
    }

    /// The same as [`Self::require`] for keys by their places in the table, with the other error that Orekit has for some of them.
    pub(super) fn require_all(&self, places: std::ops::Range<usize>) -> Outcome {
        let missing = |i: &usize| !matches!(self.values[*i], Some(Value::Number(v)) if !v.is_nan());
        places.into_iter().find(missing).map_or(Ok(()), |i| Err(Error::new(Orekit::CcsdsMissingKeyword, [self.table.keys[i].name.into()])))
    }

    /// A symmetric matrix whose lower half is given by the keys from `first` on; NaN where there is no value.
    pub(super) fn symmetric<const N: usize>(&self, first: usize) -> [[f64; N]; N] {
        std::array::from_fn(|i| std::array::from_fn(|j| {
            let (row, column) = (i.max(j), i.min(j));
            if let Some(Value::Number(v)) = self.values[first + row * (row + 1) / 2 + column] { v } else { f64::NAN }
        }))
    }

    /// Takes the comments of the block before if that turned out to have nothing else. As in Orekit, values after which
    /// comments could follow do not count, and are lost then.
    pub(super) fn adopt(previous: &mut Option<Self>, notes: &mut Comments) {
        let Some(block) = previous.as_mut().filter(|b| !b.notes.closed) else { return };
        if !notes.closed { notes.lines.append(&mut block.notes.lines); }
        *previous = None;
    }

    /// The values of some keys, NaN where there is none.
    pub fn numbers<const N: usize>(&self, names: [&str; N]) -> [f64; N] { names.map(|n| self.number(n).unwrap_or(f64::NAN)) }
}

fn read(t: &Token, kind: Type, unit: impl Fn() -> Unit, context: &Context) -> Outcome<Value> {
    let content = t.content;
    let one = |name: &str, of: &'static [&'static str]| {
        let name = name.replace(' ', "_");
        let upper = name.to_uppercase();
        of.iter().copied().find(|o| *o == name).or_else(|| of.iter().copied().find(|o| *o == upper)).ok_or_else(|| t.wrong())
    };
    let integer = |text: &str| text.parse::<i32>().map_err(|_| t.wrong());
    Ok(match kind {
        Type::Text => Value::Text(normalized(content)),
        Type::Upper => Value::Text(uppercase(content)),
        Type::Free => Value::Text(content.to_string()),
        Type::TextList => Value::Texts(list(&normalized(content)).map(str::to_string).collect()),
        Type::UpperList => Value::Texts(list(&uppercase(content)).map(str::to_string).collect()),
        Type::FreeList => Value::Texts(list(content).map(str::to_string).collect()),
        Type::Integer => Value::Integer(integer(content)?),
        Type::Integers(',') => Value::Integers(split(content, |c| c == ',').map(integer).collect::<Outcome<_>>()?),
        Type::Integers(_) => Value::Integers(words(content).map(integer).collect::<Outcome<_>>()?),
        Type::Character => Value::Text(uppercase(content).chars().next().ok_or_else(empty)?.to_string()),
        Type::Flag => Value::Flag(match content.to_lowercase().as_str() { "yes" | "true" => true, "no" | "false" => false, _ => return Err(t.wrong()) }),
        Type::Date => Value::Date(context.date(t)?),
        Type::TimeSystem => Value::Choice(read_time_system(&uppercase(content))?),
        Type::Number(name) => Value::Number(read_value(t, unit(), name)?),
        Type::Numbers(name) => Value::Numbers(words(content).map(|w| read_value(&Token { content: w, ..*t }, unit(), name)).collect::<Outcome<_>>()?),
        Type::Vector(name) => {
            let scale = read_scale(t, unit(), name)?;
            let numbers: Vec<f64> = words(content).map(|w| Ok(read_number(t, w)? * scale)).collect::<Outcome<_>>()?;
            if numbers.len() != 3 { return Err(t.wrong()); }
            Value::Numbers(numbers)
        }
        Type::Quaternion => {
            let numbers: Vec<f64> = words(content).map(|w| read_number(t, w)).collect::<Outcome<_>>()?;
            let [q1, q2, q3, q0] = numbers[..] else { return Err(t.wrong()) };
            let q = Rotation::normalized(q0, q1, q2, q3);
            Value::Numbers(vec![q.q1, q.q2, q.q3, q.q0])
        }
        Type::Frame(allowed) => Value::Frame(FrameName::read(frame_text(content), allowed)),
        Type::Center => Value::Center(Center::new(&uppercase(content))),
        Type::Centers => Value::Centers(list(&uppercase(content)).map(Center::new).collect()),
        Type::RotationOrder => {
            const ORDERS: [&str; 12] = ["XYZ", "XZY", "YXZ", "YZX", "ZXY", "ZYX", "XYX", "XZX", "YXY", "YZY", "ZXZ", "ZYZ"];
            let name = uppercase(content).replace('1', "X").replace('2', "Y").replace('3', "Z");
            Value::Choice(ORDERS.into_iter().find(|o| *o == name).ok_or_else(|| Error::new(Orekit::CcsdsInvalidRotationSequence, [uppercase(content).into(), t.line.into(), Part::File]))?)
        }
        Type::Units => {
            let text = normalized(content);
            if text.is_empty() { return Err(empty()); }
            let inside = text.strip_prefix('[').and_then(|t| t.strip_suffix(']')).ok_or_else(|| t.wrong())?.trim_matches(|c| c <= ' ').to_string();
            for unit in list(&inside) { read_unit(unit, context.reads.odd).map_err(|e| if e.is_orekit() { t.wrong() } else { e })?; }
            Value::Texts(list(&inside).map(str::to_string).collect())
        }
        Type::Choice(names) => Value::Choice(one(content, names)?),
        Type::Choices(names) => Value::Choices(list(content).map(|w| one(w, names)).collect::<Outcome<_>>()?),
        Type::Maneuverable => Value::Choice(["YES", "NO", "N/A"].into_iter().find(|n| n.eq_ignore_ascii_case(content)).ok_or_else(elsewhere)?),
        Type::Method { raw } => {
            const METHODS: [&str; 14] = ["AKELLAALFRIEND_2000", "ALFANO_2005", "ALFANO_MAX_PROBABILITY", "ALFANO_PARAL_2007", "ALFANO_TUBES_2007", "ALFANO_VOXELS_2006",
                "ALFRIEND_1999", "CHAN_1997", "CHAN_2003", "FOSTER_1992", "MCKINLEY_2006", "PATERA_2001", "PATERA_2003", "PATERA_2005"];
            let name = if raw { content.to_string() } else { normalized(content) };
            let known = METHODS.into_iter().find(|m| *m == name.replace('-', "_"));
            Value::Method(name, known)
        }
        Type::Gravity { raw } => Value::Text(gravity(&if raw { content.to_string() } else { normalized(content) }).ok_or_else(|| t.wrong())??),
        Type::OrbitMethod => Value::Text(orbit_method(content)),
        Type::Named(names) => Value::Choice(names.iter().find(|n| n.0 == content).ok_or_else(|| Error::new(Orekit::CcsdsUnknownAttitudeType, [content.into()]))?.1),
        Type::Test(test) => Value::Flag(test(&uppercase(content)).ok_or_else(empty)?),
        Type::Same(_) => return Err(t.wrong()),
    })
}

#[cold]
fn empty() -> Error { Error::unchecked("empty value") }

/// A method and its tool, as Orekit writes them; any other text stays as it is.
fn orbit_method(text: &str) -> String {
    let mut parts: Vec<&str> = text.split(':').collect();
    let last = parts.len() - 1;
    for (i, p) in parts.iter_mut().enumerate() {
        if i > 0 { *p = p.trim_start_matches([' ', '\t']); }
        if i < last { *p = p.trim_end_matches([' ', '\t']); }
    }
    match without_end(parts).collect::<Vec<_>>()[..] { [method, tool] => format!("{method}: {tool}"), _ => text.to_string() }
}

/// Name, degree and order of a gravity field, as Orekit writes them; None if the text is no such field.
fn gravity(text: &str) -> Option<Outcome<String>> {
    const BLANK: [char; 2] = [' ', '\t'];
    let (name, rest) = text.split_once(':')?;
    let (degree, order) = rest.split_once('D')?;
    let number = |t: &str| (!t.is_empty() && t.bytes().all(|c| c.is_ascii_digit())).then(|| t.parse::<i32>().map_err(|_| elsewhere()));
    let (name, degree) = (name.trim_matches(BLANK), number(degree.trim_start_matches(BLANK))?);
    let order = number(order.trim_end_matches(BLANK).strip_suffix('O')?.trim_start_matches(BLANK))?;
    let fits = !name.is_empty() && name.bytes().all(|c| c.is_ascii_alphanumeric() || c == b'-' || c == b'_');
    fits.then(|| Ok(format!("{name}: {}D {}O", degree?, order?)))
}

/// Parts as in Java: empty ones at the end do not count.
fn split(text: &str, at: impl Fn(char) -> bool) -> impl Iterator<Item = &str> {
    without_end(text.split(at).collect())
}

const SPACE: [char; 6] = [' ', '\t', '\n', '\u{b}', '\u{c}', '\r'];

fn list(text: &str) -> impl Iterator<Item = &str> {
    // the blanks around commas go with them, those at both ends of the text stay
    let mut parts: Vec<&str> = text.split(',').collect();
    let last = parts.len() - 1;
    for (i, p) in parts.iter_mut().enumerate() {
        if i > 0 { *p = p.trim_start_matches(SPACE); }
        if i < last { *p = p.trim_end_matches(SPACE); }
    }
    without_end(parts)
}

/// Words separated by blanks; a blank at the start makes an empty first one, as in Java.
fn words(text: &str) -> impl Iterator<Item = &str> {
    let mut words: Vec<&str> = text.split(SPACE).enumerate().filter(|(i, w)| *i == 0 || !w.is_empty()).map(|(_, w)| w).collect();
    if words == [""] && !text.is_empty() { words.clear(); }
    words.into_iter()
}

fn without_end(mut parts: Vec<&str>) -> impl Iterator<Item = &str> {
    if parts.len() > 1 { while parts.last() == Some(&"") { parts.pop(); } }
    parts.into_iter()
}

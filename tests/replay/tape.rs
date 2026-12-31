//! Reads a tape and asks everything on it again. A tape is made by `Tape.java` while a comparison with Java runs, see `docs/PURE-RUST.md`.
use crate::{own, table};
use std::collections::{BTreeMap, HashMap};
use std::path::{Path, PathBuf};

/// Whole numbers as on the tape: seven bits a byte, the lowest first.
pub struct Bytes<'a>(pub &'a [u8]);
impl<'a> Bytes<'a> {
    fn byte(&mut self) -> u8 { let b = self.0[0]; self.0 = &self.0[1..]; b }
    fn take(&mut self, n: usize) -> &'a [u8] { let (a, b) = self.0.split_at(n); self.0 = b; a }
    pub fn number(&mut self) -> usize {
        let (mut n, mut shift) = (0, 0);
        loop { let b = self.byte(); n |= ((b & 127) as u64) << shift; shift += 7; if b < 128 { return n as usize; } }
    }
    fn signed(&mut self) -> i64 { let n = self.number() as u64; (n >> 1) as i64 ^ -((n & 1) as i64) }
    fn word(&mut self) -> u64 { u64::from_le_bytes(self.take(8).try_into().unwrap()) }
    fn text(&mut self) -> &'a str { let n = self.number(); std::str::from_utf8(self.take(n)).unwrap() }
}

/// Where the tapes are.
pub fn folder() -> PathBuf { PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/tapes") }

/// A file of new bytes and copies of earlier ones, inside of gzip.
fn unpacked(folder: &Path, path: &str) -> Vec<u8> {
    let file = std::fs::read(folder.join(path)).unwrap_or_else(|e| panic!("{path}: {e}"));
    let packed = orekit_rs::inflate::gunzip(&file).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut from = Bytes(&packed);
    let size = from.number();
    let mut out: Vec<u8> = Vec::with_capacity(size);
    loop {
        let n = from.number();
        out.extend_from_slice(from.take(n));
        if out.len() >= size { return out; }
        let (n, back) = (from.number(), from.number());
        for _ in 0..n { out.push(out[out.len() - back]); }
    }
}

/// What a function takes or gives.
#[derive(Clone, Copy, Debug)]
pub enum Value { None, Whole(i64), Number(f64), Address(*mut u8) }

/// The arguments of a call, taken one after the other.
pub struct Arguments(pub std::vec::IntoIter<Value>);
impl Arguments {
    /// # Safety
    /// The function must be the one that the tape names, so that addresses lead to what it expects.
    pub unsafe fn next<T: Given>(&mut self) -> T { unsafe { T::given(self.0.next().expect("another argument")) } }
}

/// What functions take.
pub trait Given { unsafe fn given(v: Value) -> Self; }
macro_rules! whole { ($($t:ty)*) => { $(
    impl Given for $t { unsafe fn given(v: Value) -> Self { let Value::Whole(n) = v else { panic!("{v:?}") }; n as $t } }
    impl From<Back<$t>> for Value { fn from(n: Back<$t>) -> Value { Value::Whole(n.0 as i64) } }
)* } }
whole!(i32 i64 u32 usize u8);
impl Given for bool { unsafe fn given(v: Value) -> Self { unsafe { i32::given(v) != 0 } } }
impl Given for f64 { unsafe fn given(v: Value) -> Self { let Value::Number(x) = v else { panic!("{v:?}") }; x } }
impl<T> Given for *mut T { unsafe fn given(v: Value) -> Self { let Value::Address(p) = v else { panic!("{v:?}") }; p.cast() } }
impl<T> Given for *const T { unsafe fn given(v: Value) -> Self { let Value::Address(p) = v else { panic!("{v:?}") }; p.cast() } }
impl<T> Given for &T { unsafe fn given(v: Value) -> Self { unsafe { &*<*const T>::given(v) } } }
impl<T> Given for &mut T { unsafe fn given(v: Value) -> Self { unsafe { &mut *<*mut T>::given(v) } } }
impl<T> Given for Option<&T> { unsafe fn given(v: Value) -> Self { unsafe { <*const T>::given(v).as_ref() } } }
impl<T> Given for Option<&mut T> { unsafe fn given(v: Value) -> Self { unsafe { <*mut T>::given(v).as_mut() } } }

/// What functions give back.
pub struct Back<T>(pub T);
impl From<Back<()>> for Value { fn from(_: Back<()>) -> Value { Value::None } }
impl From<Back<bool>> for Value { fn from(b: Back<bool>) -> Value { Value::Whole(b.0 as i64) } }
impl From<Back<f64>> for Value { fn from(x: Back<f64>) -> Value { Value::Number(x.0) } }
impl<T> From<Back<*mut T>> for Value { fn from(p: Back<*mut T>) -> Value { Value::Address(p.0.cast()) } }
impl<T> From<Back<*const T>> for Value { fn from(p: Back<*const T>) -> Value { Value::Address(p.0.cast_mut().cast()) } }

/// Memory of the caller.
struct Region { words: Vec<u128>, size: usize }
impl Region {
    fn at(&self) -> *mut u8 { self.words.as_ptr().cast_mut().cast() }
}

#[derive(Clone, Copy)]
enum Place { Same(*mut u8), New(usize) }

struct Piece<'a> { at: usize, bytes: std::borrow::Cow<'a, [u8]> }

struct Player<'a> {
    folder: &'a Path,
    tape: Bytes<'a>,
    /// Functions of the user.
    functions: Vec<own::Function>,
    /// The results that the comparison with Java does not look at: a function, a slash and the place, see `Tape.java`; all of it, or some bytes of rows with a width.
    unchecked: HashMap<&'a str, Option<(usize, Vec<usize>)>>,
    regions: Vec<Option<Region>>,
    /// The regions by their addresses.
    places: BTreeMap<usize, usize>,
    /// What Rust has given: the addresses of this run.
    handles: Vec<*mut u8>,
    /// Which functions have given them, with their first number of 32 bits.
    givers: Vec<String>,
    giver: String,
    long: HashMap<&'a str, std::rc::Rc<Vec<u8>>>,
    names: Vec<&'a str>,
    counts: Vec<usize>,
    wrong: Vec<String>,
    differences: usize,
}

fn same(a: u64, b: u64) -> bool { a == b || f64::from_bits(a).is_nan() && f64::from_bits(b).is_nan() }

impl<'a> Player<'a> {
    /// Notes the number of an address that Rust gives.
    fn give(&mut self, number: usize, address: *mut u8) {
        if self.handles.len() <= number { self.handles.resize(number + 1, std::ptr::null_mut()); self.givers.resize(number + 1, String::new()); }
        self.handles[number] = address;
        self.givers[number] = self.giver.clone();
    }

    fn reference(&mut self, tag: u8) -> Place {
        match tag {
            2 => Place::Same(std::ptr::null_mut()),
            3 => { let (id, at) = (self.tape.number(), self.tape.number()); Place::Same(self.regions[id].as_ref().expect("memory that is still there").at().wrapping_add(at)) }
            4 => { let id = self.tape.number(); Place::Same(self.handles[id]) }
            6 => Place::New(self.tape.number()),
            9 => { let id = self.tape.number(); Place::Same(self.functions[id].address()) }
            _ => panic!("an address of kind {tag}"),
        }
    }

    /// The pieces of a change and the addresses in it.
    fn change(&mut self) -> (Vec<Piece<'a>>, Vec<(usize, Place)>) {
        let mut at = 0;
        let pieces = (0..self.tape.number()).map(|_| {
            at += 8 * self.tape.number();
            let n = self.tape.number();
            let bytes = if self.tape.byte() == 0 { self.tape.take(n).into() } else {
                let name = self.tape.text();
                let long = self.long.entry(name).or_insert_with(|| unpacked(self.folder, &format!("pieces/{name}.gz")).into());
                assert_eq!(long.len(), n);
                long.to_vec().into()
            };
            Piece { at, bytes }
        }).collect();
        let addresses = (0..self.tape.number()).map(|_| { let at = 8 * self.tape.number(); let tag = self.tape.byte(); (at, self.reference(tag)) }).collect();
        (pieces, addresses)
    }

    fn differs(&mut self, what: String) {
        self.differences += 1;
        if self.wrong.len() < if std::env::var_os("TAPES").is_some() { 100000 } else { 20 } { self.wrong.push(what); }
    }

    /// Compares memory at `at` with what was there before the call and the change that Java has seen; `at` then has what Java has seen.
    fn compare(&mut self, at: *mut u8, mut want: Vec<u8>, place: &str, what: &dyn Fn() -> String) {
        let (pieces, addresses) = self.change();
        for p in pieces { want[p.at..p.at + p.bytes.len()].copy_from_slice(&p.bytes); }
        let got = unsafe { std::slice::from_raw_parts(at, want.len()) }.to_vec();
        let word = |b: &[u8], at: usize| u64::from_le_bytes(b[at..at + 8].try_into().unwrap());
        for (at, place) in addresses {
            let there = word(&got, at) as *mut u8;
            match place { Place::New(number) => self.give(number, there), Place::Same(p) => if p != there { self.differs(format!("{}, address at byte {at}", what())); } }
            want[at..at + 8].copy_from_slice(&got[at..at + 8]);
        }
        match self.unchecked.get(place) {
            Some(None) => want.copy_from_slice(&got),
            Some(Some((width, bytes))) => for row in (0..want.len() / width).map(|r| r * width) { for b in bytes { want[row + b] = got[row + b]; } },
            None => {}
        }
        if want == got { return; }
        for i in (0..want.len()).step_by(8) {
            let end = (i + 8).min(want.len());
            if want[i..end] == got[i..end] || end == i + 8 && same(word(&want, i), word(&got, i)) { continue; }
            let shown = |b: &[u8]| if end == i + 8 { let w = word(b, i); format!("{w:#018x} ({:?})", f64::from_bits(w)) } else { format!("{:?}", &b[i..end]) };
            self.differs(format!("{}, byte {i}: Orekit {}, here {}", what(), shown(&want), shown(&got)));
        }
        unsafe { std::ptr::copy_nonoverlapping(want.as_ptr(), at, want.len()); }
    }

    fn call(&mut self) {
        let f = self.tape.number();
        if f == self.names.len() { let name = self.tape.text(); self.names.push(name); self.counts.push(0); }
        let name = self.names[f];
        self.counts[f] += 1;
        let k = self.counts[f];
        let mut arguments = Vec::new();
        let mut short = None;
        for _ in 0..self.tape.number() {
            arguments.push(match self.tape.byte() {
                0 => { let n = self.tape.signed(); short.get_or_insert(n); Value::Whole(n) }
                10 => Value::Whole(self.tape.signed()),
                1 => Value::Number(f64::from_bits(self.tape.word())),
                // a list without items
                7 => Value::Address(std::ptr::without_provenance_mut(16)),
                tag => { let Place::Same(p) = self.reference(tag) else { panic!() }; Value::Address(p) }
            });
        }
        self.giver = short.map_or(name.to_string(), |n| format!("{name}({n})"));
        let mut reached = self.reached(&arguments);
        // the place of memory is the last argument that leads to it
        let place = |at: *mut u8, size: usize| arguments.iter().rposition(|a| matches!(a, Value::Address(p) if (at.addr()..=at.addr() + size).contains(&p.addr()))).map_or("deep".to_string(), |k| k.to_string());
        let places: HashMap<usize, String> = reached.keys().map(|id| { let r = self.regions[*id].as_ref().unwrap(); (*id, place(r.at(), r.size)) }).collect();
        let result_checked = !self.unchecked.contains_key(format!("{name}/result").as_str());
        let got = unsafe { table::call(name, &mut Arguments(arguments.clone().into_iter())) };
        let what = |more: &str| format!("{name}, call {k}{more}");
        match self.tape.byte() {
            8 => {}
            0 => { let want = self.tape.signed(); if result_checked && !matches!(got, Value::Whole(n) if n == want) { self.differs(format!("{}: Orekit {want}, here {got:?}", what(", result"))); } }
            1 => { let want = self.tape.word(); if result_checked && !matches!(got, Value::Number(x) if same(x.to_bits(), want)) { self.differs(format!("{}: Orekit {}, here {got:?}", what(", result"), f64::from_bits(want))); } }
            tag => {
                let Value::Address(p) = got else { panic!("{name}: {got:?}") };
                match self.reference(tag) {
                    Place::New(number) => { if p.is_null() { panic!("{}: nothing, but something with Orekit", what("")); } self.give(number, p) }
                    Place::Same(want) => if p != want { self.differs(what(", address")); },
                }
            }
        }
        for _ in 0..self.tape.number() {
            let id = self.tape.number();
            let at = self.regions[id].as_ref().unwrap().at();
            let want = reached.remove(&id).unwrap_or_else(|| panic!("{name}: memory {id} was not reached"));
            let place = &places[&id];
            self.compare(at, want, &format!("{name}/{place}"), &|| what(&format!(", memory {id} at argument {place}")));
        }
        // what stays as it was with Java stays here too
        for (id, want) in reached {
            let r = self.regions[id].as_ref().unwrap();
            if unsafe { std::slice::from_raw_parts(r.at(), r.size) } != want { self.differs(what(&format!(", memory {id} changed"))); }
        }
    }

    /// The memory that can be reached from the arguments, with its content.
    fn reached(&self, arguments: &[Value]) -> HashMap<usize, Vec<u8>> {
        let find = |a: usize| self.places.range(..=a).next_back().filter(|(at, id)| a <= *at + self.regions[**id].as_ref().unwrap().size).map(|(_, id)| *id);
        let mut open: Vec<usize> = arguments.iter().filter_map(|v| if let Value::Address(p) = v { find(p.addr()) } else { None }).collect();
        let mut all: HashMap<usize, Vec<u8>> = HashMap::new();
        while let Some(id) = open.pop() {
            if all.contains_key(&id) { continue; }
            let r = self.regions[id].as_ref().unwrap();
            let content = unsafe { std::slice::from_raw_parts(r.at(), r.size) }.to_vec();
            open.extend(content.as_chunks::<8>().0.iter().map(|w| u64::from_le_bytes(*w) as usize).filter(|w| *w > 1 << 32).filter_map(find));
            all.insert(id, content);
        }
        all
    }

    fn play(&mut self) {
        loop {
            match self.tape.byte() {
                0 => return,
                1 => {
                    let size = self.tape.number();
                    // one word more, so that no two regions touch
                    let region = Region { words: vec![0; size.div_ceil(16) + 1], size };
                    self.places.insert(region.at().addr(), self.regions.len());
                    self.regions.push(Some(region));
                }
                2 => {
                    let id = self.tape.number();
                    let (pieces, addresses) = self.change();
                    let at = self.regions[id].as_ref().expect("memory that is still there").at();
                    for p in pieces { unsafe { std::ptr::copy_nonoverlapping(p.bytes.as_ptr(), at.add(p.at), p.bytes.len()); } }
                    for (i, place) in addresses { let Place::Same(p) = place else { panic!() }; unsafe { at.add(i).cast::<u64>().write(p.expose_provenance() as u64); } }
                }
                3 => { let id = self.tape.number(); let gone = self.regions[id].take().expect("memory that is still there"); self.places.remove(&gone.at().addr()); }
                4 => self.call(),
                6 => for _ in 0..self.tape.number() {
                    let id = self.tape.number();
                    let n = self.tape.number();
                    let question = self.tape.take(n).to_vec();
                    let n = self.tape.number();
                    let answer = self.tape.take(n).to_vec();
                    let result = self.tape.signed() as i32;
                    self.functions[id].learn(question, answer, result);
                },
                7 => { let whole = self.tape.number(); let sizes = (0..self.tape.number()).map(|_| self.tape.number()).collect(); self.functions.push(own::Function::new(whole, sizes)); }
                5 => {
                    let tag = self.tape.byte();
                    let Place::Same(at) = self.reference(tag) else { panic!() };
                    let giver = self.handles.iter().rposition(|h| *h == at).map_or("", |k| &self.givers[k]).to_string();
                    let size = self.tape.number();
                    self.compare(at, vec![0; size], &format!("{giver}/view"), &|| format!("memory from {giver}, {size} bytes"));
                }
                other => panic!("a mark {other} on the tape"),
            }
        }
    }
}

/// Plays a tape. Fails if one bit differs from what Java has seen.
pub fn play(folder: &Path, name: &str) {
    let tape = unpacked(folder, &format!("{name}.tape.gz"));
    let list = std::fs::read_to_string(folder.join("unchecked.txt")).unwrap_or_default();
    let unchecked = list.lines().filter_map(|l| {
        let (place, bytes) = l.strip_prefix(name)?.strip_prefix(' ')?.split_once('@').map_or_else(|| (l[name.len() + 1..].trim(), None), |(place, bytes)| (place, Some(bytes)));
        let bytes = bytes.map(|b| { let (width, bytes) = b.split_once(':').unwrap(); (width.parse().unwrap(), bytes.split(',').map(|n| n.trim().parse().unwrap()).collect()) });
        Some((place, bytes))
    }).collect();
    let mut player = Player { folder, tape: Bytes(&tape), functions: vec![], unchecked, regions: vec![], places: BTreeMap::new(), handles: vec![], givers: vec![], giver: String::new(), long: HashMap::new(), names: vec![], counts: vec![], wrong: vec![], differences: 0 };
    player.play();
    for f in &player.functions { if let Some(why) = f.surprise() { player.differences += 1; player.wrong.push(why); } }
    assert!(player.differences == 0, "{name}: {} differences\n{}", player.differences, player.wrong.join("\n"));
}

/// A function of the user, see `crate::own`.
impl Given for extern "C" fn(&[f64; 6], &mut orekit_rs::math::Vector3) -> i32 {
    unsafe fn given(v: Value) -> Self { let Value::Address(p) = v else { panic!("{v:?}") }; unsafe { std::mem::transmute::<*mut u8, Self>(p) } }
}

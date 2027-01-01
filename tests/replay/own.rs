//! Functions that the user of the library gives. With Java they were its functions; here they give the answers that these have given to the same questions.
use std::collections::HashMap;
use std::sync::Mutex;

/// How many there may be at once.
const ROOM: usize = 1024;

struct Known { sizes: Vec<usize>, answers: HashMap<Vec<u8>, (Vec<u8>, i32)>, surprise: Option<String> }

static ALL: [Mutex<Option<Known>>; ROOM] = [const { Mutex::new(None) }; ROOM];

/// All that are not numbers are the same.
fn plain(mut question: Vec<u8>) -> Vec<u8> {
    for w in question.as_chunks_mut::<8>().0 { if f64::from_le_bytes(*w).is_nan() { *w = f64::NAN.to_le_bytes(); } }
    question
}

/// Answers with what is known, or says that it failed. Arguments: whole numbers as bytes, then addresses, of which the last gets the answer.
unsafe fn answer(k: usize, mut question: Vec<u8>, at: &[*const u8], out: *mut u8) -> i32 {
    let mut guard = ALL[k].lock().unwrap();
    let known = guard.as_mut().expect("a function that is still there");
    for (p, n) in at.iter().zip(&known.sizes) { if *n > 0 { question.extend_from_slice(unsafe { std::slice::from_raw_parts(*p, *n) }); } }
    let question = plain(question);
    match known.answers.get(&question) {
        Some((answer, result)) => { unsafe { std::ptr::copy_nonoverlapping(answer.as_ptr(), out, answer.len()); } *result }
        None => {
            known.surprise.get_or_insert_with(|| format!("a function of the user was asked what it was not asked with Java: {:?}", question.as_chunks().0.iter().map(|w| f64::from_le_bytes(*w)).collect::<Vec<_>>()));
            let n = known.sizes[known.sizes.len() - 1] / 8;
            for i in 0..n { unsafe { out.cast::<f64>().add(i).write_unaligned(f64::NAN); } }
            1
        }
    }
}

extern "C" fn two<const B: usize, const J: usize>(a: *const u8, out: *mut u8) -> i32 { unsafe { answer(64 * B + J, vec![], &[a], out) } }
extern "C" fn three<const B: usize, const J: usize>(a: *const u8, b: *const u8, out: *mut u8) -> i32 { unsafe { answer(64 * B + J, vec![], &[a, b], out) } }
extern "C" fn numbered<const B: usize, const J: usize>(n: i64, a: *const u8, b: *const u8, out: *mut u8) { unsafe { answer(64 * B + J, n.to_le_bytes().to_vec(), &[a, b], out); } }

macro_rules! row { ($t:ty, $f:ident, $($k:literal)*) => { [$($f::<B, $k> as $t),*] } }
macro_rules! rows { ($name:ident, $t:ty, $f:ident) => {
    struct $name<const B: usize>;
    impl<const B: usize> $name<B> {
        const ROW: [$t; 64] = row!($t, $f, 0 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31
            32 33 34 35 36 37 38 39 40 41 42 43 44 45 46 47 48 49 50 51 52 53 54 55 56 57 58 59 60 61 62 63);
    }
} }
type Two = extern "C" fn(*const u8, *mut u8) -> i32;
type Three = extern "C" fn(*const u8, *const u8, *mut u8) -> i32;
type Numbered = extern "C" fn(i64, *const u8, *const u8, *mut u8);
rows!(Twos, Two, two);
rows!(Threes, Three, three);
rows!(Numbereds, Numbered, numbered);

/// One of them, which gives its place back when it goes.
pub struct Function { k: usize, whole: usize, count: usize }

impl Function {
    pub fn new(whole: usize, sizes: Vec<usize>) -> Self {
        let count = sizes.len();
        let mut known = Some(Known { sizes, answers: HashMap::new(), surprise: None });
        let k = (0..ROOM).find(|k| { let mut place = ALL[*k].lock().unwrap(); let free = place.is_none(); if free { *place = known.take(); } free }).expect("room for a function");
        Self { k, whole, count }
    }

    pub fn learn(&self, question: Vec<u8>, answer: Vec<u8>, result: i32) { ALL[self.k].lock().unwrap().as_mut().unwrap().answers.insert(plain(question), (answer, result)); }

    pub fn surprise(&self) -> Option<String> { ALL[self.k].lock().unwrap().as_ref().unwrap().surprise.clone() }

    pub fn address(&self) -> *mut u8 {
        macro_rules! of { ($t:ident) => { match self.k / 64 {
            0 => $t::<0>::ROW, 1 => $t::<1>::ROW, 2 => $t::<2>::ROW, 3 => $t::<3>::ROW, 4 => $t::<4>::ROW, 5 => $t::<5>::ROW, 6 => $t::<6>::ROW, 7 => $t::<7>::ROW,
            8 => $t::<8>::ROW, 9 => $t::<9>::ROW, 10 => $t::<10>::ROW, 11 => $t::<11>::ROW, 12 => $t::<12>::ROW, 13 => $t::<13>::ROW, 14 => $t::<14>::ROW, _ => $t::<15>::ROW,
        }[self.k % 64] as *mut u8 } }
        match (self.whole, self.count) { (0, 2) => of!(Twos), (0, 3) => of!(Threes), (1, 3) => of!(Numbereds), other => panic!("a function with {other:?} arguments") }
    }
}

impl Drop for Function { fn drop(&mut self) { *ALL[self.k].lock().unwrap() = None; } }

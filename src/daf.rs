//! Binary files of NAIF's SPICE in the Double Precision Array File format (DAF), such as SPK and binary PCK: their arrays of numbers, not the meaning of them.
//! Files that Orekit reads although their first record does not fit are refused, or read like Orekit with [`Daf::read_with`]: those without a summary, and those with numbers that Orekit takes
//! for others because they are too large for its addresses. Refused either way are files whose summary records go round in a circle, which Orekit reads without end, and those whose
//! arrays have the same values so often that they need far more room than the file.

use crate::errors::{Error, Orekit, Part};
use crate::reading::Reading;

type Outcome<T> = Result<T, Error>;

const RECORD: usize = 1024;
/// Numbers in a record, and characters of a comment record that count.
const NUMBERS: usize = RECORD / 8;
const COMMENT: usize = 1000;
/// Bytes that values in arrays may take beyond the length of the file.
const MOST: usize = 100_000_000;
const END_OF_COMMENT: u8 = 4;
/// Shows whether a file was changed by a transfer as text; from this byte of the first record.
const TRANSFER_CHECK: &[u8; 28] = b"FTPSTR:\r:\n:\r\n:\r\0:\x81:\x10\xce:ENDFTP";
const CHECK_AT: usize = 699;

#[derive(Clone, Debug, PartialEq)]
pub struct Daf {
    /// `DAF/` and up to four letters, such as `DAF/SPK`.
    pub kind: String,
    pub description: String,
    pub comments: String,
    pub first_summary_record: i32,
    pub last_summary_record: i32,
    pub first_free_address: i32,
    /// How many `doubles` and `integers` each array has.
    pub doubles: i32,
    pub integers: i32,
    pub arrays: Vec<Array>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Array {
    pub name: String,
    pub doubles: Vec<f64>,
    /// The last two are the addresses of the first and last value in the file, counted from 1 in units of 8 bytes. New ones are written.
    pub integers: Vec<i32>,
    pub values: Vec<f64>,
}

/// The order of bytes in numbers.
#[derive(Clone, Copy)]
pub struct Order { pub big_endian: bool }

impl Order {
    fn double(self, b: &[u8]) -> f64 { let b = b.try_into().unwrap(); if self.big_endian { f64::from_be_bytes(b) } else { f64::from_le_bytes(b) } }
    fn doubles(self, bytes: &[u8]) -> Vec<f64> { bytes.chunks_exact(8).map(|b| self.double(b)).collect() }
    fn integer(self, b: &[u8]) -> i32 { let b = b.try_into().unwrap(); if self.big_endian { i32::from_be_bytes(b) } else { i32::from_le_bytes(b) } }
    fn put_double(self, out: &mut Vec<u8>, x: f64) { out.extend(if self.big_endian { x.to_be_bytes() } else { x.to_le_bytes() }); }
    fn put_integer(self, out: &mut Vec<u8>, x: i32) { out.extend(if self.big_endian { x.to_be_bytes() } else { x.to_le_bytes() }); }
}

fn ascii(bytes: &[u8]) -> String {
    let text: String = bytes.iter().map(|&b| if b < 128 { b as char } else { char::REPLACEMENT_CHARACTER }).collect();
    text.trim_matches(|c| c <= ' ').to_string()
}

/// A record by its number, which begins with 1, or the error if the file ends within it. As in Orekit, numbers of records are taken modulo 2^22, which only a damaged file needs.
fn record(file: &[u8], number: i32, incomplete: Orekit) -> Outcome<&[u8]> {
    let start = number.wrapping_sub(1).wrapping_mul(RECORD as i32);
    if i64::from(start.wrapping_add(RECORD as i32)) > file.len() as i64 { return Err(incomplete.into()); }
    usize::try_from(start).ok().and_then(|start| file.get(start..)?.get(..RECORD)).ok_or_else(|| Error::unchecked(format!("record {number} is missing or not complete")))
}

fn is_kind(text: &str) -> bool { text.strip_prefix("DAF/").is_some_and(|t| t.chars().count() <= 4 && !t.contains(['\n', '\r', '\u{85}', '\u{2028}', '\u{2029}'])) }

/// The numbers of 8 bytes from an address to another, which count modulo 2^29.
fn values(file: &[u8], first: i32, last: i32) -> Option<&[u8]> {
    let start = first.wrapping_sub(1).wrapping_mul(8);
    file.get(usize::try_from(start).ok()?..)?.get(..usize::try_from(last.wrapping_mul(8).wrapping_sub(start)).ok()?)
}

impl Daf {
    /// Numbers of 8 bytes in a summary.
    fn summary(&self) -> i32 { self.doubles.wrapping_add(self.integers.wrapping_add(1) / 2) }

    pub fn read(file: &[u8]) -> Outcome<Self> { Self::read_with(file, &mut Reading::strict()) }

    /// Reads a file strictly or like Orekit, see [`crate::reading`]. Its problems have no lines.
    pub fn read_with(file: &[u8], how: &mut Reading) -> Outcome<Self> {
        let head = file.get(..RECORD).ok_or_else(|| Error::unchecked("record 1 is missing or not complete"))?;
        let named = ascii(&head[88..96]).to_ascii_uppercase();
        let order = Order { big_endian: named != "LTL-IEEE" };
        let kind = ascii(&head[..8]);
        if !is_kind(&kind) { return Err(Error::new(Orekit::InvalidDafFiletypeString, [kind.into()])); }
        if head[CHECK_AT..CHECK_AT + TRANSFER_CHECK.len()] != *TRANSFER_CHECK { return Err(Error::new(Orekit::InvalidDafFtpstr, [Part::File])); }
        let [doubles, integers, first_summary_record, last_summary_record, first_free_address] = [8, 12, 76, 80, 84].map(|at| order.integer(&head[at..at + 4]));
        let mut daf = Self {
            kind, description: ascii(&head[16..76]), comments: String::new(), first_summary_record, last_summary_record, first_free_address, doubles, integers, arrays: Vec::new(),
        };
        let mut lose = |fits: bool, what: &'static str| if fits { Ok(()) } else { how.lost(0, what) };
        let sizes = 0..=2 * NUMBERS as i32;
        lose(sizes.contains(&doubles) && sizes.contains(&integers) && integers >= 2, "wrong size of the summaries")?;
        lose(first_summary_record > 1, "wrong place of the first summary")?;
        for number in 2..first_summary_record.max(2) as usize { daf.read_comment(file.get((number - 1) * RECORD..).filter(|r| !r.is_empty()).ok_or(Orekit::IncompleteDafCommentRecord)?); }
        let known = named == "LTL-IEEE" || named == "BIG-IEEE";
        // without a summary Orekit does not need the order, and takes the first numbers for big endian ones
        lose(known || first_summary_record != 0, "unknown order of bytes")?;
        if !known && first_summary_record != 0 { return Err(Error::new(Orekit::InvalidDafEndianness, [ascii(&head[88..96]).into()])); }
        let records = file.len() / RECORD;
        let place = |n: i32| (1..=records).contains(&(n as usize));
        let (mut next, mut left, mut room) = (first_summary_record, records, file.len() + MOST);
        while next != 0 {
            lose(place(next), "wrong place of a summary")?;
            left = left.checked_sub(1).ok_or_else(|| Error::refused("the summaries go round in a circle"))?;
            next = daf.read_arrays(file, next, order, &mut room, &mut lose)?;
        }
        Ok(daf)
    }

    /// As in Orekit, records after the end of the comments count too.
    fn read_comment(&mut self, record: &[u8]) {
        let text = record.iter().take(COMMENT).take_while(|b| **b != END_OF_COMMENT);
        self.comments.extend(text.map(|&b| match b { 0 => '\n', 128.. => char::from_u32(0xFF00 | b as u32).unwrap(), _ => b as char }));
    }

    /// Reads the arrays that a summary record lists. Gives the number of the next one, or 0.
    fn read_arrays(&mut self, file: &[u8], number: i32, order: Order, room: &mut usize, lose: &mut impl FnMut(bool, &'static str) -> Outcome<()>) -> Outcome<i32> {
        let (summaries, names) = (record(file, number, Orekit::IncompleteDafSummaryRecord)?, record(file, number.wrapping_add(1), Orekit::IncompleteDafNameRecord));
        let count = order.double(&summaries[16..24]) as i32;
        // as Orekit counts the bytes of all summaries
        if !(0..=RECORD as i32 - 24).contains(&count.wrapping_mul(self.summary()).wrapping_mul(8)) { return Err(Error::unchecked(format!("wrong number of summaries, {count}"))); }
        let names = names?;
        lose(count >= 0, "wrong number of summaries, less than none")?;
        let next = order.double(&summaries[..8]) as i32;
        if count <= 0 { return Ok(next); }
        let wrong = |_| Error::unchecked("wrong size of the summaries");
        let (doubles, integers, size) = (usize::try_from(self.doubles).map_err(wrong)?, usize::try_from(self.integers).map_err(wrong)?, self.summary() as usize * 8);
        if doubles > NUMBERS || !(2..=2 * NUMBERS).contains(&integers) || count as usize * size > RECORD - 24 { return Err(Error::unchecked("wrong size of the summaries")); }
        for (summary, name) in summaries[24..].chunks_exact(size).zip(names.chunks_exact(size)).take(count as usize) {
            let (doubles, rest) = summary.split_at(8 * doubles);
            let integers: Vec<i32> = rest.chunks_exact(4).take(integers).map(|b| order.integer(b)).collect();
            let [.., first, last] = integers[..] else { return Err(Error::unchecked("wrong size of the summaries")) };
            let values = values(file, first, last).ok_or_else(|| Error::unchecked(format!("wrong addresses {first} and {last}")))?;
            lose(first > 0 && last >= 0 && last as usize <= file.len() / 8, "addresses that are too large")?;
            *room = room.checked_sub(values.len()).ok_or_else(|| Error::refused("the arrays have the same values too often"))?;
            self.arrays.push(Array { name: ascii(name), doubles: order.doubles(doubles), integers, values: order.doubles(values) });
        }
        Ok(next)
    }

    /// The file, with all summary records but the last one full, each followed by the values of its arrays.
    pub fn write(&self, order: Order) -> Outcome<Vec<u8>> {
        let (needed, reserved) = (if self.comments.is_empty() { 0 } else { self.comments.chars().count() / COMMENT + 1 }, self.first_summary_record.saturating_sub(2).max(0) as usize);
        if needed > reserved { return Err(Error::new(Orekit::DafInsufficientCommentRecords, [needed.into(), reserved.into()])); }
        if self.arrays.is_empty() { return Err(Error::unchecked("there are no arrays")); }
        if !is_kind(&self.kind) { return Err(Error::new(Orekit::InvalidDafFiletypeString, [self.kind.as_str().into()])); }
        let long = self.description.encode_utf16().count();
        if long > 60 { return Err(Error::new(Orekit::DafTooLongFiledescriptionString, [long.into()])); }
        if !(0..=NUMBERS as i32).contains(&self.doubles) || !(2..=2 * NUMBERS as i32).contains(&self.integers) {
            return Err(Error::refused("wrong size of the summaries"));
        }
        let (nd, ni) = (self.doubles as usize, (self.integers - 2) as usize);
        if self.arrays.iter().any(|a| a.doubles.len() != nd || a.integers.len() < ni) {
            return Err(Error::refused("array does not match the summary size"));
        }
        let summaries = usize::try_from(self.summary()).ok().filter(|size| (1..=NUMBERS - 3).contains(size)).map(|size| (NUMBERS - 3) / size).ok_or_else(|| Error::refused("wrong size of the summaries"))?;
        let first = usize::try_from(self.first_summary_record).ok().filter(|n| *n > 1).ok_or_else(|| Error::refused("wrong place of the first summary"))?;
        let large = || Error::refused("file is too large");
        let batches: Vec<&[Array]> = self.arrays.chunks(summaries).collect();
        let mut places = vec![first];
        for batch in &batches {
            let add = 2usize.checked_add(batch.iter().map(|a| a.values.len()).sum::<usize>().div_ceil(NUMBERS)).ok_or_else(large)?;
            places.push(places.last().unwrap().checked_add(add).ok_or_else(large)?);
        }
        let last = batches.len() - 1;
        let free = places[last].checked_add(1).and_then(|r| r.checked_mul(NUMBERS)).and_then(|n| n.checked_add(batches[last].iter().map(|a| a.values.len()).sum::<usize>())).and_then(|n| n.checked_add(1))
            .filter(|&n| n <= i32::MAX as usize).ok_or_else(large)?;
        let bytes = RECORD.checked_mul(*places.last().unwrap()).ok_or_else(large)?;
        let mut out = Vec::new();
        out.try_reserve_exact(bytes).map_err(|_| large())?;
        self.write_head(&mut out, order, places[last], free);
        self.write_comments(&mut out);
        for (i, batch) in batches.iter().enumerate() {
            let next = if i == last { 0 } else { places[i + 1] };
            self.write_arrays(&mut out, order, batch, [next, if i == 0 { 0 } else { places[i - 1] }]);
        }
        Ok(out)
    }

    fn write_head(&self, out: &mut Vec<u8>, order: Order, last_summary: usize, free: usize) {
        padded(out, &self.kind, 8);
        for n in [self.doubles, self.integers] { order.put_integer(out, n); }
        padded(out, &self.description, 60);
        for n in [self.first_summary_record as usize, last_summary, free] { order.put_integer(out, n as i32); }
        padded(out, if order.big_endian { "BIG-IEEE" } else { "LTL-IEEE" }, 8);
        out.resize(CHECK_AT, 0);
        out.extend(TRANSFER_CHECK);
        out.resize(RECORD, 0);
    }

    fn write_comments(&self, out: &mut Vec<u8>) {
        let text: Vec<u8> = self.comments.chars().map(|c| match c { '\n' => 0, _ if c.is_ascii() => c as u8, _ => b'?' }).collect();
        let records = self.first_summary_record as usize - 2;
        for i in 0..records {
            let part = text.get(COMMENT * i..).unwrap_or(&[]);
            let start = out.len();
            out.extend(&part[..part.len().min(COMMENT)]);
            if part.len() < COMMENT { out.push(END_OF_COMMENT); }
            out.resize(start + COMMENT, b' ');
            out.resize(start + RECORD, 0);
        }
    }

    /// A record with summaries, one with names, and the values.
    fn write_arrays(&self, out: &mut Vec<u8>, order: Order, arrays: &[Array], neighbours: [usize; 2]) {
        let (start, size) = (out.len(), 8 * self.summary() as usize);
        for n in neighbours { order.put_double(out, n as f64); }
        order.put_double(out, arrays.len() as f64);
        let mut address = (start / RECORD + 2) * NUMBERS + 1;
        for (i, a) in arrays.iter().enumerate() {
            for &x in &a.doubles { order.put_double(out, x); }
            for &n in &a.integers[..self.integers as usize - 2] { order.put_integer(out, n); }
            for n in [address, address + a.values.len() - 1] { order.put_integer(out, n as i32); }
            address += a.values.len();
            out.resize(start + 24 + (i + 1) * size, 0);
        }
        out.resize(start + RECORD, 0);
        for a in arrays { padded(out, &a.name, size); }
        out.resize(start + RECORD + COMMENT.max(arrays.len() * size), b' ');
        out.resize(start + 2 * RECORD, 0);
        for &x in arrays.iter().flat_map(|a| &a.values) { order.put_double(out, x); }
        out.resize(out.len().next_multiple_of(RECORD), 0);
    }
}

/// Text with blanks after it up to a length, or cut to it.
fn padded(out: &mut Vec<u8>, text: &str, length: usize) {
    let end = out.len() + length;
    out.extend(text.chars().take(length).map(|c| if c.is_ascii() { c as u8 } else { b'?' }));
    out.resize(end, b' ');
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sample() -> Daf {
        let array = |i: usize| Array { name: format!("SEGMENT {i}"), doubles: vec![i as f64, -0.5], integers: vec![399, 10, 1, i as i32, 0, 0], values: (0..100 + i).map(|k| (k * i) as f64).collect() };
        Daf { kind: "DAF/SPK".into(), description: "a sample".into(), comments: "first line\nsecond line\n".repeat(60), first_summary_record: 5, last_summary_record: 0, first_free_address: 0,
            doubles: 2, integers: 6, arrays: (0..60).map(array).collect() }
    }

    #[test]
    fn what_is_written_is_read() {
        for big_endian in [false, true] {
            let file = sample().write(Order { big_endian }).unwrap();
            let mut read = Daf::read(&file).unwrap();
            assert_eq!((file.len() % RECORD, read.arrays.len(), read.write(Order { big_endian }).unwrap() == file), (0, 60, true));
            for (a, b) in read.arrays.iter_mut().zip(sample().arrays) { a.integers[4..].fill(0); assert_eq!(*a, b); }
            assert_eq!(read.comments, sample().comments);
        }
    }

    #[test]
    fn damage_is_an_error() {
        let file = sample().write(Order { big_endian: false }).unwrap();
        // type, order of bytes, check, first summary, next summary in a circle
        for (at, byte) in [(0, b'X'), (88, b'M'), (720, 0), (76, 0), (4 * RECORD + 6, 0x14), (4 * RECORD + 23, 0xC0)] {
            let mut copy = file.clone();
            copy[at] = byte;
            assert!(Daf::read(&copy).is_err(), "byte {at}");
        }
        for n in (0..file.len()).step_by(97) { assert!(Daf::read(&file[..n]).is_err() || n > file.len() - RECORD); }
        assert!(Daf { first_summary_record: 3, ..sample() }.write(Order { big_endian: true }).is_err());
    }

    #[test]
    fn rejects_invalid_write_inputs() {
        let mut d = sample();
        d.integers = 0;
        assert!(d.write(Order { big_endian: false }).is_err());
        let mut d = sample();
        d.doubles = (1 << 30) + 1;
        d.integers = i32::MAX;
        assert!(d.write(Order { big_endian: false }).is_err());
        let mut d = sample();
        d.arrays[0].integers.truncate(1);
        assert!(d.write(Order { big_endian: false }).is_err());
        let mut d = sample();
        d.first_summary_record = i32::MAX;
        assert!(d.write(Order { big_endian: false }).is_err());
    }
}

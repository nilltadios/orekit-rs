//! Binary files of NAIF's SPICE in the Double Precision Array File format (DAF), such as SPK and binary PCK: their arrays of numbers, not the meaning of them.
//! Refused, although Orekit reads them: files whose first summary record is not after the first record, or whose summary records go round in a circle.

type Outcome<T> = Result<T, String>;

const RECORD: usize = 1024;
/// Numbers in a record, and characters of a comment record that count.
const NUMBERS: usize = RECORD / 8;
const COMMENT: usize = 1000;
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
    pub first_summary_record: usize,
    pub last_summary_record: i32,
    pub first_free_address: i32,
    /// How many `doubles` and `integers` each array has.
    pub doubles: usize,
    pub integers: usize,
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

/// A record by its number, which begins with 1.
fn record(file: &[u8], number: usize) -> Outcome<&[u8]> {
    number.checked_sub(1).and_then(|n| file.get(n.checked_mul(RECORD)?..)?.get(..RECORD)).ok_or_else(|| format!("record {number} is missing or not complete"))
}

impl Daf {
    /// Numbers of 8 bytes in a summary.
    fn summary(&self) -> usize { self.doubles + self.integers.div_ceil(2) }

    pub fn read(file: &[u8]) -> Outcome<Self> {
        let head = record(file, 1)?;
        let order = match ascii(&head[88..96]).to_ascii_uppercase().as_str() {
            "LTL-IEEE" => Order { big_endian: false },
            "BIG-IEEE" => Order { big_endian: true },
            other => return Err(format!("unknown order of bytes {other}")),
        };
        let kind = ascii(&head[..8]);
        if !kind.starts_with("DAF/") || kind.contains(['\n', '\r']) { return Err(format!("the file has the type {kind}")); }
        if head[CHECK_AT..CHECK_AT + TRANSFER_CHECK.len()] != *TRANSFER_CHECK { return Err("the file was damaged when it was transferred".into()); }
        let size = |at| usize::try_from(order.integer(&head[at..at + 4])).ok().filter(|n| *n <= 2 * NUMBERS).ok_or("wrong size of the summaries");
        let first_summary_record = usize::try_from(order.integer(&head[76..80])).ok().filter(|n| *n > 1).ok_or("wrong place of the first summary")?;
        let mut daf = Self {
            kind, description: ascii(&head[16..76]), comments: String::new(), first_summary_record, last_summary_record: order.integer(&head[80..84]),
            first_free_address: order.integer(&head[84..88]), doubles: size(8)?, integers: size(12)?, arrays: Vec::new(),
        };
        if daf.integers < 2 { return Err("wrong size of the summaries".into()); }
        for number in 2..first_summary_record { daf.read_comment(file.get((number - 1) * RECORD..).filter(|r| !r.is_empty()).ok_or("a comment is missing")?); }
        let (mut next, mut left) = (first_summary_record, file.len() / RECORD);
        while next != 0 {
            left = left.checked_sub(1).ok_or("the summaries go round in a circle")?;
            next = daf.read_arrays(file, next, order)?;
        }
        Ok(daf)
    }

    /// As in Orekit, records after the end of the comments count too.
    fn read_comment(&mut self, record: &[u8]) {
        let text = record.iter().take(COMMENT).take_while(|b| **b != END_OF_COMMENT);
        self.comments.extend(text.map(|&b| match b { 0 => '\n', 128.. => char::from_u32(0xFF00 | b as u32).unwrap(), _ => b as char }));
    }

    /// Reads the arrays that a summary record lists. Gives the number of the next one, or 0.
    fn read_arrays(&mut self, file: &[u8], number: usize, order: Order) -> Outcome<usize> {
        let (summaries, names) = (record(file, number)?, record(file, number + 1)?);
        let size = 8 * self.summary();
        let count = order.double(&summaries[16..24]) as i32;
        let count = usize::try_from(count).ok().filter(|n| n * size <= RECORD - 24).ok_or_else(|| format!("wrong number of summaries, {count}"))?;
        for (summary, name) in summaries[24..].chunks_exact(size).zip(names.chunks_exact(size)).take(count) {
            let (doubles, integers) = summary.split_at(8 * self.doubles);
            let integers: Vec<i32> = integers.chunks_exact(4).take(self.integers).map(|b| order.integer(b)).collect();
            let [.., first, last] = integers[..] else { return Err("wrong size of the summaries".into()) };
            let values = || file.get(8 * usize::try_from(first).ok()?.checked_sub(1)?..8 * usize::try_from(last).ok()?);
            let values = order.doubles(values().ok_or_else(|| format!("wrong addresses {first} and {last}"))?);
            self.arrays.push(Array { name: ascii(name), doubles: order.doubles(doubles), integers, values });
        }
        usize::try_from(order.double(&summaries[..8]) as i32).map_err(|_| "wrong place of the next summary".into())
    }

    /// The file, with all summary records but the last one full, each followed by the values of its arrays.
    pub fn write(&self, order: Order) -> Outcome<Vec<u8>> {
        if self.arrays.is_empty() { return Err("there are no arrays".into()); }
        let batches: Vec<&[Array]> = self.arrays.chunks((NUMBERS - 3) / self.summary()).collect();
        let mut places = vec![self.first_summary_record];
        for batch in &batches { places.push(places.last().unwrap() + 2 + batch.iter().map(|a| a.values.len()).sum::<usize>().div_ceil(NUMBERS)); }
        let mut out = Vec::with_capacity(RECORD * places.last().unwrap());
        let last = batches.len() - 1;
        let free = NUMBERS * (places[last] + 1) + batches[last].iter().map(|a| a.values.len()).sum::<usize>() + 1;
        self.write_head(&mut out, order, places[last], free);
        self.write_comments(&mut out)?;
        for (i, batch) in batches.iter().enumerate() {
            let next = if i == last { 0 } else { places[i + 1] };
            self.write_arrays(&mut out, order, batch, [next, if i == 0 { 0 } else { places[i - 1] }]);
        }
        Ok(out)
    }

    fn write_head(&self, out: &mut Vec<u8>, order: Order, last_summary: usize, free: usize) {
        padded(out, &self.kind, 8);
        for n in [self.doubles, self.integers] { order.put_integer(out, n as i32); }
        padded(out, &self.description, 60);
        for n in [self.first_summary_record, last_summary, free] { order.put_integer(out, n as i32); }
        padded(out, if order.big_endian { "BIG-IEEE" } else { "LTL-IEEE" }, 8);
        out.resize(CHECK_AT, 0);
        out.extend(TRANSFER_CHECK);
        out.resize(RECORD, 0);
    }

    fn write_comments(&self, out: &mut Vec<u8>) -> Outcome<()> {
        let text: Vec<u8> = self.comments.chars().map(|c| match c { '\n' => 0, _ if c.is_ascii() => c as u8, _ => b'?' }).collect();
        let records = self.first_summary_record - 2;
        if !text.is_empty() && text.len() / COMMENT >= records { return Err("there is no room for the comments".into()); }
        for i in 0..records {
            let part = text.get(COMMENT * i..).unwrap_or(&[]);
            let start = out.len();
            out.extend(&part[..part.len().min(COMMENT)]);
            if part.len() < COMMENT { out.push(END_OF_COMMENT); }
            out.resize(start + COMMENT, b' ');
            out.resize(start + RECORD, 0);
        }
        Ok(())
    }

    /// A record with summaries, one with names, and the values.
    fn write_arrays(&self, out: &mut Vec<u8>, order: Order, arrays: &[Array], neighbours: [usize; 2]) {
        let (start, size) = (out.len(), 8 * self.summary());
        for n in neighbours { order.put_double(out, n as f64); }
        order.put_double(out, arrays.len() as f64);
        let mut address = (start / RECORD + 2) * NUMBERS + 1;
        for (i, a) in arrays.iter().enumerate() {
            for &x in &a.doubles { order.put_double(out, x); }
            for &n in &a.integers[..self.integers - 2] { order.put_integer(out, n); }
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
            assert_eq!((file.len() % RECORD, read.arrays.len(), &read.write(Order { big_endian }).unwrap() == &file), (0, 60, true));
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
}

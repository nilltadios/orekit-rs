//! Files made by `gzip`, and ZIP archives.

type Outcome<T = ()> = Result<T, String>;

/// Codes of at most this many bits are found with one look into a table.
const QUICK: u32 = 10;
/// Where the lengths of the codes for the lengths of codes are.
const PLACES: [usize; 19] = [16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15];
/// Shortest lengths of copied strings and their extra bits, for the symbols from 257.
const LENGTHS: [(u16, u32); 29] = [(3, 0), (4, 0), (5, 0), (6, 0), (7, 0), (8, 0), (9, 0), (10, 0), (11, 1), (13, 1), (15, 1), (17, 1), (19, 2), (23, 2), (27, 2), (31, 2), (35, 3), (43, 3), (51, 3), (59, 3),
    (67, 4), (83, 4), (99, 4), (115, 4), (131, 5), (163, 5), (195, 5), (227, 5), (258, 0)];
const DISTANCES: [(u16, u32); 30] = [(1, 0), (2, 0), (3, 0), (4, 0), (5, 1), (7, 1), (9, 2), (13, 2), (17, 3), (25, 3), (33, 4), (49, 4), (65, 5), (97, 5), (129, 6), (193, 6), (257, 7), (385, 7), (513, 8), (769, 8),
    (1025, 9), (1537, 9), (2049, 10), (3073, 10), (4097, 11), (6145, 11), (8193, 12), (12289, 12), (16385, 13), (24577, 13)];

const CHECKSUMS: [u32; 256] = {
    let (mut table, mut i) = ([0; 256], 0);
    while i < 256 {
        let (mut c, mut k) = (i as u32, 0);
        while k < 8 { c = if c & 1 == 1 { 0xEDB8_8320 ^ c >> 1 } else { c >> 1 }; k += 1; }
        table[i] = c;
        i += 1;
    }
    table
};

fn checksum(bytes: &[u8]) -> u32 { !bytes.iter().fold(!0, |c, b| CHECKSUMS[(c as u8 ^ b) as usize] ^ c >> 8) }

/// The content of a file made by `gzip`, of all parts if there are several. What follows the last part and is not a part is left out.
pub fn gunzip(file: &[u8]) -> Outcome<Vec<u8>> {
    let mut out = Vec::with_capacity(4 * file.len());
    gunzip_into(file, &mut out).map(|()| out).map_err(|(why, _)| why)
}

/// The same; after an error `out` has what Java hands over of a damaged file. The error says also whether all of the content is there and only the check after it fails.
pub(crate) fn gunzip_into(file: &[u8], out: &mut Vec<u8>) -> Result<(), (String, bool)> {
    let mut rest = after_header(file).ok_or(("this file was not made by gzip".to_string(), false))?;
    loop {
        let start = out.len();
        rest = inflate(rest, out).map_err(|why| (why, false))?;
        let (end, next) = rest.split_first_chunk::<8>().ok_or((EARLY.to_string(), true))?;
        if number(&end[..4]) != checksum(&out[start..]) || number(&end[4..]) != (out.len() - start) as u32 { return Err((DAMAGED.into(), true)); }
        let Some(next) = after_header(next) else { return Ok(()) };
        rest = next;
    }
}

/// Bytes that Java's classes for compressed files take at once.
const TAKEN: usize = 512;
const EARLY: &str = "unexpected end of the file";
const DAMAGED: &str = "this file is damaged";

/// Up to four bytes, the lowest first.
fn number(bytes: &[u8]) -> u32 { bytes.iter().rev().fold(0, |n, &b| n << 8 | b as u32) }

/// What follows the header of a gzip file; None if there is no correct one.
fn after_header(file: &[u8]) -> Option<&[u8]> {
    let &[0x1F, 0x8B, 8, flags, ..] = file else { return None };
    let mut rest = file.get(10..)?;
    if flags & 4 != 0 { rest = rest.get(2 + number(rest.get(..2)?) as usize..)?; }
    // name and comment
    for flag in [8, 16] { if flags & flag != 0 { rest = &rest[rest.iter().position(|b| *b == 0)? + 1..]; } }
    if flags & 2 != 0 {
        if number(rest.get(..2)?) != checksum(&file[..file.len() - rest.len()]) & 0xFFFF { return None; }
        rest = &rest[2..];
    }
    Some(rest)
}

/// A file or folder in a ZIP archive.
pub struct Entry {
    pub name: String,
    pub content: Vec<u8>,
    /// Why there is no more of the content, and nothing after it. The content is what Java hands over then.
    pub damage: Option<String>,
    /// Whether the archive has another size of an uncompressed file than that of its content, which Java does not use; `damage` if not read like Java.
    pub two_sizes: bool,
}

/// The files and folders in a ZIP archive, in their order there.
pub struct Archive<'a> { rest: &'a [u8], like_java: bool }

impl<'a> Archive<'a> {
    pub fn new(file: &'a [u8]) -> Self { Self { rest: file, like_java: false } }

    /// The same archive, with a wrong size that Java does not use.
    pub fn like_java(file: &'a [u8]) -> Self { Self { rest: file, like_java: true } }

    fn entry(&mut self) -> Outcome<Option<Entry>> {
        let Some((head, rest)) = self.rest.split_first_chunk::<30>().filter(|h| h.0.starts_with(b"PK\x03\x04")) else { return Ok(None) };
        let [flags, method, name, extra] = [6, 8, 26, 28].map(|at| number(&head[at..at + 2]) as usize);
        let [sum, mut packed, size] = [14, 18, 22].map(|at| number(&head[at..at + 4]));
        let two_sizes = self.like_java && method == 0 && flags & 8 == 0 && packed != size;
        if two_sizes { packed = size; }
        let (name, rest) = rest.split_at_checked(name).ok_or(EARLY)?;
        let (name, rest) = (std::str::from_utf8(name).map_err(|_| DAMAGED)?.to_string(), rest.get(extra..).ok_or(EARLY)?);
        let sizes_follow = flags & 8 != 0;
        if flags & 1 != 0 { return Err(format!("{name} is encrypted")); }
        let mut content = Vec::new();
        let after = match method {
            0 if sizes_follow || packed == u32::MAX => return Err(format!("the size of {name} is not known")),
            0 => { let n = rest.len().min(packed as usize); content.extend(&rest[..n]); if n < packed as usize { Err(EARLY.into()) } else { Ok(&rest[n..]) } }
            8 => inflate(rest, &mut content),
            _ => return Err(format!("{name} is compressed in an unknown way")),
        };
        let after = match after { Ok(after) => after, Err(why) => { self.rest = &[]; return Ok(Some(Entry { name, content, damage: Some(why), two_sizes })); } };
        let used = (rest.len() - after.len()) as u32;
        let (correct, after) = if !sizes_follow { (sum == checksum(&content) && (packed == used || packed == u32::MAX) && (size == content.len() as u32 || size == u32::MAX), after) } else {
            let after = after.strip_prefix(b"PK\x07\x08").unwrap_or(after);
            // numbers of 8 bytes in archives for large files
            let fits = |n: usize| after.len() >= 4 + 2 * n && number(&after[4..8]) == used && number(&after[4 + n..8 + n]) == content.len() as u32;
            let n = if fits(4) { 4 } else { 8 };
            (fits(n) && number(&after[..4]) == checksum(&content), after.get(4 + 2 * n..).unwrap_or_default())
        };
        // the last bytes are taken with the check
        if !correct && method == 0 { content.truncate(content.len().saturating_sub(1) / TAKEN * TAKEN); }
        self.rest = if correct { after } else { &[] };
        Ok(Some(Entry { name, content, damage: (!correct).then(|| DAMAGED.into()), two_sizes }))
    }
}

impl Iterator for Archive<'_> {
    type Item = Outcome<Entry>;

    /// Ends after an error.
    fn next(&mut self) -> Option<Outcome<Entry>> { self.entry().inspect_err(|_| self.rest = &[]).transpose() }
}

/// Appends the content of a compressed stream (RFC 1951), and gives what follows it. After an error, `out` has what Java hands over: at damage, only the content from before the
/// bytes that are taken with it.
fn inflate<'a>(bytes: &'a [u8], out: &mut Vec<u8>) -> Outcome<&'a [u8]> {
    let (mut bits, start) = (Bits::new(bytes), out.len());
    let end = blocks(&mut bits, out, start);
    if end.as_ref().is_err_and(|why| why != EARLY) {
        out.truncate(start);
        // ends early
        _ = blocks(&mut Bits::new(&bytes[..(bytes.len() - bits.rest().len()) / TAKEN * TAKEN]), out, start);
    }
    end.map(|()| bits.rest())
}

fn blocks(bits: &mut Bits, out: &mut Vec<u8>, start: usize) -> Outcome {
    loop {
        let last = bits.take(1)? == 1;
        match bits.take(2)? {
            0 => {
                bits.held >>= bits.count % 8;
                bits.count -= bits.count % 8;
                let (n, inverse) = (bits.take(16)?, bits.take(16)?);
                if n != !inverse & 0xFFFF { return Err(DAMAGED.into()); }
                let rest = bits.rest();
                let n = n as usize;
                out.extend(&rest[..n.min(rest.len())]);
                *bits = Bits::new(rest.get(n..).ok_or(EARLY)?);
            }
            1 => {
                let lengths: Vec<u8> = (0..288).map(|i| match i { ..144 => 8, 144..256 => 9, 256..280 => 7, _ => 8 }).collect();
                copy(bits, &Codes::new(&lengths)?, &Codes::new(&[5; 32])?, out, start)?;
            }
            2 => {
                let [literals, distances, n] = [(5, 257), (5, 1), (4, 4)].map(|(width, least)| bits.take(width).map(|v| v as usize + least));
                let (literals, distances) = (literals?, distances?);
                if literals > 286 || distances > 30 { return Err(DAMAGED.into()); }
                let mut lengths = [0; 19];
                for &place in &PLACES[..n?] { lengths[place] = bits.take(3)? as u8; }
                let lengths = lengths_of_codes(bits, &Codes::new(&lengths)?, literals + distances)?;
                // without an end
                if lengths[256] == 0 { return Err(DAMAGED.into()); }
                copy(bits, &Codes::new(&lengths[..literals])?, &Codes::new(&lengths[literals..])?, out, start)?;
            }
            _ => return Err(DAMAGED.into()),
        }
        if last { return Ok(()); }
    }
}

fn lengths_of_codes(bits: &mut Bits, codes: &Codes, count: usize) -> Outcome<Vec<u8>> {
    let mut lengths = Vec::with_capacity(count);
    while lengths.len() < count {
        let (length, times) = match codes.next(bits)? {
            16 => (*lengths.last().ok_or(DAMAGED)?, 3 + bits.take(2)?),
            17 => (0, 3 + bits.take(3)?),
            18 => (0, 11 + bits.take(7)?),
            length => (length as u8, 1),
        };
        lengths.extend((0..times).map(|_| length));
    }
    if lengths.len() == count { Ok(lengths) } else { Err(DAMAGED.into()) }
}

/// Appends bytes and copies of strings up to the end of a block.
fn copy(bits: &mut Bits, literals: &Codes, distances: &Codes, out: &mut Vec<u8>, start: usize) -> Outcome {
    loop {
        let symbol = literals.next(bits)? as usize;
        if symbol < 256 { out.push(symbol as u8); continue; }
        if symbol == 256 { return Ok(()); }
        let &(length, extra) = LENGTHS.get(symbol - 257).ok_or(DAMAGED)?;
        let length = length as usize + bits.take(extra)? as usize;
        let &(distance, extra) = DISTANCES.get(distances.next(bits)? as usize).ok_or(DAMAGED)?;
        let distance = distance as usize + bits.take(extra)? as usize;
        let from = (out.len() - start).checked_sub(distance).ok_or(DAMAGED)? + start;
        if distance >= length { out.extend_from_within(from..from + length); } else { for i in from..from + length { out.push(out[i]); } }
    }
}

/// The bits of some bytes, the lowest first.
struct Bits<'a> { bytes: &'a [u8], at: usize, held: u64, count: u32 }

impl<'a> Bits<'a> {
    fn new(bytes: &'a [u8]) -> Self { Self { bytes, at: 0, held: 0, count: 0 } }

    /// The next bits, with zeros after the end.
    fn peek(&mut self) -> u64 {
        while self.count <= 56 && let Some(&b) = self.bytes.get(self.at) {
            self.held |= (b as u64) << self.count;
            (self.at, self.count) = (self.at + 1, self.count + 8);
        }
        self.held
    }

    fn skip(&mut self, n: u32) -> Outcome {
        self.count = self.count.checked_sub(n).ok_or(EARLY)?;
        self.held >>= n;
        Ok(())
    }

    /// The next bits, at most 16.
    fn take(&mut self, n: u32) -> Outcome<u32> {
        let value = self.peek() & ((1 << n) - 1);
        self.skip(n)?;
        Ok(value as u32)
    }

    /// The bytes after the one in use.
    fn rest(&self) -> &'a [u8] { &self.bytes[self.at - self.count as usize / 8..] }
}

/// Codes given by their lengths, in the order of length and symbol.
struct Codes {
    /// Symbols and lengths by the next bits, length 0 for longer codes.
    quick: Vec<(u16, u8)>,
    counts: [u16; 16],
    symbols: Vec<u16>,
}

impl Codes {
    fn new(lengths: &[u8]) -> Outcome<Self> {
        let (mut counts, mut left) = ([0; 16], 1i32);
        for &n in lengths { counts[n as usize] += 1; }
        counts[0] = 0;
        for &n in &counts[1..] {
            left = 2 * left - n as i32;
            if left < 0 { return Err(DAMAGED.into()); }
        }
        // only a single code may leave others unused
        if left > 0 && counts[2..].iter().any(|n| *n > 0) { return Err(DAMAGED.into()); }
        let mut symbols: Vec<u16> = (0..lengths.len() as u16).filter(|&i| lengths[i as usize] > 0).collect();
        symbols.sort_by_key(|&i| lengths[i as usize]);
        let mut codes = Self { quick: vec![(0, 0); 1 << QUICK], counts, symbols };
        for bits in 0..1 << QUICK { if let Some((symbol, length)) = codes.search(bits, QUICK) { codes.quick[bits as usize] = (symbol, length); } }
        Ok(codes)
    }

    /// The symbol of a code of at most `most` bits, and its length.
    fn search(&self, bits: u64, most: u32) -> Option<(u16, u8)> {
        let (mut code, mut first, mut index) = (0, 0, 0);
        for length in 1..=most {
            code |= (bits >> (length - 1) & 1) as i32;
            let count = self.counts[length as usize] as i32;
            if code - first < count { return Some((self.symbols[(index + code - first) as usize], length as u8)); }
            index += count;
            first = (first + count) << 1;
            code <<= 1;
        }
        None
    }

    fn next(&self, bits: &mut Bits) -> Outcome<u16> {
        let next = bits.peek();
        let (symbol, length) = match self.quick[next as usize % (1 << QUICK)] { (_, 0) => self.search(next, 15).ok_or(DAMAGED)?, found => found };
        bits.skip(length as u32)?;
        Ok(symbol)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// "abcabcabcabc\n" with fixed codes, by `gzip -n`.
    const SMALL: [u8; 26] = [0x1F, 0x8B, 0x08, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x03, 0x4B, 0x4C, 0x4A, 0x4E, 0x84, 0x21, 0x2E, 0x00, 0x0C, 0x9C, 0x39, 0x13, 0x0D, 0x00, 0x00, 0x00];

    #[test]
    fn checksums() { assert_eq!(checksum(b"123456789"), 0xCBF4_3926); }

    #[test]
    fn parts_and_damage() {
        let file = SMALL.to_vec();
        assert_eq!(gunzip(&file).unwrap(), b"abcabcabcabc\n");
        assert_eq!(gunzip(&[&file[..], &file, b"rest"].concat()).unwrap(), b"abcabcabcabc\nabcabcabcabc\n");
        for n in 0..file.len() { assert!(gunzip(&file[..n]).is_err(), "{n} bytes"); }
        for i in 10..file.len() { let mut copy = file.clone(); copy[i] ^= 0x10; assert!(gunzip(&copy).is_err(), "byte {i}"); }
    }

    /// Forty pairs of numbers and 300 times `-`, with codes of its own, by zlib.
    const OWN_CODES: &str = "1f8b0800000000000003ed8fd18d0330084357f10295020102f2fe7bd54917b8018e1f2b013fccc2a2c118680efcd00a15f4843777c19d314867c5edb62165580b5be2862389c0191907b5\
        6953d7ea229c23ce4378bfdef680b9b0861a8628518cb0272d4a327d10ce3c75179528cdd2c38647ad966850cbfbda9c73a3044748916df92fcbd2c2d03196cf6a378e49146e8ab695f57e\
        87a297c65297e8c6cf7ffdb9befd6ad84839020000";

    #[test]
    fn all_bytes_are_right() {
        let file: Vec<u8> = (0..OWN_CODES.len() / 2).map(|i| u8::from_str_radix(&OWN_CODES[2 * i..2 * i + 2], 16).unwrap()).collect();
        let text = (0..40).map(|k| format!("{} {};", k * k, k * k * k % 97)).collect::<String>() + &"-".repeat(300);
        assert_eq!(gunzip(&file).map(String::from_utf8), Ok(Ok(text)));
        assert_eq!(gunzip(&SMALL), Ok(b"abcabcabcabc\n".to_vec()));
    }

    #[test]
    fn codes_must_fit() {
        for (lengths, fits) in [(&[1, 1][..], true), (&[1, 0], true), (&[2, 2, 2], false), (&[1, 1, 1], false), (&[0, 0], true)] { assert_eq!(Codes::new(lengths).is_ok(), fits, "{lengths:?}"); }
    }

    /// The header may have a checksum of its own.
    #[test]
    fn a_header_with_a_checksum() {
        let mut header = SMALL[..10].to_vec();
        header[3] = 2;
        let sum = (checksum(&header) as u16).to_le_bytes();
        assert_eq!(gunzip(&[&header[..], &sum, &SMALL[10..]].concat()).unwrap(), b"abcabcabcabc\n");
        assert!(gunzip(&[&header[..], &[sum[0] ^ 1, sum[1]], &SMALL[10..]].concat()).is_err());
    }

    /// Sixteen letters that are equally frequent, by zlib: lengths of codes that are the same as the one before.
    #[test]
    fn lengths_that_repeat() {
        let packed = "05c1b50100300800b05bf1e2fc3f35219609b40797db5a2efda8526103dd788e5dec60ea65106eab2d0ed40bea743e51e3a947de90b18a27d138ce762940b54fc7557a2d9183ea1eb04f27bd3310adc0e5e83760942a78b5fe28\
            b77a4419cce350163cfba155108f9e005a166b8fef3d8a0f";
        let text = b"cdenjbghapkomfliemhclkfaojbigdnpdiegpanlhkjcbomfgobnalhjcmkidpefgdnlhcimakjofbpejmbnidgpkeaclohfnifemogkbdjclphadinmkchpgaefljbodjmhnagckfebploihckolmnefdagijpbeoaikmhbgljcdnfpeabgkldfmniophcj";
        let data: Vec<u8> = (0..packed.len() / 2).map(|i| u8::from_str_radix(&packed[2 * i..2 * i + 2], 16).unwrap()).collect();
        let file = [&SMALL[..10], &data, &checksum(text).to_le_bytes(), &(text.len() as u32).to_le_bytes()].concat();
        assert_eq!(gunzip(&file), Ok(text.to_vec()));
    }
}

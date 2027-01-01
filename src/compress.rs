//! Files made by the Unix program `compress`, with names that end with `.Z`.
//!
//! Orekit gives wrong content for files without block mode and for those with a reset after an uncommon number of codes; they are refused, or read like Orekit.

use crate::errors::{Error, Orekit, Part};
use crate::reading::Reading;

type Outcome<T> = Result<T, Error>;

const FIRST: usize = 257;
const RESET: usize = 256;
/// Orekit makes room for all codes of this many bits, 1 GB for these. With more there is an error of Java.
pub(crate) const MOST_BITS: u8 = 28;

/// The content of a `.Z` file.
pub fn uncompress(file: &[u8]) -> Outcome<Vec<u8>> {
    let mut out = Vec::with_capacity(4 * file.len());
    uncompress_into(file, &mut out, &mut Reading::strict()).map(|()| out)
}

/// The same, strictly or like Orekit, see [`crate::reading`]. After an error `out` has the content up to there.
pub(crate) fn uncompress_into(file: &[u8], out: &mut Vec<u8>, how: &mut Reading) -> Outcome<()> {
    let &[0x1F, 0x9D, settings, ref codes @ ..] = file else { return Err(Error::new(Orekit::NotASupportedUnixCompressedFile, [Part::File])) };
    let longest = (settings & 0x1F) as u32;
    // Orekit takes the first code of such files for a zero, and shifts the others
    let blocks = settings & 0x80 != 0;
    if !blocks { how.lost(0, "files without block mode are not supported")?; }
    if longest > 16 { let what = format!("codes of {longest} bits are not supported"); if longest > MOST_BITS as u32 { return Err(Error::unchecked(what)); } how.lost(0, what)?; }
    let mut codes = Codes { bytes: codes, bit: 0, width: 9, started: 0, widened: 0 };
    let mut table = Table { entries: Vec::new(), room: (1 << longest.max(9)) - FIRST };
    let mut previous = None;
    while let Some(code) = codes.next()? {
        if code == RESET && blocks {
            codes.skip_block(how)?;
            table.entries.clear();
            previous = None;
            continue;
        }
        let start = out.len();
        if let Some((from, length)) = previous && table.entries.len() < table.room {
            table.entries.push((from, length + 1));
            if FIRST + table.entries.len() >= 1 << codes.width && codes.width < longest { (codes.width, codes.widened) = (codes.width + 1, codes.bit); }
        }
        // each string is there twice: where it came from first, and now at the end; the newest one ends with the first byte of this one
        let length = if code < FIRST { out.push(code as u8); 1 } else {
            let &(from, length) = table.entries.get(code - FIRST).ok_or_else(|| Error::new(Orekit::CorruptedFile, [Part::File]))?;
            for i in from..from + length { out.push(out[i]); }
            length
        };
        previous = Some((start, length));
    }
    Ok(())
}

/// Strings of codes from 257: where they are in the output, and their lengths.
struct Table { entries: Vec<(usize, usize)>, room: usize }

/// Codes with the lowest bits first; `started` is the first bit after the last reset, `widened` the one after the last change of width.
struct Codes<'a> { bytes: &'a [u8], bit: usize, width: u32, started: usize, widened: usize }

impl Codes<'_> {
    fn next(&mut self) -> Outcome<Option<usize>> {
        let (at, shift) = (self.bit / 8, self.bit % 8);
        let all = (0..if self.width > 16 { 5 } else { 4 }).fold(0u64, |n, i| n | (*self.bytes.get(at + i).unwrap_or(&0) as u64) << (8 * i));
        let code = (all >> shift) as usize & ((1 << self.width) - 1);
        self.bit += self.width as usize;
        if self.bit <= 8 * self.bytes.len() { return Ok(Some(code)); }
        if code == 0 { Ok(None) } else { Err(end()) }
    }

    /// After a reset the rest of a group of eight codes is skipped.
    fn skip_block(&mut self, how: &mut Reading) -> Outcome<()> {
        let group = 8 * self.width as usize;
        // Orekit counts the groups from the last reset, `compress` from the last change of width
        if !(self.widened - self.started).is_multiple_of(group) { let what = format!("a reset at codes of {} bits is not supported", self.width); how.lost(0, what)?; }
        self.bit = self.started + (self.bit - self.started).div_ceil(group) * group;
        (self.started, self.widened, self.width) = (self.bit, self.bit, 9);
        // Orekit goes on with what its buffer had before (NEW-9)
        if self.bit > 8 * self.bytes.len() { Err(Error::damaged("the file ends with a reset")) } else { Ok(()) }
    }
}

#[cold]
fn end() -> Error { Error::new(Orekit::UnexpectedEndOfFile, [Part::File]) }

#[cfg(test)]
mod tests {
    use super::*;

    /// Codes of 9 bits in block mode.
    fn file(codes: &[u16]) -> Vec<u8> {
        let mut out = vec![0x1F, 0x9D, 0x90];
        let bits: Vec<u8> = codes.iter().flat_map(|c| (0..9).map(move |i| (c >> i & 1) as u8)).collect();
        out.extend(bits.chunks(8).map(|b| b.iter().rev().fold(0, |n, bit| n << 1 | bit)));
        out
    }

    #[test]
    fn repeated_strings_and_resets() {
        assert_eq!(uncompress(&file(&[97, 98, 257, 259, 99])).unwrap(), b"abababac");
        assert_eq!(uncompress(&file(&[97, 257, 256, 0, 0, 0, 0, 0, 98, 257])).unwrap(), b"aaabbb");
        for codes in [&[257][..], &[97, 258], &[97, 256]] { assert!(uncompress(&file(codes)).is_err()); }
        assert!(uncompress(&[0x1F, 0x9D, 0x10, 0x61, 0]).is_err() && uncompress(&[0x1F, 0x8B]).is_err());
    }
}

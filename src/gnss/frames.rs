//! Frames around messages of RTCM 3 and of the IGS in a stream of bytes, as receivers and casters send them: the byte 0xD3, six bits without
//! meaning and ten with the length of the message, the message, and a checksum of 24 bits (CRC-24Q).
//!
//! Finds the frames that Orekit's `StreamMonitor` finds, without its network connection. A byte 0xD3 that starts no frame with a right checksum
//! is skipped alone, so that a frame within a damaged one is found. Until all bytes that such a byte announces are there, up to 1029, nothing
//! after it is looked at: frames shortly before the end of a recorded file can be missed for that reason. Frames of length zero, which some
//! casters send to keep a connection open, are given with an empty message (in Orekit one of them ends the reading of the stream, NEW-1).

/// First byte of a frame.
const PREAMBLE: u8 = 0xD3;
/// Bytes before the message, and after it.
const HEAD: usize = 3;
const TAIL: usize = 3;

const CRC: [u32; 256] = {
    let mut table = [0; 256];
    let mut i = 0;
    while i < 256 {
        let (mut c, mut bit) = ((i as u32) << 16, 0);
        while bit < 8 { c <<= 1; if c & 0x1000000 != 0 { c ^= 0x1864CFB; } bit += 1; }
        table[i] = c;
        i += 1;
    }
    table
};

/// CRC-24Q of some bytes.
pub fn checksum(bytes: &[u8]) -> u32 { bytes.iter().fold(0, |c, &b| (c << 8 ^ CRC[(c >> 16 ^ b as u32) as usize]) & 0xFFFFFF) }

/// The messages in frames with right checksums, in their order, for [`Content::rtcm`](super::rtcm::Content::rtcm) and [`Content::igs`](super::rtcm::Content::igs).
///
/// ```
/// use orekit_rs::gnss::frames::Frames;
/// // something else, an empty frame, and the start of another one
/// let bytes = [0x00, 0xD3, 0x00, 0x00, 0x47, 0xEA, 0x4B, 0xD3, 0x00];
/// let mut frames = Frames::new(&bytes);
/// assert_eq!(frames.next(), Some(&[][..]));
/// assert_eq!(frames.next(), None);
/// // from here on the bytes are to be given again, followed by the next ones
/// assert_eq!(frames.used(), 7);
/// ```
#[derive(Clone, Debug)]
pub struct Frames<'a> { bytes: &'a [u8], used: usize }

impl<'a> Frames<'a> {
    pub fn new(bytes: &'a [u8]) -> Self { Self { bytes, used: 0 } }

    /// How many bytes are done with. After the last frame, the rest can be the start of one that is not complete.
    pub fn used(&self) -> usize { self.used }
}

impl<'a> Iterator for Frames<'a> {
    type Item = &'a [u8];

    fn next(&mut self) -> Option<&'a [u8]> {
        loop {
            let rest = &self.bytes[self.used..];
            if *rest.first()? == PREAMBLE {
                let &[_, high, low, ..] = rest else { return None };
                let end = HEAD + ((high as usize & 0x03) << 8 | low as usize);
                let frame = rest.get(..end + TAIL)?;
                // with its checksum behind it, that of all is 0
                if checksum(frame) == 0 { self.used += frame.len(); return Some(&frame[HEAD..end]); }
            }
            self.used += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn frame(message: &[u8]) -> Vec<u8> {
        let mut f = vec![PREAMBLE, (message.len() >> 8) as u8, message.len() as u8];
        f.extend(message);
        let c = checksum(&f);
        f.extend(&c.to_be_bytes()[1..]);
        f
    }

    #[test]
    fn messages_come_out_of_any_pieces() {
        // the check value of CRC-24Q, which starts at 0
        assert_eq!(checksum(b"123456789"), 0xCDE703);
        let messages: Vec<Vec<u8>> = [0usize, 1, 211, 255, 256, 700, 1023].iter().map(|&n| (0..n).map(|i| if i % 5 == 0 { PREAMBLE } else { (i * 7) as u8 }).collect()).collect();
        let mut stream = vec![1, 2, PREAMBLE, 0, 1];
        for m in &messages { stream.extend(frame(m)); stream.push(PREAMBLE); }
        stream.extend([0; 1100]);
        for size in [1, 2, 7, 1000, stream.len()] {
            let (mut found, mut rest) = (Vec::new(), Vec::new());
            for piece in stream.chunks(size) {
                rest.extend(piece);
                let mut frames = Frames::new(&rest);
                found.extend(frames.by_ref().map(<[u8]>::to_vec));
                let used = frames.used();
                rest.drain(..used);
            }
            assert_eq!(found, messages);
            assert!(rest.is_empty());
        }
        let mut damaged = frame(&messages[2]);
        damaged[100] ^= 4;
        assert_eq!(Frames::new(&damaged).count(), 0);
    }
}

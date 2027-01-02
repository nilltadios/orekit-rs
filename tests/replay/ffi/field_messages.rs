//! Navigation messages with derivatives.
use super::fields::{for_kind, Numbers, Row};
use crate::gnss::{Broadcast, Details};
use crate::propagation::field::FieldMessage;
use crate::time::{Epoch, FieldEpoch};
use super::slice;

/// Words of a message and of its details.
const WORDS: usize = (size_of::<Broadcast>() + size_of::<Details>()) / 8;
/// Elements, attraction, parameters, a factor for all other numbers, what the date is shifted by, and a position, velocity and acceleration.
const GIVEN: usize = 6 + 1 + 14 + 1 + 1 + 9;
/// The clock corrections, those of the message without derivatives, and the parameters again.
const NUMBERS: usize = 3 + 3 + 14;

/// How many numbers are taken (0) for each message by [`orekit_rs_field_messages`], how many it gives (1), and how many words (2) of 8 bytes for each part of a number and once more for the message without them.
#[unsafe(no_mangle)]
pub extern "C" fn orekit_rs_field_message_count(what: i32) -> usize { [GIVEN, NUMBERS, WORDS].get(what as usize).copied().unwrap_or(0) }

/// Gives `n` messages derivatives. After the words of the message that comes back without them, `words` has for each part of the numbers those of a message made of these parts, with the first elements.
/// # Safety
/// The arrays must have as many items as said, with as many numbers in each as [`orekit_rs_field_message_count`] says.
#[unsafe(no_mangle)]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn orekit_rs_field_messages(kind: i32, n: usize, messages: *const Broadcast, details: *const Details, x: *const f64, dates: *const Epoch, numbers: *mut f64, words: *mut [u64; WORDS]) {
    #[allow(clippy::too_many_arguments)]
    unsafe fn all<T: Row>(n: usize, messages: *const Broadcast, details: *const Details, x: *const f64, dates: *const Epoch, numbers: *mut f64, words: *mut [u64; WORDS]) {
        let (given, results) = (GIVEN * T::SIZE, NUMBERS * T::SIZE);
        let put = |at: usize, message: &Broadcast, details: &Details| unsafe {
            let out = words.add(at);
            out.cast::<Broadcast>().write(*message);
            out.cast::<u8>().add(size_of::<Broadcast>()).cast::<Details>().write(*details);
        };
        for i in 0..n {
            let (message, details, date) = unsafe { (&*messages.add(i), &*details.add(i), *dates.add(i)) };
            let mut x = Numbers(unsafe { slice::from_raw_parts(x.add(i * given), given) });
            let (elements, mu, parameters): ([T; 6], T, [T; 14]) = (x.some(), x.next(), x.some());
            let (factor, shift): (T, T) = (x.next(), x.next());
            let place = x.place();
            let at = FieldEpoch::from(date).shifted_by(shift);
            let fixed = FieldMessage::<T>::fixed(message, details);
            let moving = fixed.with(elements, mu, parameters, |v| v * factor);
            let out = unsafe { slice::from_raw_parts_mut(numbers.add(i * results), results) };
            let all = moving.clock_corrections(&at, &place).into_iter().chain(fixed.clock_corrections(&at, &place)).chain(moving.parameters());
            for (v, out) in all.zip(out.chunks_exact_mut(T::SIZE)) { v.write(out); }
            let first = i * (1 + T::SIZE);
            let (orbit, plain) = moving.plain();
            put(first, &orbit.message, &plain);
            for k in 0..T::SIZE {
                let part = moving.with(message.elements, message.system.mu(), moving.parameters().map(|p| p.nth(k)), |v| v.nth(k)).plain();
                put(first + 1 + k, &part.0.message, &part.1);
            }
        }
    }
    unsafe { for_kind!(kind, all(n, messages, details, x, dates, numbers, words)) }
}

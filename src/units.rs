//! Units as text, such as `km**2/s`, `°/√s` or `6rev/d³`, with the grammar and the scales of Orekit's `Unit.parse`, and conversions between them.
//!
//! A point is a multiplication, as in Orekit: `2.5m` is 2 times 5 m. Of numbers that do not fit in 32 bits, Orekit takes the last 32; [`Unit::parse`] refuses them, and
//! [`Unit::read`] with a [`Reading`] like Orekit does the same.
use crate::errors::{Error, Hipparchus, Orekit};
use crate::math::fast;
use crate::reading::Reading;

/// A scale to SI units, and the powers of mass, length, time, current and angle.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Unit { pub scale: f64, powers: [Fraction; 5] }

/// Reduced, with a positive denominator.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Fraction(i32, i32);

/// One factor of a unit.
struct Term<'a> { scale: f64, base: &'a str, power: Fraction }

#[derive(Clone, Copy, PartialEq)]
enum Token<'a> { Name(&'a str), Integer(i32), Fraction(Fraction), Power, Times, Over, Open, Close, Root }

const PREFIXES: [(&str, f64); 21] = [("Y", 1.0e24), ("Z", 1.0e21), ("E", 1.0e18), ("P", 1.0e15), ("T", 1.0e12), ("G", 1.0e9), ("M", 1.0e6), ("k", 1.0e3),
    ("h", 1.0e2), ("da", 1.0e1), ("d", 1.0e-1), ("c", 1.0e-2), ("m", 1.0e-3), ("µ", 1.0e-6), ("μ", 1.0e-6), ("n", 1.0e-9), ("p", 1.0e-12), ("f", 1.0e-15),
    ("a", 1.0e-18), ("z", 1.0e-21), ("y", 1.0e-24)];

/// What is wrong with such a unit.
pub(crate) const LARGE: &str = "a number in a unit that does not fit in 32 bits";

const DAY: f64 = 86400.0;
pub(crate) const DEGREE: f64 = 0.017453292519943295;
const MINUTE_OF_ARC: f64 = 1.0 / 60.0 * DEGREE;
const SECOND_OF_ARC: f64 = 1.0 / 60.0 * MINUTE_OF_ARC;

/// Names, scales and powers. Where a prefix makes one name out of another, as in `Pa` or `as`, the later line counts.
const NAMES: [(&[&str], f64, [i8; 5]); 25] = [
    (&["s"], 1.0, [0, 0, 1, 0, 0]),
    (&["min"], 60.0, [0, 0, 1, 0, 0]),
    (&["h"], 3600.0, [0, 0, 1, 0, 0]),
    (&["d", "day"], DAY, [0, 0, 1, 0, 0]),
    (&["a", "yr"], 365.25 * DAY, [0, 0, 1, 0, 0]),
    (&["Hz"], 1.0, [0, 0, -1, 0, 0]),
    (&["m"], 1.0, [0, 1, 0, 0, 0]),
    (&["g"], 1.0e-3, [1, 0, 0, 0, 0]),
    (&["A"], 1.0, [0, 0, 0, 1, 0]),
    (&["rad"], 1.0, [0, 0, 0, 0, 1]),
    (&["°", "◦", "deg"], DEGREE, [0, 0, 0, 0, 1]),
    (&["′", "'"], MINUTE_OF_ARC, [0, 0, 0, 0, 1]),
    (&["″", "''", "\"", "as"], SECOND_OF_ARC, [0, 0, 0, 0, 1]),
    (&["rev"], std::f64::consts::TAU, [0, 0, 0, 0, 1]),
    (&["N"], 1.0, [1, 1, -2, 0, 0]),
    (&["Pa"], 1.0, [1, -1, -2, 0, 0]),
    (&["bar"], 1.0e5, [1, -1, -2, 0, 0]),
    (&["J"], 1.0, [1, 2, -2, 0, 0]),
    (&["W"], 1.0, [1, 2, -3, 0, 0]),
    (&["C"], 1.0, [0, 0, 1, 1, 0]),
    (&["V"], 1.0, [1, 2, -3, -1, 0]),
    (&["Ω"], 1.0, [1, 2, -3, -2, 0]),
    (&["T"], 1.0, [1, 0, -2, -1, 0]),
    (&["SFU", "sfu"], 1.0e-22, [1, 0, -2, 0, 0]),
    (&["TECU", "tecu"], 1.0e16, [0, -2, 0, 0, 0]),
];

impl Unit {
    pub const ONE: Self = Self::new(1.0, [0; 5]);

    const fn new(scale: f64, p: [i8; 5]) -> Self {
        Self { scale, powers: [Fraction(p[0] as i32, 1), Fraction(p[1] as i32, 1), Fraction(p[2] as i32, 1), Fraction(p[3] as i32, 1), Fraction(p[4] as i32, 1)] }
    }

    /// Kilometres to a power of 1 or 2, divided by seconds to another power.
    pub const fn km(power: i8, per_second: i8) -> Self { Self::new(if power == 1 { 1.0e3 } else { 1.0e6 }, [0, power, -per_second, 0, 0]) }

    /// `n/a` is not a unit: it stands for the usual unit of a value, and is refused here.
    pub fn parse(text: &str) -> Result<Self, Error> { Self::read(text, &mut Reading::strict()) }

    /// The same, strictly or like Orekit, see [`crate::reading`].
    pub fn read(text: &str, how: &mut Reading) -> Result<Self, Error> {
        if text == "n/a" { return Err(Error::refused("n/a stands for the usual unit of a value")); }
        let terms = Lexer::terms(text, how)?;
        let mut unit = Self::ONE;
        for t in &terms {
            let mut u = Self::named(t.base).ok_or_else(|| unknown(t.base))?;
            if t.power != Fraction::ONE { u = u.power(t.power)?; }
            unit.scale *= t.scale * u.scale;
            for (p, q) in unit.powers.iter_mut().zip(u.powers) { *p = p.plus(q)?; }
        }
        Ok(unit)
    }

    pub fn same_dimension(&self, other: &Self) -> bool { self.powers == other.powers }

    /// Whether the scales are equal but for the last bit.
    pub(crate) fn same_scale(&self, other: &Self) -> bool { self.scale.to_bits().abs_diff(other.scale.to_bits()) <= 1 }

    pub fn to_si(&self, value: f64) -> f64 { value * self.scale }

    pub fn from_si(&self, value: f64) -> f64 { value / self.scale }

    /// An error if a power of a dimension does not fit in 32 bits, as in the next functions.
    pub fn times(&self, other: &Self) -> Result<Self, Error> { self.combine(other, self.scale * other.scale, Fraction::plus) }

    pub fn over(&self, other: &Self) -> Result<Self, Error> { self.combine(other, self.scale / other.scale, Fraction::minus) }

    fn combine(&self, other: &Self, scale: f64, of: fn(Fraction, Fraction) -> Result<Fraction, Error>) -> Result<Self, Error> {
        let mut powers = self.powers;
        for (p, q) in powers.iter_mut().zip(other.powers) { *p = of(*p, q)?; }
        Ok(Self { scale, powers })
    }

    /// The unit to the power of a fraction.
    pub fn to_the(&self, numerator: i32, denominator: i32) -> Result<Self, Error> { self.power(Fraction::new(numerator, denominator)?) }

    /// Numerators and denominators of the powers of mass, length, time, current and angle.
    pub fn powers(&self) -> [[i32; 2]; 5] { self.powers.map(|p| [p.0, p.1]) }

    /// The unit of the International System with the same dimension, such as `kg.m².s⁻²`.
    pub fn si_name(&self) -> String {
        let mut name = String::new();
        for (base, p) in ["kg", "m", "s", "A", "rad"].iter().zip(self.powers) {
            if p.0 == 0 { continue; }
            if !name.is_empty() { name.push('.'); }
            name += base;
            match p {
                Fraction::ONE => {}
                Fraction(n, 1) => name.extend(n.to_string().chars().map(|c| if c == '-' { '⁻' } else { SUPERSCRIPTS[c as usize - '0' as usize] })),
                Fraction(n, d) => name += &format!("^({n}/{d})"),
            }
        }
        if name.is_empty() { "1".into() } else { name }
    }

    /// A unit without powers, perhaps with a prefix.
    fn named(name: &str) -> Option<Self> {
        match name {
            "%" => return Some(Self::new(1.0e-2, [0; 5])),
            "1" | "#" => return Some(Self::ONE),
            _ => {}
        }
        let prefixed = |of: &str| match name.strip_suffix(of)? { "" => Some(1.0), prefix => PREFIXES.iter().find(|p| p.0 == prefix).map(|p| p.1) };
        // Orekit gives the radius of the Earth the dimension of an electric current
        for (of, powers) in [("cyc", [0; 5]), ("ER", [0, 0, 0, 1, 0])] {
            if let Some(factor) = prefixed(of) { return Some(Self::new(factor, powers)); }
        }
        NAMES.iter().rev().find_map(|(names, scale, powers)| names.iter().rev().find_map(|n| prefixed(n)).map(|factor| Self::new(factor * scale, *powers)))
    }

    fn power(self, by: Fraction) -> Result<Self, Error> {
        let s = if by.0 == 1 { self.scale } else { fast::powi(self.scale, by.0 as i64) };
        let scale = match by.1 { 1 => s, 2 => s.sqrt(), 3 => fast::cbrt(s), n => fast::pow(s, 1.0 / n as f64) };
        let mut powers = self.powers;
        for p in &mut powers { *p = p.times(by)?; }
        Ok(Self { scale, powers })
    }
}

/// Conversion between units of the same dimension.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Converter { factor: f64 }

impl Converter {
    /// Each unit comes with its name, for the error if they do not measure the same.
    pub fn new(from: (&str, Unit), to: (&str, Unit)) -> Result<Self, Error> {
        if !from.1.same_dimension(&to.1) { return Err(incompatible(from.0, to.0)); }
        Ok(Self { factor: from.1.scale / to.1.scale })
    }

    pub fn convert(&self, value: f64) -> f64 { self.factor * value }
}

#[cold]
pub(crate) fn incompatible(one: &str, other: &str) -> Error { Error::new(Orekit::IncompatibleUnits, [one.into(), other.into()]) }

#[cold]
fn unknown(text: &str) -> Error { Error::new(Orekit::UnknownUnit, [text.into()]) }

fn common_divisor(a: i32, b: i32) -> i32 {
    let (mut a, mut b) = (a as i64, b as i64);
    while b != 0 { (a, b) = (b, a % b); }
    a.abs() as i32
}

fn product(a: i32, b: i32) -> Result<i32, Error> { a.checked_mul(b).ok_or_else(|| Hipparchus::ArithmeticException.into()) }

/// What fits and what does not is as in Hipparchus, which looks at each step.
impl Fraction {
    const ONE: Self = Self(1, 1);

    fn new(num: i32, den: i32) -> Result<Self, Error> {
        if den == 0 { return Err(Error::new(Hipparchus::ZeroDenominatorInFraction, [num.into(), den.into()])); }
        // the smallest number has no opposite
        if den < 0 && [num, den].contains(&i32::MIN) { return Err(Error::new(Hipparchus::OverflowInFraction, [num.into(), den.into()])); }
        let (num, den) = if den < 0 { (-num, -den) } else { (num, den) };
        let common = common_divisor(num, den);
        Ok(Self(num / common, den / common))
    }

    fn plus(self, o: Self) -> Result<Self, Error> { if self.0 == 0 { Ok(o) } else { self.sum(o, 1) } }

    fn minus(self, o: Self) -> Result<Self, Error> { if self.0 == 0 { o.negated() } else { self.sum(o, -1) } }

    fn sum(self, o: Self, sign: i64) -> Result<Self, Error> {
        if o.0 == 0 { return Ok(self); }
        let common = common_divisor(self.1, o.1);
        if common == 1 {
            let (a, b) = (product(self.0, o.1)?, product(o.0, self.1)?);
            let message = if sign > 0 { Hipparchus::OverflowInAddition } else { Hipparchus::OverflowInSubtraction };
            let sum = i32::try_from(a as i64 + sign * b as i64).map_err(|_| Error::new(message, [a.into(), b.into()]))?;
            return Self::new(sum, product(self.1, o.1)?);
        }
        let sum = self.0 as i64 * (o.1 / common) as i64 + sign * o.0 as i64 * (self.1 / common) as i64;
        let again = common_divisor((sum % common as i64) as i32, common);
        let num = sum / again as i64;
        let num = i32::try_from(num).map_err(|_| Error::new(Hipparchus::NumeratorOverflowAfterMultiply, [num.into()]))?;
        Self::new(num, product(self.1 / common, o.1 / again)?)
    }

    fn negated(self) -> Result<Self, Error> {
        let num = self.0.checked_neg().ok_or_else(|| Error::new(Hipparchus::OverflowInFraction, [self.0.into(), self.1.into()]))?;
        Ok(Self(num, self.1))
    }

    fn times(self, o: Self) -> Result<Self, Error> {
        if self.0 == 0 || o.0 == 0 { return Ok(Self(0, 1)); }
        let (one, other) = (common_divisor(self.0, o.1), common_divisor(o.0, self.1));
        Self::new(product(self.0 / one, o.0 / other)?, product(self.1 / other, o.1 / one)?)
    }
}

/// The name of a unit as messages have it, such as `km**2/s`; None for `n/a` and for units with a factor that is no whole number.
pub(crate) fn in_messages(text: &str) -> Option<String> {
    let terms = Lexer::terms(text, &mut Reading::like_orekit()).ok()?;
    if terms.iter().any(|t| (t.scale - f64::from(t.scale.round_ties_even() as i32)).abs() > 1.0e-12) { return None; }
    let (over, times): (Vec<_>, Vec<_>) = terms.iter().partition(|t| t.power.0 < 0);
    let name = |t: &&Term| {
        let scale = match t.scale.round_ties_even() { 1.0 => String::new(), scale => scale.to_string() };
        let base = if matches!(t.base, "°" | "◦") { "deg" } else { t.base };
        let power = match Fraction(t.power.0.abs(), t.power.1) {
            Fraction::ONE => String::new(),
            Fraction(1, 2) => "**0.5".into(),
            Fraction(3, 2) => "**1.5".into(),
            Fraction(n, 1) => format!("**{n}"),
            Fraction(n, d) => format!("**{n} / {d}"),
        };
        format!("{scale}{base}{power}")
    };
    let times = if times.is_empty() { "1".into() } else { times.iter().map(name).collect::<Vec<_>>().join("*") };
    Some(over.iter().map(name).fold(times, |all, t| format!("{all}/{t}")))
}

/// How many parentheses can be within each other.
const DEEPEST: usize = 1000;

struct Lexer<'a, 'h> { all: &'a str, text: &'a str, last: Option<Token<'a>>, pushed: bool, depth: usize, how: &'h mut Reading }

impl<'a> Lexer<'a, '_> {
    /// The factors of a unit.
    fn terms(text: &'a str, how: &mut Reading) -> Result<Vec<Term<'a>>, Error> {
        let mut lexer = Lexer { all: text, text, last: None, pushed: false, depth: 0, how };
        let terms = lexer.chain()?;
        if lexer.next()?.is_some() { return Err(unknown(text)); }
        Ok(terms)
    }

    /// The next token, None at the end of the text.
    fn next(&mut self) -> Result<Option<Token<'a>>, Error> {
        if std::mem::take(&mut self.pushed) { return Ok(self.last); }
        self.text = self.text.trim_start_matches(is_blank);
        let before = self.last;
        self.last = if self.text.is_empty() { None } else { Some(self.read(before)?) };
        Ok(self.last)
    }

    fn need(&mut self) -> Result<Token<'a>, Error> { self.next()?.ok_or_else(|| unknown(self.all)) }

    /// Moves to the next token if it is `t`.
    fn eat(&mut self, t: Token) -> Result<bool, Error> {
        let found = self.next()? == Some(t);
        self.pushed = !found;
        Ok(found)
    }

    fn read(&mut self, before: Option<Token<'a>>) -> Result<Token<'a>, Error> {
        let text = self.text;
        // Java looks at half of a character beyond U+FFFF, which is no letter
        let inside = |c: char| c < '\u{10000}' && (c.is_lowercase() || c.is_uppercase()) || "°◦′'″\"%#".contains(c);
        let name = &text[..text.find(|c| !inside(c)).unwrap_or(text.len())];
        if !name.is_empty() {
            self.text = &text[name.len()..];
            return Ok(Token::Name(name));
        }
        let Some(first) = text.chars().next() else { return Err(unknown(self.all)) };
        if superscript(first).is_some() && before.is_some_and(|t| t != Token::Power) { return Ok(Token::Power); }
        for (symbols, token) in [("**", Token::Power), ("0.5", Token::Fraction(Fraction(1, 2))), ("1.5", Token::Fraction(Fraction(3, 2)))] {
            if let Some(rest) = text.strip_prefix(symbols) {
                self.text = rest;
                return Ok(token);
            }
        }
        let token = match first {
            '^' => Token::Power,
            '*' | '×' | '.' | '·' => Token::Times,
            '/' | '⁄' => Token::Over,
            '(' => Token::Open,
            ')' => Token::Close,
            '√' => Token::Root,
            '¼' => Token::Fraction(Fraction(1, 4)), '½' => Token::Fraction(Fraction(1, 2)), '¾' => Token::Fraction(Fraction(3, 4)),
            '⅐' => Token::Fraction(Fraction(1, 7)), '⅑' => Token::Fraction(Fraction(1, 9)), '⅒' => Token::Fraction(Fraction(1, 10)),
            '⅓' => Token::Fraction(Fraction(1, 3)), '⅔' => Token::Fraction(Fraction(2, 3)),
            '⅕' => Token::Fraction(Fraction(1, 5)), '⅖' => Token::Fraction(Fraction(2, 5)), '⅗' => Token::Fraction(Fraction(3, 5)), '⅘' => Token::Fraction(Fraction(4, 5)),
            '⅙' => Token::Fraction(Fraction(1, 6)), '⅚' => Token::Fraction(Fraction(5, 6)),
            '⅛' => Token::Fraction(Fraction(1, 8)), '⅜' => Token::Fraction(Fraction(3, 8)), '⅝' => Token::Fraction(Fraction(5, 8)), '⅞' => Token::Fraction(Fraction(7, 8)),
            _ => return self.integer(first),
        };
        self.text = &text[first.len_utf8()..];
        Ok(token)
    }

    /// An integer, all in superscripts or all in usual digits.
    fn integer(&mut self, first: char) -> Result<Token<'a>, Error> {
        let raised = superscript(first).is_some();
        let plain = |c: char| if raised { superscript(c) } else { Some(c) };
        let sign = plain(first).filter(|c| matches!(c, '+' | '-'));
        let digits = if sign.is_some() { &self.text[first.len_utf8()..] } else { self.text };
        let (mut value, mut n, mut large) = (0i32, 0, false);
        for c in digits.chars() {
            let Some(digit) = plain(c).and_then(|c| c.to_digit(10)) else { break };
            large |= value.checked_mul(10).and_then(|v| v.checked_add(digit as i32)).is_none();
            value = value.wrapping_mul(10).wrapping_add(digit as i32);
            n += c.len_utf8();
        }
        if large { self.how.lost(self.how.line() as usize, LARGE)?; }
        self.text = &digits[n..];
        if n == 0 { return Err(unknown(self.all)); }
        Ok(Token::Integer(if sign == Some('-') { value.wrapping_neg() } else { value }))
    }

    fn chain(&mut self) -> Result<Vec<Term<'a>>, Error> {
        let mut chain = self.operand()?;
        loop {
            match self.next()? {
                Some(Token::Times) => chain.extend(self.operand()?),
                Some(Token::Over) => {
                    for t in self.operand()? { chain.push(Term { scale: 1.0 / t.scale, base: t.base, power: t.power.negated()? }); }
                }
                _ => { self.pushed = true; return Ok(chain); }
            }
        }
    }

    fn operand(&mut self) -> Result<Vec<Term<'a>>, Error> {
        let Token::Integer(scale) = self.need()? else {
            self.pushed = true;
            return self.term();
        };
        let after = self.next()?;
        self.pushed = true;
        if matches!(after, None | Some(Token::Times | Token::Over)) { return Ok(vec![Term { scale: scale as f64, base: "1", power: Fraction::ONE }]); }
        let mut terms = self.term()?;
        if scale != 1 { if let Some(first) = terms.first_mut() { first.scale *= scale as f64; } }
        Ok(terms)
    }

    fn term(&mut self) -> Result<Vec<Term<'a>>, Error> {
        let by = if self.eat(Token::Root)? { return raised(self.base()?, Fraction(1, 2)) } else { self.base()? };
        if self.eat(Token::Power)? { raised(by, self.exponent()?) } else { Ok(by) }
    }

    fn exponent(&mut self) -> Result<Fraction, Error> {
        match self.need()? {
            Token::Fraction(f) => Ok(f),
            Token::Integer(n) => Ok(Fraction(n, 1)),
            Token::Open => {
                let Token::Integer(num) = self.need()? else { return Err(unknown(self.all)) };
                let den = if self.eat(Token::Over)? { self.need()? } else { Token::Integer(1) };
                let Token::Integer(den) = den else { return Err(unknown(self.all)) };
                if self.eat(Token::Close)? { Fraction::new(num, den) } else { Err(unknown(self.all)) }
            }
            _ => Err(unknown(self.all)),
        }
    }

    fn base(&mut self) -> Result<Vec<Term<'a>>, Error> {
        match self.need()? {
            Token::Name(base) => Ok(vec![Term { scale: 1.0, base, power: Fraction::ONE }]),
            Token::Open => {
                // more would need more stack than a thread may have; Java ends in an error too, but only after some thousands
                if self.depth == DEEPEST { return Err(Error::refused("more than 1000 parentheses within each other")); }
                self.depth += 1;
                let chain = self.chain()?;
                self.depth -= 1;
                if self.eat(Token::Close)? { Ok(chain) } else { Err(unknown(self.all)) }
            }
            _ => Err(unknown(self.all)),
        }
    }
}

fn raised<'a>(mut terms: Vec<Term<'a>>, by: Fraction) -> Result<Vec<Term<'a>>, Error> {
    if by == Fraction::ONE { return Ok(terms); }
    for t in &mut terms {
        t.scale = match by { Fraction(n, 1) => fast::powi(t.scale, n as i64), Fraction(1, 2) => t.scale.sqrt(), Fraction(n, d) => fast::pow(t.scale, n as f64 / d as f64) };
        t.power = by.times(t.power)?;
    }
    Ok(terms)
}

const SUPERSCRIPTS: [char; 10] = ['⁰', '¹', '²', '³', '⁴', '⁵', '⁶', '⁷', '⁸', '⁹'];

fn superscript(c: char) -> Option<char> {
    match c { '⁺' => Some('+'), '⁻' => Some('-'), _ => char::from_digit(SUPERSCRIPTS.iter().position(|s| *s == c)? as u32, 10) }
}

/// Java's idea of white space: without the blanks that do not break a line.
fn is_blank(c: char) -> bool { c.is_whitespace() && !matches!(c, '\u{a0}' | '\u{2007}' | '\u{202f}' | '\u{85}') || ('\u{1c}'..='\u{1f}').contains(&c) }

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn units_of_a_message() {
        for (text, scale, powers) in [("km", 1.0e3, [0, 1, 0, 0, 0]), ("km**2/s", 1.0e6, [0, 2, -1, 0, 0]), ("km²/s^2", 1.0e6, [0, 2, -2, 0, 0]),
            ("m³/(kg.s)", 1.0, [-1, 3, -1, 0, 0]), ("kg", 1.0, [1, 0, 0, 0, 0]), ("1/d", 1.0 / DAY, [0, 0, -1, 0, 0]), ("Pa", 1.0, [1, -1, -2, 0, 0]),
            ("day", DAY, [0, 0, 1, 0, 0]), ("6 km", 6.0e3, [0, 1, 0, 0, 0]), ("#/yr", 1.0 / (365.25 * DAY), [0, 0, -1, 0, 0]), ("%", 0.01, [0; 5])] {
            let unit = Unit::parse(text).unwrap_or_else(|_| panic!("{text}"));
            assert!((unit.scale / scale - 1.0).abs() < 1.0e-15 && unit.same_dimension(&Unit::new(1.0, powers)), "{text}: {unit:?}");
        }
        assert!(Unit::parse("°/√s").unwrap().same_dimension(&Unit::parse("rad/s^(1/2)").unwrap()));
        let newton = Unit::parse("kN").unwrap();
        assert_eq!((newton.si_name().as_str(), newton.to_the(-1, 2).unwrap().si_name().as_str(), Unit::ONE.si_name().as_str()), ("kg.m.s⁻²", "kg^(-1/2).m^(-1/2).s", "1"));
        assert_eq!(Converter::new(("kN", newton), ("kg.m/s²", Unit::parse("kg.m/s²").unwrap())).unwrap().convert(2.0), 2000.0);
        assert_eq!(Converter::new(("kN", newton), ("1", Unit::ONE)).unwrap_err().to_string(), "units kN and 1 are not compatible");
        assert_eq!(newton.over(&newton).unwrap(), Unit::ONE);
        for text in ["", "kgg", "km/", "/s", "km**", "km^", "é", "(m", "m)", "m^(1/0)", "2 3", "n/a", "m m"] { assert!(Unit::parse(text).is_err(), "{text}"); }
    }
}

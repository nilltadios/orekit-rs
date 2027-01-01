//! The languages of the messages, from the resource files of Orekit and Hipparchus.
use super::Message;

/// A language for which Orekit has translations, though not of all messages.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Language { Catalan, Danish, German, Greek, English, Spanish, French, Galician, Italian, Norwegian, Romanian }

/// How numbers are written in a language.
pub(super) struct Signs { pub group: char, pub point: char, pub minus: char, pub exponent: char }

const ALL: [(Language, &str, &str); 11] = [
    (Language::Catalan, "ca", include_str!("translations/OrekitMessages_ca.utf8")),
    (Language::Danish, "da", include_str!("translations/OrekitMessages_da.utf8")),
    (Language::German, "de", include_str!("translations/OrekitMessages_de.utf8")),
    (Language::Greek, "el", include_str!("translations/OrekitMessages_el.utf8")),
    (Language::English, "en", include_str!("translations/OrekitMessages_en.utf8")),
    (Language::Spanish, "es", include_str!("translations/OrekitMessages_es.utf8")),
    (Language::French, "fr", include_str!("translations/OrekitMessages_fr.utf8")),
    (Language::Galician, "gl", include_str!("translations/OrekitMessages_gl.utf8")),
    (Language::Italian, "it", include_str!("translations/OrekitMessages_it.utf8")),
    (Language::Norwegian, "no", include_str!("translations/OrekitMessages_no.utf8")),
    (Language::Romanian, "ro", include_str!("translations/OrekitMessages_ro.utf8")),
];

/// Hipparchus has only this one.
const HIPPARCHUS_IN_FRENCH: [&str; 5] = [
    include_str!("translations/LocalizedCoreFormats_fr.utf8"),
    include_str!("translations/LocalizedGeometryFormats_fr.utf8"),
    include_str!("translations/LocalizedODEFormats_fr.utf8"),
    include_str!("translations/LocalizedOptimFormats_fr.utf8"),
    include_str!("translations/LocalizedStatFormats_fr.utf8"),
];

impl Language {
    pub fn all() -> [Self; 11] { ALL.map(|l| l.0) }

    /// From the code of ISO 639-1, such as `fr`.
    pub fn from_code(code: &str) -> Option<Self> { ALL.iter().find(|l| l.1 == code).map(|l| l.0) }
    pub fn code(self) -> &'static str { ALL[self as usize].1 }

    /// As Java has them for the language, whatever the country.
    pub(super) fn signs(self) -> Signs {
        let (group, point) = match self { Self::English => (',', '.'), Self::French => ('\u{202f}', ','), Self::Norwegian => ('\u{a0}', ','), _ => ('.', ',') };
        Signs { group, point, minus: if self == Self::Norwegian { '\u{2212}' } else { '-' }, exponent: if self == Self::Greek { 'e' } else { 'E' } }
    }

    /// The text of a message; None if it is not translated.
    pub(super) fn translation(self, message: Message) -> Option<String> {
        let files = match message {
            Message::Orekit(_) => std::slice::from_ref(&ALL[self as usize].2),
            Message::Hipparchus(_) if self == Self::French => &HIPPARCHUS_IN_FRENCH,
            _ => return None,
        };
        files.iter().find_map(|file| find(file, message.name())).filter(|text| !text.is_empty() && !text.to_lowercase().contains("missing translation"))
    }
}

/// The value of a name in a resource file of Java.
fn find(file: &str, name: &str) -> Option<String> {
    let value = file.lines().find_map(|line| line.strip_prefix(name)?.trim_start().strip_prefix('='))?.trim_start();
    let (mut text, mut chars) = (String::new(), value.chars());
    while let Some(c) = chars.next() {
        // the files have no other escapes than \n, \" and \\
        text.push(if c != '\\' { c } else { match chars.next()? { 'n' => '\n', other => other } });
    }
    Some(text)
}

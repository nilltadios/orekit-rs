//! SP3 files in other frames, and what else Orekit makes of them: models of the clocks, and files of the NSGF that call themselves older than they are.
use super::*;
use crate::clocks::{Clock as Model, Offset, Samples};
use crate::frames::{Frame, FullTransform, ItrfVersion, Tree};
use crate::math::Vector3;
use crate::time::Timeline;

/// The name of a realization of ITRF in SP3 files. GCRF is `GCRF` there, and EME2000 `EME2K`; there are no other frames.
pub fn frame_name(version: ItrfVersion) -> String { format!("IGS{:02}", version.year() % 100) }

impl Sp3 {
    /// The file for another frame, which it calls `name`. As Orekit does it, accuracies turn like vectors, so that some become negative, and count as 1 of their unit when they are written.
    pub fn in_frame(&self, tree: &Tree<'_>, from: Frame, to: Frame, name: &str) -> Self {
        let vector = |[x, y, z, _]: [f64; 4]| Vector3::new(x, y, z);
        let satellites = self.satellites.iter().map(|old| {
            let mut new = Satellite { id: old.id.clone(), samples: Vec::with_capacity(old.samples.len()), quality: Vec::with_capacity(old.samples.len()), turned: Vec::with_capacity(old.samples.len()), segments: Vec::new() };
            for (i, sample) in old.samples.iter().enumerate() {
                let change = tree.transform::<FullTransform>(from, to, sample.date);
                let [p, v, _] = change.apply([vector(sample.value), vector(sample.rate), Vector3::ZERO]);
                new.turned.push(self.header.accuracies_of(old, i).map(|[x, y, z]| { let a = change.turn.rotation.apply(Vector3::new(x, y, z)); [a.x, a.y, a.z] }));
                new.add(Sample { date: sample.date, value: [p.x, p.y, p.z, sample.value[3]], rate: [v.x, v.y, v.z, sample.rate[3]] }, old.quality[i], self.interval);
            }
            new
        }).collect();
        Self { frame: name.into(), satellites, interval: self.interval, has_velocity: self.has_velocity, header: self.header.clone() }
    }

    /// The clock of a satellite, interpolated through the `points` nearest samples. `None` without data, or if a stretch without a gap has fewer samples with a clock.
    pub fn clock(&self, satellite: usize, points: usize) -> Option<Model<f64>> {
        let satellite = self.satellites.get(satellite)?;
        let mut spans = Timeline::always(None);
        for range in &satellite.segments {
            let samples = &satellite.samples[range.clone()];
            let known = samples.iter().filter(|s| !s.value[3].is_nan());
            let offsets = known.map(|s| Offset { at: s.date.into(), bias: s.value[3], rate: if self.has_velocity { s.rate[3] } else { f64::NAN }, acceleration: f64::NAN }).collect();
            spans.between(samples[0].date, samples[samples.len() - 1].date, Some(Model::Sampled(Samples::new(offsets, points)?)));
        }
        Some(Model::Aggregated(spans.into_spans()))
    }
}

/// What Orekit's `NsgfV00Filter` makes of a file with this name: those of the NSGF in version c whose names have `v00` have more columns than they should, and are read as version d.
/// `None` for all other names.
pub fn nsgf_v00(name: &str, text: &str) -> Option<(String, String)> {
    // `.*nsgf\.orb\.[^.]+\.v00\.sp3`
    let rest = name.strip_suffix(".v00.sp3")?;
    let (before, middle) = rest.rsplit_once('.')?;
    if middle.is_empty() || !before.ends_with("nsgf.orb") || before.contains(['\n', '\r']) { return None; }
    let lines: Vec<&str> = text.lines().collect();
    let mut out = String::with_capacity(text.len());
    for (i, line) in lines.iter().enumerate() {
        match line.strip_prefix("#c").filter(|_| i == 0) { Some(rest) => { out.push_str("#d"); out.push_str(rest); } None => out.push_str(line) }
        out.push('\n');
    }
    Some((name.replace("v00", "v70"), out))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_of_frames() { assert_eq!([ItrfVersion::I1989, ItrfVersion::I2000, ItrfVersion::I2014].map(frame_name), ["IGS89", "IGS00", "IGS14"]); }
}

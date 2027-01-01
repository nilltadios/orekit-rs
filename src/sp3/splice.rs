//! Joins SP3 files that follow each other, as Orekit's `SP3.splice`.
use super::*;

impl Sp3 {
    /// The files in the order of their first dates as one, with the header of the first one, the lowest accuracies, and the satellites that
    /// are in all of them. As Orekit does it, of the satellites missing from a file only the first one is left out, the last satellite that two files share
    /// decides whether the last date of the earlier one is dropped as given twice, that is then done for each stretch without a gap, and
    /// of files with the same first date only one counts. Fails if the headers do not match, if a satellite of two
    /// files has no data in one, and, unlike Orekit, if dates of a satellite would not increase.
    pub fn splice(files: &[&Self]) -> Result<Self, Error> {
        let mut sorted: Vec<&Self> = files.to_vec();
        sorted.sort_by_key(|f| f.header.first);
        sorted.dedup_by_key(|f| f.header.first);
        let first = *sorted.first().ok_or_else(|| Error::unchecked("no files"))?;
        let mut common: Vec<&str> = first.satellites.iter().map(|s| s.id.as_str()).collect();
        for file in &sorted {
            if let Some(i) = common.iter().position(|id| file.satellite(id).is_none()) { common.remove(i); }
        }
        let accuracy = |id: &&str| sorted.iter().map(|f| f.satellites.iter().position(|s| s.id == *id).map_or(NO_SATELLITE, |i| f.header.accuracies.get(i).copied().unwrap_or(UNKNOWN)))
            .reduce(|a, b| if a == NO_SATELLITE || b == NO_SATELLITE { NO_SATELLITE } else { a.max(b) }).unwrap_or(UNKNOWN);
        let mut all = Self {
            frame: first.frame.clone(), interval: first.interval, has_velocity: first.has_velocity,
            satellites: common.iter().map(|id| Satellite { id: id.to_string(), samples: Vec::new(), quality: Vec::new(), turned: Vec::new(), segments: Vec::new() }).collect(),
            header: Header { accuracies: common.iter().map(accuracy).collect(), epochs: 0, more_bases: Vec::new(), ..first.header.clone() },
        };
        for (i, file) in sorted.iter().enumerate() {
            all.header.epochs += file.header.epochs;
            let drop = match sorted.get(i + 1) { Some(next) => next.overlaps(file)?, None => false };
            all.header.epochs -= drop as usize;
            all.append(file, drop as usize)?;
        }
        Ok(all)
    }

    fn satellite(&self, id: &str) -> Option<&Satellite> { self.satellites.iter().find(|s| s.id == id) }

    /// Whether the earlier file ends with the first date of this one; an error if they cannot be joined.
    fn overlaps(&self, earlier: &Self) -> Result<bool, Error> {
        let (a, b) = (&self.header, &earlier.header);
        if a.kind != b.kind || a.time_system != b.time_system || a.orbit_type() != b.orbit_type() || self.frame != earlier.frame || a.data_used != b.data_used || a.agency != b.agency {
            return Err(Error::new(Orekit::Sp3IncompatibleFileMetadata, []));
        }
        let mut overlap = false;
        for before in &earlier.satellites {
            let Some(after) = self.satellite(&before.id) else { continue };
            if self.has_velocity != earlier.has_velocity { return Err(Error::new(Orekit::Sp3IncompatibleSatelliteMedatada, [before.id.as_str().into()])); }
            let (Some((start, _)), Some((_, stop))) = (after.span(), before.span()) else { return Err(Error::unchecked(format!("no data for satellite {} in one of the files", before.id))) };
            overlap = start.since(stop) < 0.001 * self.interval;
        }
        Ok(overlap)
    }

    /// Adds the data of a file without the last `drop` points of each stretch.
    fn append(&mut self, file: &Self, drop: usize) -> Result<(), Error> {
        let mut places = Vec::with_capacity(1 + file.header.more_bases.len());
        for bases in std::iter::once(&file.header.bases).chain(&file.header.more_bases) {
            let known = &mut self.header.more_bases;
            let place = if *bases == self.header.bases { 0 } else { 1 + known.iter().position(|b| b == bases).unwrap_or_else(|| { known.push(*bases); known.len() - 1 }) };
            places.push(u8::try_from(place).map_err(|_| Error::refused("too many different bases of accuracies"))?);
        }
        for satellite in &mut self.satellites {
            let Some(from) = file.satellite(&satellite.id) else { continue };
            for i in from.segments.iter().flat_map(|s| s.start..s.end - drop) {
                let (sample, quality) = (from.samples[i].clone(), from.quality[i]);
                if satellite.samples.last().is_some_and(|s| s.date >= sample.date) { return Err(Error::refused(format!("dates of satellite {} are in more than one file", satellite.id))); }
                satellite.add(sample, Quality { bases: places[quality.bases as usize], ..quality }, self.interval);
                if !from.turned.is_empty() || !satellite.turned.is_empty() {
                    let known = (satellite.turned.len()..satellite.samples.len() - 1).map(|k| self.header.accuracies_of(satellite, k)).collect::<Vec<_>>();
                    satellite.turned.extend(known);
                    satellite.turned.push(file.header.accuracies_of(from, i));
                }
            }
        }
        Ok(())
    }
}

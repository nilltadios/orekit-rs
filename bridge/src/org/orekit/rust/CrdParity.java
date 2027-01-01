package org.orekit.rust;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.stream.*;
import org.orekit.data.DataSource;
import org.orekit.files.ilrs.*;
import org.orekit.files.ilrs.CRD.*;
import org.orekit.files.ilrs.CRDConfiguration.*;
import org.orekit.time.*;

/** Compares laser ranging data read by Rust, and its records written again, with those of Orekit's CRDParser, bit for bit: the files of Orekit's tests, and many with other numbers, missing values and lines left out or repeated. */
public final class CrdParity {
    /** A line for each record. */
    static final class Lines {
        final StringBuilder all = new StringBuilder();
        void add(String name, Object... values) {
            all.append('\n').append(name);
            for (Object v : values) {
                if (v instanceof AbsoluteDate d) all.append('|').append(d.getSeconds()).append('|').append(d.getAttoSeconds());
                else if (v instanceof Double x) all.append('|').append(x.isNaN() ? "NaN" : Long.toHexString(Double.doubleToRawLongBits(x)));
                else if (v instanceof String[] s) all.append('|').append(String.join(",", s));
                else if (v instanceof List<?> s) all.append('|').append(s.stream().map(Object::toString).collect(Collectors.joining(",")));
                else all.append('|').append(v);
            }
        }
    }

    static String orekit(byte[] file, List<AbsoluteDate> dates) throws IOException {
        CRD crd = new CRDParser(TimeScalesFactory.getUTC()).parse(new DataSource("file", () -> new ByteArrayInputStream(file)));
        Lines l = new Lines();
        for (String c : crd.getComments()) l.add("comment", c);
        for (CRDDataBlock b : crd.getDataBlocks()) {
            CRDHeader h = b.getHeader();
            var made = h.getProductionEpoch();
            l.add("station", h.getVersion(), made.getYear(), made.getMonth(), made.getDay(), h.getProductionHour(), h.getStationName(), h.getSystemIdentifier(), h.getSystemNumber(), h.getSystemOccupancy(),
                h.getEpochIdentifier(), h.getStationNetword());
            l.add("target", h.getName(), h.getIlrsSatelliteId(), h.getSic(), h.getNoradId(), h.getSpacecraftEpochTimeScale(), h.getTargetClass(), h.getTargetLocation());
            l.add("session", h.getDataType(), h.getStartEpoch(), h.getEndEpoch(), h.getDataReleaseFlag(), h.isTroposphericRefractionApplied(), h.isCenterOfMassCorrectionApplied(),
                h.isReceiveAmplitudeCorrectionApplied(), h.isStationSystemDelayApplied(), h.isTransponderDelayApplied(), h.getRangeType().getIndicator(), h.getQualityIndicator());
            if (h.getPredictionProvider() != null) l.add("prediction", h.getPredictionType(), h.getYearOfCentury(), h.getDateAndTime(), h.getPredictionProvider(), h.getSequenceNumber());
            for (var record : new TreeMap<>(b.getConfigurationRecords().getConfigurationRecordMap()).values()) {
                String id = record.getConfigurationId();
                switch (record) {
                    case SystemConfiguration c -> l.add("configuration", 0, id, c.getWavelength(), c.getComponents());
                    case LaserConfiguration c -> l.add("configuration", 1, id, c.getLaserType(), c.getPrimaryWavelength(), c.getNominalFireRate(), c.getPulseEnergy(), c.getPulseWidth(), c.getBeamDivergence(), c.getPulseInOutgoingSemiTrain());
                    case DetectorConfiguration c -> l.add("configuration", 2, id, c.getDetectorType(), c.getApplicableWavelength(), c.getQuantumEfficiency(), c.getAppliedVoltage(), c.getDarkCount(), c.getOutputPulseType(),
                        c.getOutputPulseWidth(), c.getSpectralFilter(), c.getTransmissionOfSpectralFilter(), c.getSpatialFilter(), c.getExternalSignalProcessing(), c.getAmplifierGain(), c.getAmplifierBandwidth(), c.getAmplifierInUse());
                    case TimingSystemConfiguration c -> l.add("configuration", 3, id, c.getTimeSource(), c.getFrequencySource(), c.getTimer(), c.getTimerSerialNumber(), c.getEpochDelayCorrection());
                    case TransponderConfiguration c -> l.add("configuration", 4, id, c.getStationUTCOffset(), c.getStationOscDrift(), c.getTranspUTCOffset(), c.getTranspOscDrift(), c.getTranspClkRefTime(),
                        c.getStationClockAndDriftApplied(), c.getSpacecraftClockAndDriftApplied(), c.isSpacecraftTimeSimplified() ? 1 : 0);
                    case SoftwareConfiguration c -> l.add("configuration", 5, id, c.getTrackingSoftwares(), c.getTrackingSoftwareVersions(), c.getProcessingSoftwares(), c.getProcessingSoftwareVersions());
                    case MeteorologicalConfiguration c -> l.add("configuration", 6, id, c.getPressSensorManufacturer(), c.getPressSensorModel(), c.getPressSensorSerialNumber(), c.getTempSensorManufacturer(), c.getTempSensorModel(),
                        c.getTempSensorSerialNumber(), c.getHumiSensorManufacturer(), c.getHumiSensorModel(), c.getHumiSensorSerialNumber());
                    case CalibrationTargetConfiguration c -> l.add("configuration", 7, id, c.getTargetName(), c.getSurveyedTargetDistance(), c.getSurveyError(), c.getSumOfAllConstantDelays(), c.getPulseEnergy(),
                        c.getProcessingSoftwareName(), c.getProcessingSoftwareVersion());
                    default -> throw new IllegalStateException();
                }
            }
            for (var r : b.getRangeData()) {
                double wavelength = b.getConfigurationRecords().getConfigurationRecord(r.getSystemConfigurationId()) instanceof SystemConfiguration ? b.getWavelength(r) : Double.NaN;
                Object[] first = {r.getDate(), r.getTimeOfFlight(), r.getEpochEvent(), r.getSystemConfigurationId(), wavelength};
                Object[] more = r instanceof FrRangeMeasurement f ? new Object[] {f.getFilterFlag(), f.getDetectorChannel(), f.getStopNumber(), f.getReceiveAmplitude(), f.getTransmitAmplitude()}
                    : r instanceof NptRangeMeasurement n ? new Object[] {n.getWindowLength(), n.getNumberOfRawRanges(), n.getBinRms(), n.getBinSkew(), n.getBinKurtosis(), n.getBinPeakMinusMean(), n.getReturnRate(), n.getDetectorChannel(), n.getSnr()} : null;
                l.add("range", Stream.of(first, more).flatMap(Stream::of).toArray());
            }
            for (var s : b.getRangeSupplementData()) l.add("supplement", s.getDate(), s.getSystemConfigurationId(), s.getTroposphericRefractionCorrection(), s.getCenterOfMassCorrection(), s.getNdFilterValue(), s.getTimeBiasApplied(), s.getRangeRate());
            var weather = b.getMeteoData().getData();
            for (var w : weather) l.add("weather", w.getDate(), w.getPressure(), w.getTemperature(), w.getHumidity(), w.getOriginOfValues());
            if (!weather.isEmpty()) for (var d : dates) { var w = b.getMeteoData().getMeteo(d); l.add("weather", w.getDate(), w.getPressure(), w.getTemperature(), w.getHumidity(), w.getOriginOfValues()); }
            for (var a : b.getAnglesData()) l.add("angles", a.getDate(), a.getAzimuth(), a.getElevation(), a.getDirectionFlag(), a.getOriginIndicator(), a.isRefractionCorrected(), a.getAzimuthRate(), a.getElevationRate());
            for (var c : b.getCalibrationData()) calibration(l, "calibration", c);
            for (var c : b.getCalibrationDetailData()) calibration(l, "detail", c);
            for (var s : b.getSessionStatisticsData()) l.add("statistics", s.getSystemConfigurationId(), s.getRms(), s.getSkewness(), s.getKurtosis(), s.getPeakMinusMean(), s.getDataQulityIndicator());
            var all = b.getConfigurationRecords();
            for (String id : Stream.concat(Stream.of((String) null), new TreeSet<>(all.getSystemConfigurationIds()).stream().filter(k -> all.getConfigurationRecord(k) instanceof SystemConfiguration)).toList()) {
                SystemConfiguration s = all.getSystemRecord(id);
                if (s == null) continue;
                List<Object> of = new ArrayList<>(List.of(s.getConfigurationId()));
                for (var c : id == null
                    ? Arrays.asList(all.getLaserRecord(), all.getDetectorRecord(), all.getTimingRecord(), all.getTransponderRecord(), all.getSoftwareRecord(), all.getMeteorologicalRecord(), all.getCalibrationTargetRecord())
                    : Arrays.asList(all.getLaserRecord(s), all.getDetectorRecord(s), all.getTimingRecord(s), all.getTransponderRecord(s), all.getSoftwareRecord(s), all.getMeteorologicalRecord(s), all.getCalibrationTargetRecord(s)))
                    of.add(c == null ? "" : c.getConfigurationId());
                SessionStatistics statistics = id == null ? b.getSessionStatisticsRecord() : b.getSessionStatisticsRecord(id.toUpperCase(Locale.ROOT));
                if (statistics != null) of.addAll(List.of(statistics.getRms(), statistics.getSkewness(), statistics.getKurtosis(), statistics.getPeakMinusMean()));
                var calibrations = id == null ? b.getCalibrationRecords() : b.getCalibrationRecords(id);
                if (calibrations != null) for (var c : calibrations) of.add(c.getDate());
                of.add("");
                var details = id == null ? b.getCalibrationDetailRecords() : b.getCalibrationDetailRecords(id);
                if (details != null) for (var c : details) of.add(c.getDate());
                of.add("");
                l.add("system", of.toArray());
            }
            for (String s : records(b)) l.add("record", s);
        }
        return l.all.toString();
    }

    /** The records as Orekit writes them. */
    static List<String> records(CRDDataBlock b) {
        CRDHeader h = b.getHeader();
        List<String> all = new ArrayList<>(List.of(h.getH1CrdString(), h.getH2CrdString(), h.getH3CrdString(), h.getH4CrdString()));
        if (h.getPredictionProvider() != null) all.add(h.getH5CrdString());
        new TreeMap<>(b.getConfigurationRecords().getConfigurationRecordMap()).values().stream().map(c -> c.toCrdString()).sorted(Comparator.comparing(c -> c.substring(0, 2))).forEach(all::add);
        b.getRangeData().forEach(r -> all.add(r.toCrdString()));
        b.getRangeSupplementData().forEach(r -> all.add(r.toCrdString()));
        b.getMeteoData().getData().forEach(r -> all.add(r.toCrdString()));
        b.getAnglesData().forEach(r -> all.add(r.toCrdString()));
        b.getCalibrationData().forEach(r -> all.add(r.toCrdString()));
        b.getCalibrationDetailData().forEach(r -> all.add(r.toCrdString()));
        b.getSessionStatisticsData().forEach(r -> all.add(r.toCrdString()));
        return all;
    }

    static void calibration(Lines l, String name, Calibration c) {
        l.add(name, c.getDate(), c.getTypeOfData(), c.getSystemConfigurationId(), c.getNumberOfPointsRecorded(), c.getNumberOfPointsUsed(), c.getOneWayDistance(), c.getSystemDelay(), c.getDelayShift(), c.getRms(), c.getSkew(),
            c.getKurtosis(), c.getPeakMinusMean(), c.getTypeIndicator(), c.getShiftTypeIndicator(), c.getDetectorChannel(), c.getSpan(), c.getReturnRate());
    }

    /** The same file with other digits here and there, values that are missing or -1, and data lines left out or repeated. */
    static String changed(SplittableRandom r, List<String> lines) {
        StringBuilder out = new StringBuilder();
        int passes = (int) lines.stream().filter(l -> l.matches("(?i)H4 .*")).count();
        for (String line : lines) {
            boolean data = !line.isEmpty() && Character.isDigit(line.charAt(0)) && !line.startsWith("00");
            int times = data && r.nextInt(10) == 0 ? r.nextInt(3) : 1;
            for (int k = 0; k < times; k++) {
                char[] c = line.toCharArray();
                // the first number of a data line is the time, which must stay below a day
                for (int i = data ? line.indexOf(' ', 4) + 1 : 3; i < c.length; i++) if (Character.isDigit(c[i]) && r.nextInt(data ? 4 : 1000) == 0) c[i] = (char) ('0' + r.nextInt(10));
                String text = new String(c);
                if (data && r.nextInt(4 * lines.size()) < 10) text = text.replaceFirst(" \\S+(?=( \\S+){" + r.nextInt(8) + "}\\s*$)", new String[] {" na", " -na", " -1"}[r.nextInt(3)]);
                // whether the time of a transponder is simplified, which only 1 means
                if (line.regionMatches(true, 0, "C4", 0, 2) && r.nextInt(4) == 0) text = text.replaceFirst("\\S+\\s*$", "2");
                // a pass that starts and ends in the minutes around a leap second
                if (line.matches("(?i)H4 .*") && r.nextInt(4 * passes) < 2) {
                    String[] f = text.trim().split("\\s+");
                    for (int at : new int[] {2, 8}) if (f.length > 14) {
                        var t = java.time.LocalDateTime.of(List.of(1999, 2006, 2017).get(r.nextInt(3)), 1, 1, 0, 0).plusMinutes(r.nextInt(-2, 1));
                        String[] now = String.format("%04d %02d %02d %02d %02d %02d", t.getYear(), t.getMonthValue(), t.getDayOfMonth(), t.getHour(), t.getMinute(),
                            r.nextInt(3) == 0 ? r.nextInt(58, t.getHour() == 23 && t.getMinute() == 59 ? 61 : 60) : r.nextInt(60)).split(" ");
                        System.arraycopy(now, 0, f, at, 6);
                        text = String.format("%s %2s ", f[0], f[1]) + String.join(" ", Arrays.copyOfRange(f, 2, 14)) + "  " + String.join(" ", Arrays.copyOfRange(f, 14, f.length));
                    }
                }
                // a name with a comma, and a time that is written as the next midnight
                if (line.startsWith("C") && r.nextInt(8) == 0) text += ",x";
                if (data && r.nextInt(8 * lines.size()) < 10) text = text.replaceFirst("(?<=^\\d\\d )\\S+", "86399.9996");
                out.append(text).append('\n');
            }
        }
        return out.toString();
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 1000;
        Path data = Setup.orekitData(), folder = Path.of(System.getProperty("orekit.repo"), "src/test/resources/ilrs");
        SplittableRandom r = Seeds.random(1);
        long failures = 0;
        try (RustContext ctx = new RustContext(data); var files = Files.list(folder)) {
            for (Path path : files.filter(p -> !p.getFileName().toString().contains("cpf")).sorted().toList()) {
                List<String> lines = Files.readAllLines(path);
                long values = 0, bad = 0;
                int both = 0, refused = 0;
                for (int i = 0; i <= n; i++) {
                    byte[] file = (i == 0 ? String.join("\n", lines) + "\n" : changed(r, lines)).getBytes(StandardCharsets.UTF_8);
                    String java = null, rust = null, why = "";
                    Exception thrown = null;
                    List<AbsoluteDate> dates = List.of();
                    try {
                        var weather = new CRDParser(TimeScalesFactory.getUTC()).parse(new DataSource("file", () -> new ByteArrayInputStream(file))).getDataBlocks().stream().flatMap(b -> b.getMeteoData().getData().stream()).toList();
                        // at some records, and before, between and after them
                        if (!weather.isEmpty()) dates = r.ints(6, 0, weather.size()).mapToObj(k -> weather.get(k).getDate().shiftedBy(r.nextInt(3) == 0 ? 0 : 400 * (r.nextDouble() - 0.5))).toList();
                        java = orekit(file, dates);
                    } catch (RuntimeException | IOException e) { thrown = e; }
                    try { rust = RustCrd.text(ctx, file, dates); } catch (IOException e) { why = e.getMessage(); }
                    if (rust == null) {
                        if (java == null) {
                            refused++;
                            String difference = RustErrors.difference(thrown, ctx, "file", true);
                            if (difference != null && bad++ < 3) System.out.println("  " + path.getFileName() + " " + i + ": " + difference);
                            continue;
                        }
                        if (bad++ < 3) System.out.println("  only Rust refuses " + path.getFileName() + " " + i + ": " + why);
                        continue;
                    }
                    both++;
                    if (java == null) { if (bad++ < 3) System.out.println("  only Orekit refuses " + path.getFileName() + " " + i); continue; }
                    String[] a = java.split("[|\n]", -1), b = rust.split("[|\n]", -1);
                    values += a.length;
                    if (java.equals(rust)) continue;
                    bad++;
                    int k = 0;
                    while (k < Math.min(a.length, b.length) && a[k].equals(b[k])) k++;
                    if (bad < 4) System.out.printf("  %s %d, value %d after %s: Orekit %s, Rust %s%n", path.getFileName(), i, k, Arrays.toString(Arrays.copyOfRange(a, Math.max(0, k - 4), k)), k < a.length ? a[k] : "", k < b.length ? b[k] : "");
                }
                failures += bad;
                System.out.printf("%-4s %s: %d files, %,d values, %d files differ (%d refused by both)%n", bad == 0 ? "PASS" : "FAIL", path.getFileName(), both, values, bad, refused);
            }
        }
        System.out.println(RustErrors.compared());
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}

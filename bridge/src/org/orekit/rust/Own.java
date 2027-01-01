package org.orekit.rust;

import java.util.*;
import java.util.function.*;
import org.orekit.gnss.*;
import org.orekit.time.*;

/** Types of observations, time scales and time systems of a program, for the comparisons: the functions for Orekit, and the same for Rust. */
record Own(Map<String, ObservationType> types, Map<SatelliteSystem, TimeScale> scales, Map<String, TimeSystem> systems) {
    /** Letters of satellite systems, some of them known to the format. */
    static final List<Character> LETTERS = List.of('K', 'X', 'B', 'A', 'G', 'R', 'Z');
    static final List<SignalCode> CODES = List.of(SignalCode.C, SignalCode.X, SignalCode.CODELESS);
    static final TimeScales SCALES = TimeScalesFactory.getTimeScales();

    record Signal(String getName, SatelliteSystem getSatelliteSystem, double getRatio) implements GnssSignal {
        @Override public double getFrequency() { return getRatio * F0; }
        // signals are compared by identity
        @Override public boolean equals(Object o) { return this == o; }
        @Override public int hashCode() { return System.identityHashCode(this); }
    }

    record Type(String getName, MeasurementType getMeasurementType, SignalCode getSignalCode, Map<SatelliteSystem, GnssSignal> signals) implements ObservationType {
        @Override public GnssSignal getSignal(SatelliteSystem system) { return signals.get(system); }
        @Override public String toString() { return getName; }
    }

    record Time(String getKey, TimeScale scale) implements TimeSystem {
        @Override public String getTwoLettersCode() { return null; }
        @Override public String getOneLetterCode() { return null; }
        @Override public TimeScale getTimeScale(TimeScales scales) { return scale; }
    }

    private static <T> T found(T t, String name) { if (t == null) throw new IllegalArgumentException("no " + name); return t; }
    Function<String, ObservationType> typeBuilder() { return name -> found(types.get(name), name); }
    BiFunction<SatelliteSystem, TimeScales, TimeScale> scaleBuilder() { return (system, known) -> scales.get(system); }
    /** Without a system of that name, what Orekit's own function says. */
    Function<String, TimeSystem> systemBuilder() { return name -> Optional.ofNullable(systems.get(name)).orElseThrow(() -> new org.orekit.errors.OrekitException(org.orekit.errors.OrekitMessages.UNKNOWN_TIME_SYSTEM, name)); }
    RustGnssFiles.Definitions rust() { return new RustGnssFiles.Definitions(types, scales, systems, SCALES); }

    private static <T> T pick(SplittableRandom r, List<T> list) { return list.get(r.nextInt(list.size())); }

    static TimeScale scale(SplittableRandom r) {
        return switch (r.nextInt(7)) {
            case 0 -> SCALES.getUTC();
            case 1 -> SCALES.getGLONASS();
            case 2 -> SCALES.getGPS();
            case 3 -> SCALES.getBDT();
            default -> new ConstantOffsetTimeScale(pick(r, List.of("", "OWN", "OWNTIME8", "OWNTIME9+")), new TimeOffset(r.nextLong(-100, 100), r.nextInt(3) == 0 ? 0 : r.nextLong(1_000_000_000_000_000_000L)));
        };
    }

    /** Names in the file of the types for a letter: with three characters, or two for old files. */
    List<String> names(boolean old) { return types.keySet().stream().filter(n -> old == n.length() < 3).toList(); }

    static Own random(SplittableRandom r) {
        List<GnssSignal> signals = new ArrayList<>();
        Map<SatelliteSystem, List<GnssSignal>> of = new EnumMap<>(SatelliteSystem.class);
        for (char letter : LETTERS) {
            SatelliteSystem system = SatelliteSystem.parseSatelliteSystem("" + letter);
            for (int i = 0; i < 3; i++) {
                GnssSignal s = new Signal(String.format("%c%02d", letter, 50 + i), system, r.nextInt(3) == 0 ? r.nextInt(2, 400) / 2.0 : r.nextInt(3) == 0 ? r.nextDouble(0.1, 200) : r.nextInt(1, 200));
                signals.add(s);
                of.computeIfAbsent(system, k -> new ArrayList<>()).add(s);
            }
        }
        Map<String, ObservationType> types = new LinkedHashMap<>();
        for (boolean old : new boolean[] {false, true}) for (int i = 0; i < 12; i++) {
            String file = old ? "" + "CLXY".charAt(r.nextInt(4)) + r.nextInt(10) : "" + "CLXDS1".charAt(r.nextInt(6)) + r.nextInt(10) + "CXQ".charAt(r.nextInt(3));
            if (types.containsKey(file)) continue;
            if (r.nextInt(6) == 0) { types.put(file, PredefinedObservationType.valueOf(old ? "L1" : pick(r, List.of("C1C", "L1C", "L2C", "C2X", "S1C")))); continue; }
            // now and then another name than in the file, or that of another type, which the port refuses if a file has both
            List<String> before = types.values().stream().filter(t -> t instanceof Type).map(ObservationType::getName).toList();
            String name = r.nextInt(25) == 0 && !before.isEmpty() ? pick(r, before) : r.nextInt(4) == 0 ? "" + (char) ('T' + (old ? 1 : 0)) + (char) ('A' + i) : file;
            Map<SatelliteSystem, GnssSignal> all = new EnumMap<>(SatelliteSystem.class);
            of.forEach((system, list) -> { if (r.nextInt(60) > 0) all.put(system, pick(r, list)); });
            if (Arrays.stream(PredefinedObservationType.values()).anyMatch(t -> t.getName().equals(name))) types.put(file, PredefinedObservationType.valueOf(name));
            else types.put(file, new Type(name, r.nextInt(8) == 0 ? pick(r, List.of(MeasurementType.values())) : r.nextBoolean() ? MeasurementType.CARRIER_PHASE : MeasurementType.PSEUDO_RANGE, pick(r, CODES), all));
        }
        Map<SatelliteSystem, TimeScale> scales = new EnumMap<>(SatelliteSystem.class);
        for (char letter : LETTERS) if (r.nextInt(5) > 0) scales.put(SatelliteSystem.parseSatelliteSystem("" + letter), scale(r));
        // it is asked for when writing a file of several systems, but not when reading one
        if (r.nextInt(5) > 0) scales.put(SatelliteSystem.MIXED, scale(r));
        Map<String, TimeSystem> systems = new LinkedHashMap<>();
        for (String name : List.of("GPS", "PYR", "X", "")) if (r.nextInt(5) > 0) systems.put(name, new Time(pick(r, List.of("GPS", name, "OWN", "LONGER")), scale(r)));
        return new Own(types, scales, systems);
    }

    /** The types of the format with other signals and frequencies, and for some of them other names. */
    static Own like(SplittableRandom r) {
        Map<GnssSignal, GnssSignal> signals = new HashMap<>();
        Map<String, ObservationType> types = new LinkedHashMap<>();
        for (PredefinedObservationType t : PredefinedObservationType.values()) {
            Map<SatelliteSystem, GnssSignal> all = new EnumMap<>(SatelliteSystem.class);
            for (SatelliteSystem system : SatelliteSystem.values()) {
                GnssSignal s = t.getSignal(system);
                if (s != null) all.put(system, signals.computeIfAbsent(s, k -> new Signal("Q" + (10 + signals.size()), system, k.getRatio() + r.nextInt(-9, 10))));
            }
            String name = r.nextInt(3) == 0 ? "" + t.getName().charAt(t.getName().length() - 1) + (types.size() + 10 > 99 ? "" + (char) ('A' + types.size() % 26) + Character.forDigit(types.size() / 26, 36) : types.size() + 10) : t.getName();
            types.put(t.getName(), new Type(name, t.getMeasurementType(), t.getSignalCode(), all));
        }
        return new Own(types, Map.of(), Map.of());
    }

    /** A signal by its name. */
    static GnssSignal signal(Own own, String name) {
        if (own == null) return PredefinedGnssSignal.valueOf(name);
        return own.types.values().stream().flatMap(t -> Arrays.stream(SatelliteSystem.values()).map(t::getSignal)).filter(s -> s != null && s.getName().equals(name)).findFirst().orElseThrow();
    }
}

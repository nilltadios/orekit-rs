package org.orekit.rust;

import java.lang.foreign.MemorySegment;
import java.util.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.bodies.*;
import org.orekit.estimation.measurements.*;
import org.orekit.estimation.measurements.gnss.*;
import org.orekit.frames.*;
import org.orekit.models.earth.displacement.StationDisplacement;
import org.orekit.orbits.CartesianOrbit;
import org.orekit.rust.RustEstimation.Observation;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.time.*;
import org.orekit.time.clocks.ClockModel;
import org.orekit.utils.*;
import org.orekit.utils.drivers.*;

import static org.orekit.rust.MeasurementParity.GCRF;

/**
 * Satellites, stations and satellites on known orbits with random clock models, some of them in common, for both sides: what a comparison does with Orekit's drivers is written down for {@link RustNamed}. The same seed gives the same ones again, with new drivers.
 */
final class NamedWorld {
    /** What is to be drawn: how many satellites are looked for, where the stations are and what moves them, and the known orbits. */
    record Plan(OneAxisEllipsoid earth, int satellites, List<GeodeticPoint> points, List<List<Moving>> moves, List<CartesianOrbit> known) { }

    /** Which parameter something is among those of {@link #participants}, or of {@link #more} for a participant of -1. */
    record Place(int participant, int place) { }

    private final SplittableRandom r;
    final Plan plan;
    final ClockParametersParity clocks;
    final List<MeasurementParticipant> participants = new ArrayList<>();
    final List<ParameterDriver> more = new ArrayList<>();
    final AmbiguityCache ambiguities = new AmbiguityCache();
    private final List<long[]> who = new ArrayList<>(), others = new ArrayList<>(), changes = new ArrayList<>(), measured = new ArrayList<>();
    private final List<Seen> seen = new ArrayList<>();

    /** @param clocks makes the clock models from the same random numbers */
    NamedWorld(SplittableRandom r, ParametersParity.Kinds kinds, Plan plan, java.util.function.Consumer<ClockParametersParity> about) {
        this.r = r;
        this.plan = plan;
        clocks = new ClockParametersParity(r, kinds);
        about.accept(clocks);
        for (int k = 0; k < plan.satellites; k++) {
            int number = k;
            String name = r.nextInt(4) == 0 ? "GSAT" + k : null;
            ClockModel own = add(kinds, name == null ? RustEvents.code(0, k, false) : RustEvents.code(0, k, true, name));
            participants.add(own != null ? new ObservableSatellite(number, name, own) : new ObservableSatellite(number, name));
        }
        for (int k = 0; k < plan.points.size(); k++) {
            List<Moving> moves = plan.moves.get(k);
            String name = "station " + k;
            ClockModel own = add(kinds, RustEvents.code(moves == null ? 1 : 2, name));
            TopocentricFrame frame = new TopocentricFrame(plan.earth, plan.points.get(k), name);
            StationDisplacement[] all = moves == null ? null : moves.stream().map(Moving::java).toArray(StationDisplacement[]::new);
            participants.add(moves == null ? own != null ? new GroundStation(frame, own) : new GroundStation(frame)
                : own != null ? new EarthBasedStation(frame, Moving.turning(), own, all) : new EarthBasedStation(frame, Moving.turning(), all));
        }
        for (int k = 0; k < plan.known.size(); k++) {
            // for Rust a satellite with this name
            ClockModel own = add(kinds, RustEvents.code(0, k, true, "other " + k));
            participants.add(own != null ? new ObserverSatellite("other " + k, plan.known.get(k), own) : new ObserverSatellite("other " + k, plan.known.get(k)));
        }
    }

    /** Writes who comes next. Gives their clock, or null for the usual one. */
    private ClockModel add(ParametersParity.Kinds kinds, long[] what) {
        boolean own = r.nextInt(3) > 0;
        who.add(what);
        who.add(RustEvents.code(own));
        if (!own) { kinds.count("the usual clock"); return null; }
        clocks.code.clear();
        ClockModel clock;
        if (!clocks.made.isEmpty() && r.nextInt(4) == 0) {
            int k = r.nextInt(clocks.made.size());
            clocks.write(8, k);
            clock = clocks.made.get(k);
            kinds.count("a clock of several");
        } else clock = clocks.any(1);
        who.addAll(clocks.code);
        return clock;
    }

    int station(int k) { return plan.satellites + k; }
    int known(int k) { return plan.satellites + plan.points.size() + k; }

    /** All parameters of those who take part, each once, with their places. Those that only Rust has are left out. */
    Map<ParameterDriver, Place> all() {
        Map<ParameterDriver, Place> all = new IdentityHashMap<>();
        for (int i = 0; i < participants.size(); i++) for (int k = 0; k < participants.get(i).getParametersDrivers().size(); k++) all.putIfAbsent(participants.get(i).getParametersDrivers().get(k), new Place(i, k));
        for (int k = 0; k < more.size(); k++) all.putIfAbsent(more.get(k), new Place(-1, k));
        return all;
    }

    /** The same in a certain order. */
    List<Map.Entry<ParameterDriver, Place>> list() { return all().entrySet().stream().sorted(Comparator.comparing((Map.Entry<ParameterDriver, Place> e) -> e.getValue().participant).thenComparing(e -> e.getValue().place)).toList(); }

    private void change(int what, Place at, Object... parts) { changes.add(RustEvents.code(what, at.participant, at.place)); changes.add(RustEvents.code(parts)); count++; }
    private int count;

    void set(ParameterDriver d, Place at, double value) { d.setValue(value); change(0, at, value); }
    void select(ParameterDriver d, Place at, boolean selected) { d.setSelected(selected); change(1, at, selected); }
    void least(ParameterDriver d, Place at, double value) { d.setMinValue(value); change(3, at, value); }
    void most(ParameterDriver d, Place at, double value) { d.setMaxValue(value); change(4, at, value); }
    void scale(ParameterDriver d, Place at, double scale) { d.setScale(scale); change(5, at, scale); }
    void reference(ParameterDriver d, Place at, double value) { d.setReferenceValue(value); change(6, at, value); }
    void date(ParameterDriver d, Place at, AbsoluteDate date) { d.setReferenceDate(date); if (date == null) change(2, at, false); else change(2, at, true, date); }

    /** Another parameter, with the value and the choice that it has now. */
    int more(ParameterDriver d) {
        for (int k = 0; k < more.size(); k++) if (more.get(k) == d) return k;
        others.add(d instanceof AmbiguityDriver a ? RustEvents.code(1, a.getEmitter(), a.getReceiver(), a.getWavelength()) : RustEvents.code(0, d.getName(), d.getReferenceValue(), d.getScale(), d.getMinValue(), d.getMaxValue()));
        more.add(d);
        var at = new Place(-1, more.size() - 1);
        if (d.getValue() != d.getReferenceValue()) change(0, at, d.getValue());
        if (d.isSelected()) change(1, at, true);
        if (d.getReferenceDate() != null) change(2, at, true, d.getReferenceDate());
        return more.size() - 1;
    }

    /**
     * How something is measured: a {@code kind} from the stations {@code from} and maybe {@code second}, or a {@code link} of satellite {@code of} with another one of those that are looked for, or the known one {@code from}.
     * Or, without both, a position or a position and velocity.
     */
    record How(Kind kind, Link link, Way way, boolean twoWay, int of, int from, int second, double wavelength, AbsoluteDate date, List<CorrectionParity.Sort> sorts, long seed) {
        boolean paired() { return kind != null && kind.compareTo(Kind.TURN_AROUND_RANGE) >= 0 && kind.compareTo(Kind.PHASE) < 0; }
        /** Those of Orekit's measurements that have derivatives by parameters which several of its participants look for. */
        boolean shares() { return link != null && way != Way.KNOWN || kind == Kind.TURN_AROUND_RANGE; }
    }

    /** What both sides measure. */
    record Seen(How how, ObservedMeasurement<?> java, List<Effect> effects) { }

    static final double FREQUENCY = 1e9;

    Frame reference(How h) { return h.twoWay ? GCRF : FramesFactory.getEME2000(); }

    private int delays;

    /** Names for the parameters of delays, as {@link EstimationParity.Plan#now} has them. */
    private CorrectionParity.Numbers numbers() {
        return (what, d) -> {
            d.setName(what + " " + delays);
            return delays++;
        };
    }

    /** Makes a measurement. */
    Seen measure(How h, double[] value, double[] sigma, double[] weight) {
        var satellite = (ObservableSatellite) participants.get(h.of);
        List<Object> parts = new ArrayList<>(List.of(h.of, 0));
        ObservedMeasurement<?> m;
        if (h.link != null && h.way == Way.KNOWN) {
            m = MeasurementParity.received(h.link, (ObserverSatellite) participants.get(known(h.from)), satellite, h.date, value[0], sigma[0], weight[0], h.wavelength, ambiguities);
            parts.addAll(List.of(known(h.from), 1));
        } else if (h.link != null) {
            var other = (ObservableSatellite) participants.get(h.second);
            m = switch (h.link) {
                case RANGE -> new InterSatellitesRange(satellite, other, h.way == Way.TWO, h.date, value[0], sigma[0], weight[0]);
                case RANGE_RATE -> new InterSatellitesOneWayRangeRate(satellite, other, h.date, value[0], sigma[0], weight[0]);
                case PHASE -> new InterSatellitesPhase(satellite, other, h.date, value[0], h.wavelength, sigma[0], weight[0], ambiguities);
            };
            parts.addAll(List.of(h.second, 1));
        } else if (h.kind != null) {
            var first = (GroundStation) participants.get(station(h.from));
            var second = h.paired() ? (GroundStation) participants.get(station(h.second)) : null;
            m = MeasurementParity.measured(h.kind, h.twoWay, first, second, satellite, h.date, value, sigma, weight, reference(h), FREQUENCY, h.wavelength, ambiguities);
            List<Object> own = List.of(station(h.from), 1);
            // the emitter comes first
            boolean bistatic = h.kind == Kind.BISTATIC_RANGE || h.kind == Kind.BISTATIC_RANGE_RATE;
            if (!bistatic) parts.addAll(own);
            if (h.paired()) parts.addAll(List.of(station(h.second), 2));
            if (bistatic) parts.addAll(own);
        } else m = value.length == 3 ? new PositionMeasurement(h.date, new Vector3D(value), sigma, weight[0], satellite)
            : new PVMeasurement(h.date, new Vector3D(value[0], value[1], value[2]), new Vector3D(value[3], value[4], value[5]), sigma, weight[0], satellite);
        int ambiguity = -1;
        for (ParameterDriver d : m.getParametersDrivers()) if (d instanceof AmbiguityDriver) ambiguity = more(d);
        int before = m.getParametersDrivers().size();
        List<Effect> effects = null;
        if (!h.sorts.isEmpty()) {
            var q = Seeds.random(h.seed);
            var own = new Antenna(new Vector3D(q.nextDouble(), q.nextDouble(), q.nextDouble()), null, Rotation.IDENTITY);
            // the states of both satellites are not turned
            boolean aligned = h.link != null && h.way != Way.KNOWN;
            effects = CorrectionParity.correct(q, m, h.sorts, plan.earth, own, aligned ? new Antenna(own.center().negate(), null, Rotation.IDENTITY) : CorrectionParity.antenna(q, (int) (h.seed & 3)), numbers());
        }
        List<Integer> rest = m.getParametersDrivers().stream().skip(before).map(this::more).toList();
        measured.add(RustEvents.code(parts.size() / 2, parts.stream().mapToLong(x -> (int) x).toArray(), ambiguity, rest));
        var one = new Seen(h, m, effects == null ? List.of() : effects);
        seen.add(one);
        return one;
    }

    /** What Rust reads. {@code sought} tells what is to be found. */
    long[] code(Object... sought) {
        return Stream.of(Stream.of(RustEvents.code(participants.size())), who.stream(), Stream.of(RustEvents.code(more.size())), others.stream(), Stream.of(RustEvents.code(count)), changes.stream(),
            Stream.of(RustEvents.code(seen.size())), measured.stream(), Stream.of(RustEvents.code(sought))).flatMap(s -> s).flatMapToLong(Arrays::stream).toArray();
    }

    /** What Rust says of its parameters: {@code found} has the numbers of those of {@link Details} for each measurement, and {@code wrong} what should be there instead, or null. */
    record Told(int[][] found, String wrong) { }

    /** Compares what the drivers are now with what {@code Named::tell} says. {@code joined} has those that are to be found, or is null, and {@code names} are their names. */
    Told compare(long[] got, List<String> names, ParameterDriversList joined) {
        int[][] found = new int[seen.size()][];
        int at = 0;
        List<long[]> parts = new ArrayList<>();
        for (int i = 0; i < found.length; i++) {
            List<ParameterDriver> all = seen.get(i).java.getParametersDrivers();
            var out = new ParametersParity.Out().add(all.size());
            // Orekit asks for the names only, whatever is selected
            for (ParameterDriver d : all) out.add(d, names.indexOf(d.getName()));
            long[] want = out.take();
            // the places are not something that Orekit has
            found[i] = Arrays.stream(got, at, at + RustMeasurements.PARAMETERS).mapToInt(x -> (int) x).toArray();
            parts.add(Arrays.copyOfRange(got, at, at + RustMeasurements.PARAMETERS));
            parts.add(want);
            at += RustMeasurements.PARAMETERS + want.length;
            if (at > got.length) return new Told(null, "measurement " + i + " has other parameters");
        }
        var out = new ParametersParity.Out();
        if (joined != null) for (var d : joined.getDrivers()) out.add(d.getName(), d.getReferenceValue(), d.getScale(), d.getMinValue(), d.getMaxValue(), d.getNormalizedValue());
        parts.add(out.take());
        long[] want = parts.stream().flatMapToLong(Arrays::stream).toArray();
        int k = Arrays.mismatch(want, got);
        return new Told(found, k < 0 ? null : "number %d of the parameters is %s, not %s".formatted(k, k < got.length ? Long.toHexString(got[k]) : "missing", k < want.length ? Long.toHexString(want[k]) : "missing"));
    }

    /** An observation for Rust, with what {@code named} has read; {@code names} are those that are to be found. */
    Observation rust(int k, RustNamed named, int[] found, List<String> names, double[] value, double[] sigma, double[] weight, RustEstimation.Outlier outlier) {
        Seen s = seen.get(k);
        How h = s.how;
        List<Effect> effects = s.effects.stream().map(e -> EstimationParity.Plan.now(e, s.java, names)).toList();
        java.util.function.IntFunction<MemorySegment> who = named::participant;
        int[] bias = new int[value.length];
        Arrays.fill(bias, -1);
        double ambiguity = s.java.getParametersDrivers().stream().filter(AmbiguityDriver.class::isInstance).mapToDouble(ParameterDriver::getValue).findFirst().orElse(0);
        if (h.link != null) {
            boolean known = h.way == Way.KNOWN;
            var details = new Details(List.of(), List.of(), effects, List.of(), List.of(), List.of(who.apply(h.of), who.apply(known ? known(h.from) : h.second)));
            var o = known ? plan.known.get(h.from).getPVCoordinates() : new TimeStampedPVCoordinates(h.date, PVCoordinates.ZERO);
            return new Observation(h.date, null, new Between(h.link, h.way, h.date, List.of(o, o), h.wavelength, ambiguity, details), value, sigma, weight, bias, found, outlier, h.of, known ? h.of : h.second);
        }
        if (h.kind == null) return new Observation(h.date, null, null, value, sigma, weight, bias, found, outlier, h.of);
        boolean pair = h.paired();
        List<MemorySegment> all = new ArrayList<>(List.of(who.apply(h.of), who.apply(station(h.from))));
        if (pair) all.add(who.apply(station(h.second)));
        var moves = pair ? Arrays.asList(Moving.rust(plan.moves.get(h.from)), Moving.rust(plan.moves.get(h.second))) : Collections.singletonList(Moving.rust(plan.moves.get(h.from)));
        var details = new Details(List.of(), List.of(), effects, moves, List.of(), all);
        var m = new Measurement(h.kind, h.twoWay, h.date, h.date, PVCoordinates.ZERO, plan.points.get(h.from), 0, GCRF.getStaticTransformTo(reference(h), h.date).getRotation(), pair ? plan.points.get(h.second) : null,
            pair ? new double[] {FREQUENCY} : new double[] {h.wavelength, ambiguity}, details);
        return new Observation(h.date, m, null, value, sigma, weight, bias, found, outlier, h.of);
    }

    List<Seen> seen() { return seen; }
}

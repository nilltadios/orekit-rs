package org.orekit.rust;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.function.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.bodies.*;
import org.orekit.data.*;
import org.orekit.estimation.measurements.*;
import org.orekit.estimation.measurements.gnss.*;
import org.orekit.estimation.measurements.modifiers.*;
import org.orekit.frames.*;
import org.hipparchus.util.FastMath;
import org.orekit.gnss.antenna.FrequencyPattern;
import org.orekit.gnss.antenna.OneDVariation;
import org.orekit.gnss.antenna.TwoDVariation;
import org.orekit.models.earth.*;
import org.orekit.models.earth.ionosphere.*;
import org.orekit.models.earth.troposphere.*;
import org.orekit.propagation.SpacecraftState;
import org.orekit.rust.MeasurementParity.*;
import org.orekit.rust.RustMeasurements.*;
import org.orekit.time.*;
import org.orekit.utils.*;
import org.orekit.utils.drivers.ParameterDriver;

import static org.orekit.rust.MeasurementParity.*;

/** Compares corrected measurements with Orekit's modifiers, bit for bit, each correction alone and then several in any order. */
public final class CorrectionParity {
    private static final double C20 = Constants.EIGEN5C_EARTH_C20, RADIUS = Constants.EIGEN5C_EARTH_EQUATORIAL_RADIUS;

    /** What a comparison does to a measurement. */
    enum Sort { TROPOSPHERE, IONOSPHERE, REFRACTION, PARALLACTIC_REFRACTION, ABERRATION, CLOCK, CLOCK_FLATTENING, SHAPIRO, ANTENNAS }

    /** Orekit's modifier, null if there is none for this kind, and the same for Rust. */
    record Both(EstimationModifier<?> java, Effect rust) { }

    /** Some of Orekit's modifiers need the participants, but do not say so (F190 in docs/UPSTREAM-FINDINGS.md). This one does nothing else. */
    static final class Asking<T extends ObservedMeasurement<T>> implements EstimationModifier<T> {
        public String getEffectName() { return "none"; }
        public List<ParameterDriver> getParametersDrivers() { return List.of(); }
        public void modifyWithoutDerivatives(EstimatedMeasurementBase<T> estimated) { }
        public boolean dependsOnParticipantsStates() { return true; }
    }

    @SuppressWarnings({"unchecked", "rawtypes"})
    static void add(ObservedMeasurement<?> m, EstimationModifier<?> modifier) { ((ObservedMeasurement) m).addModifier(modifier); }

    static Antenna antenna(SplittableRandom r, int i) {
        LOFType[] types = Arrays.stream(LOFType.values()).toArray(LOFType[]::new);
        var center = new Vector3D(4 * r.nextDouble() - 2, 4 * r.nextDouble() - 2, 4 * r.nextDouble() - 2);
        return i % 3 == 0 ? new Antenna(center, null, rotation(r)) : new Antenna(center, types[r.nextInt(types.length)], rotation(r));
    }

    /** Orekit has the offset of a LofOffset only by three angles. */
    static AttitudeProvider attitude(Antenna a) {
        if (a.axes() == null) return new FrameAlignedProvider(a.offset(), GCRF);
        double[] q = a.offset().getAngles(RotationOrder.XYZ, RotationConvention.FRAME_TRANSFORM);
        return new LofOffset(GCRF, a.axes(), RotationOrder.XYZ, q[0], q[1], q[2]);
    }

    /** The antenna with the offset that Orekit makes of the angles. */
    static Antenna rounded(Antenna a) { return attitude(a) instanceof LofOffset o ? new Antenna(a.center(), a.axes(), o.getOffset(), a.variation()) : a; }

    static SpacecraftState turned(SpacecraftState s, Antenna a) { return s.withAttitude(attitude(a).getAttitude(s.isOrbitDefined() ? s.getOrbit() : s.getAbsPVA(), s.getDate(), GCRF)); }

    static FrequencyPattern pattern(Antenna a) {
        Variation v = a.variation();
        return new FrequencyPattern(a.center(), v == null ? null : v.values().length == 1 ? new OneDVariation(v.start(), v.step(), v.values()[0]) : new TwoDVariation(v.start(), v.step(), v.azimuthStep(), v.values()));
    }

    /** The antenna with random variations by one angle, by two or, for one of three, none. Its center gives the random numbers, so that others stay the same. */
    static Antenna varied(Antenna a) {
        var r = Seeds.random(a.center().hashCode());
        int rows = switch (r.nextInt(3)) { case 0 -> 0; case 1 -> 1; default -> 2 + r.nextInt(12); }, columns = 2 + r.nextInt(18);
        if (rows == 0) return a;
        // also ones that end before the horizon, or start away from the axis
        var v = new Variation(r.nextInt(4) == 0 ? 0.2 * r.nextDouble() : 0, r.nextInt(2) == 0 ? FastMath.toRadians(5) : 0.3 * r.nextDouble() + 0.01, 2 * Math.PI / Math.max(1, rows - 1),
            Stream.generate(() -> r.doubles(columns, -0.02, 0.02).toArray()).limit(rows).toArray(double[][]::new));
        return new Antenna(a.center(), a.axes(), a.offset(), v);
    }

    /** Gives a driver of a model a name, and tells its number for Rust, or -1 if its value is known. */
    interface Numbers { int number(String what, ParameterDriver driver); }

    /** Names for what is known, as Orekit takes drivers of the same name for one. */
    static Numbers known(SplittableRandom r) { return (what, d) -> { d.setName(KNOWN + r.nextLong()); return -1; }; }
    static final String KNOWN = "known ";

    /** About half of the numbers are wanted. */
    static Numbers some(SplittableRandom r) {
        int[] next = {0};
        return (what, d) -> {
            int k = next[0]++;
            d.setName(KNOWN + k);
            d.setSelected(r.nextBoolean());
            return d.isSelected() ? k : -1;
        };
    }
    /** How many of them one measurement can have: three delays and a content. */
    static final int NUMBERS = 4;

    static Both troposphere(SplittableRandom r, ObservedMeasurement<?> m, Numbers numbers) {
        double pressure = 1e5 - 3e4 * r.nextDouble(), temperature = 260 + 40 * r.nextDouble(), micrometres = 0.4 + 0.8 * r.nextDouble();
        double[] w = {3000 * r.nextDouble(), pressure, temperature, 2000 * r.nextDouble()};
        var kinds = RustTroposphere.Model.values();
        int which = r.nextInt(models == null ? 2 * kinds.length : 3 * kinds.length);
        var one = which < kinds.length ? new RandomDelays.Both(DelayPartialsParity.model(kinds[which], micrometres, DelayPartialsParity.weather(w)),
            new RustDelayModels.Troposphere(new RustDelayModels.Whole(kinds[which], micrometres, new RustDelayModels.Constant(w)))) : which < 2 * kinds.length ? null : models.troposphere(r);
        var delays = one == null ? zenith(r, m.getDate(), w, numbers) : null;
        TroposphericModel model = one == null ? delays.java : one.java();
        return new Both(switch (m) {
            case Range x -> new RangeTroposphericDelayModifier(model);
            case RangeRate x -> new RangeRateTroposphericDelayModifier(model, x.isTwoWay());
            case TurnAroundRange x -> new TurnAroundRangeTroposphericDelayModifier(model);
            case BistaticRange x -> new BistaticRangeTroposphericDelayModifier(model);
            case BistaticRangeRate x -> new BistaticRangeRateTroposphericDelayModifier(model);
            case TDOA x -> new TDOATroposphericDelayModifier(model);
            case Phase x -> new PhaseTroposphericDelayModifier(model);
            default -> null;
        }, one == null ? Effect.troposphere(delays.rust) : Effect.troposphere(one.rust()));
    }

    record Zenith(TroposphericModel java, List<ZenithDelay> rust) { }

    /** One known delay at zenith, or up to three that change around the date. */
    static Zenith zenith(SplittableRandom r, AbsoluteDate date, double[] weather, Numbers numbers) {
        List<ZenithDelay> all = new ArrayList<>();
        List<EstimatedModel> models = new ArrayList<>();
        TimeScale utc = TimeScalesFactory.getUTC();
        AbsoluteDate[] since = {null, date.shiftedBy(-15 * r.nextDouble()), date.shiftedBy(15 * r.nextDouble())};
        for (int k = r.nextInt(3); k < 3; k++) {
            var mapping = RustTroposphere.Mapping.values()[r.nextInt(6)];
            double[] a = {1.1e-3 + 2e-4 * r.nextDouble(), 4e-4 + 3e-4 * r.nextDouble()};
            double delay = 1.5 + 1.5 * r.nextDouble();
            var hydrostatic = new RustDelayModels.Whole(RustTroposphere.Model.MODIFIED_SAASTAMOINEN, 0, new RustDelayModels.Constant(weather));
            var one = CorrectionParity.models != null && r.nextBoolean() ? CorrectionParity.models.estimated(r, delay)
                : new RandomDelays.Both(new EstimatedModel(new ModifiedSaastamoinenModel(DelayPartialsParity.weather(weather)), DelayPartialsParity.function(mapping, a, utc), delay),
                    new RustDelayModels.Troposphere(hydrostatic, new RustDelayModels.Function(mapping, a, null)));
            all.add(new ZenithDelay(all.isEmpty() && r.nextBoolean() ? null : since[k], delay, one.rust()));
            models.add((EstimatedModel) one.java());
        }
        TroposphericModel java = models.getLast();
        if (all.size() > 1) {
            var spans = new TimeSpanEstimatedModel(models.get(all.size() - 2), utc);
            spans.addTroposphericModelValidAfter(models.getLast(), all.getLast().since());
            if (all.size() > 2) spans.addTroposphericModelValidBefore(models.getFirst(), all.get(1).since());
            java = spans;
        }
        for (int k = 0; k < all.size(); k++) {
            ZenithDelay z = all.get(k);
            all.set(k, new ZenithDelay(z.since(), z.delay(), z.model(), numbers.number("zenith", models.get(k).getParametersDrivers().getFirst())));
        }
        return new Zenith(java, all);
    }

    static RustIonosphere.Maps maps;
    static List<IonosphericModel> javaMaps;
    /** For more models of the troposphere, and NeQuick. */
    static RandomDelays models;
    static List<IonosphericModel> javaNeQuick;
    static RustContext context;

    /** What takes long to read, with maps of the ionosphere for the 120 days after {@code start}. Without a call of this there are no comparisons with it. */
    static void open(RustContext made, OneAxisEllipsoid earth, AbsoluteDate start) throws IOException {
        context = made;
        models = new RandomDelays(Path.of(System.getProperty("orekit.repo")), DataContext.getDefault().getTimeScales(), 3);
        TimeScale utc = TimeScalesFactory.getUTC();
        javaNeQuick = Arrays.stream(DelayPartialsParity.NEQUICK).<IonosphericModel>map(k -> DelayPartialsParity.nequick(earth, k, utc)).toList();
        Path file = Files.createTempFile("maps", ".24i");
        try {
            try (Writer out = Files.newBufferedWriter(file)) {
                for (String line : Files.readAllLines(Path.of(System.getProperty("orekit.repo"), "src/test/resources/ionex/gpsg0150.19i"))) {
                    if (line.contains("EPOCH OF")) {
                        // one hour becomes five days
                        int hour = 24 * (Integer.parseInt(line.substring(12, 18).trim()) - 15) + Integer.parseInt(line.substring(18, 24).trim());
                        var c = start.shiftedBy((5 * hour - 1) * 86400.0).getComponents(utc);
                        line = "%6d%6d%6d%6d%6d%6d".formatted(c.getDate().getYear(), c.getDate().getMonth(), c.getDate().getDay(), c.getTime().getHour(), c.getTime().getMinute(), (int) c.getTime().getSecond()) + line.substring(36);
                    }
                    out.write(line + "\n");
                }
            }
            maps = new RustIonosphere.Maps(context, file);
            javaMaps = Arrays.stream(RustIonosphere.Interpolation.values())
                .<IonosphericModel>map(how -> new GlobalIonosphereMapModel(earth, utc, GlobalIonosphereMapModel.TimeInterpolator.valueOf(how.name()), new DataSource(file.toFile()))).toList();
        } finally { Files.delete(file); }
    }

    static void close() { maps.close(); models.close(); }

    static Both ionosphere(SplittableRandom r, ObservedMeasurement<?> m, OneAxisEllipsoid earth, Numbers numbers) {
        double[] alpha = {4e-8 * (r.nextDouble() - 0.2), 4e-8 * (r.nextDouble() - 0.5), 1e-7 * (r.nextDouble() - 0.5), 1e-7 * (r.nextDouble() - 0.5)};
        double[] beta = {2e5 * r.nextDouble(), 2e5 * (r.nextDouble() - 0.5), 3e5 * (r.nextDouble() - 0.5), 3e5 * (r.nextDouble() - 0.5)};
        double f = 1e8 * Math.pow(100, r.nextDouble());
        int which = r.nextInt(8), found = -1;
        if (maps == null && which > 4) which = 0;
        IonosphericModel model;
        RustDelayPartials.Source source;
        if (context != null && r.nextInt(16) == 0) {
            // that of Galileo takes Orekit a tenth of a second
            int k = r.nextInt(r.nextInt(10) == 0 ? javaNeQuick.size() : 4);
            model = javaNeQuick.get(k);
            source = new RustDelayPartials.NeQuick(context, DelayPartialsParity.NEQUICK[k]);
        } else if (which < 3) {
            model = new KlobucharIonoModel(earth, alpha, beta);
            source = new RustDelayPartials.Klobuchar(DoubleStream.concat(Arrays.stream(alpha), Arrays.stream(beta)).toArray());
        } else if (which == 3) {
            double content = 100 * r.nextDouble(), height = 3e5 + 3e5 * r.nextDouble();
            model = new EstimatedIonosphericModel(earth, new SingleLayerModelMappingFunction(height), content);
            found = numbers.number("content", model.getParametersDrivers().getFirst());
            source = new RustDelayPartials.Layer(content, height);
        } else if (which == 4) {
            byte[] message = EarthModelsParity.message(r);
            model = null;
            // a few numbers stand for missing ones, with which Orekit fails; random harmonics of high degrees give delays of minutes to years
            while (model == null) try {
                var read = DelayPartialsParity.ssr(message);
                if (read.getData().stream().allMatch(d -> d.getSphericalHarmonicsDegree() <= 4)) model = new SsrVtecIonosphericModel(earth, read); else message = EarthModelsParity.message(r);
            } catch (NullPointerException e) { message = EarthModelsParity.message(r); }
            source = new RustDelayPartials.Message(message);
        } else {
            model = javaMaps.get(which - 5);
            source = new RustDelayPartials.Maps(maps, RustIonosphere.Interpolation.values()[which - 5]);
        }
        return new Both(switch (m) {
            case Range x -> new RangeIonosphericDelayModifier(model, f);
            case RangeRate x -> new RangeRateIonosphericDelayModifier(model, f, x.isTwoWay());
            case AngularAzEl x -> new AngularIonosphericDelayModifier(model, f);
            case TurnAroundRange x -> new TurnAroundRangeIonosphericDelayModifier(model, f);
            case BistaticRange x -> new BistaticRangeIonosphericDelayModifier(model, f);
            case BistaticRangeRate x -> new BistaticRangeRateIonosphericDelayModifier(model, f);
            case TDOA x -> new TDOAIonosphericDelayModifier(model, f);
            case Phase x -> new PhaseIonosphericDelayModifier(model, f);
            case OneWayGNSSRange x -> new OneWayGNSSRangeIonosphericDelayModifier(model, f);
            default -> null;
        }, Effect.ionosphere(source, f, found));
    }

    static Both clock(ObservedMeasurement<?> m) {
        return new Both(switch (m) {
            case Range x -> new RelativisticClockRangeModifier();
            case RangeRate x -> new RelativisticClockRangeRateModifier(MU);
            case Phase x -> new RelativisticClockPhaseModifier();
            case OneWayGNSSRange x -> new RelativisticClockOneWayGNSSRangeModifier();
            case OneWayGNSSRangeRate x -> new RelativisticClockOneWayGNSSRangeRateModifier(MU);
            case OneWayGNSSPhase x -> new RelativisticClockOneWayGNSSPhaseModifier();
            case InterSatellitesRange x -> new RelativisticClockInterSatellitesRangeModifier();
            case InterSatellitesOneWayRangeRate x -> new RelativisticClockInterSatellitesOneWayRangeRateModifier(MU);
            case InterSatellitesPhase x -> new RelativisticClockInterSatellitesPhaseModifier();
            default -> null;
        }, Effect.clockRelativity(MU));
    }

    static Both flattening(ObservedMeasurement<?> m) {
        return new Both(switch (m) {
            case Range x -> new RelativisticJ2ClockRangeModifier(MU, C20, RADIUS);
            case Phase x -> new RelativisticJ2ClockPhaseModifier(MU, C20, RADIUS);
            case OneWayGNSSRange x -> new RelativisticJ2ClockOneWayGNSSRangeModifier(MU, C20, RADIUS);
            case OneWayGNSSPhase x -> new RelativisticJ2ClockOneWayGNSSPhaseModifier(MU, C20, RADIUS);
            case InterSatellitesRange x -> new RelativisticJ2ClockInterSatellitesRangeModifier(MU, C20, RADIUS);
            case InterSatellitesPhase x -> new RelativisticJ2ClockInterSatellitesPhaseModifier(MU, C20, RADIUS);
            default -> null;
        }, Effect.clockFlattening(MU, C20, RADIUS));
    }

    static Both shapiro(ObservedMeasurement<?> m) {
        return new Both(switch (m) {
            case Range x -> new ShapiroRangeModifier(MU);
            case BistaticRange x -> new ShapiroBistaticRangeModifier(MU);
            case Phase x -> new ShapiroPhaseModifier(MU);
            case OneWayGNSSRange x -> new ShapiroOneWayGNSSRangeModifier(MU);
            case OneWayGNSSPhase x -> new ShapiroOneWayGNSSPhaseModifier(MU);
            case InterSatellitesRange x -> new ShapiroInterSatelliteRangeModifier(MU);
            case InterSatellitesPhase x -> new ShapiroInterSatellitePhaseModifier(MU);
            default -> null;
        }, Effect.shapiro(MU));
    }

    static Both antennas(ObservedMeasurement<?> m, Antenna first, Antenna second) {
        Antenna own = varied(first), other = varied(second);
        return new Both(switch (m) {
            case Range x -> new PhaseCentersRangeModifier(pattern(other), pattern(own));
            case Phase x -> new PhaseCentersPhaseModifier(pattern(other), pattern(own));
            case TurnAroundRange x -> new OnBoardAntennaTurnAroundRangeModifier(own.center());
            case OneWayGNSSRange x -> x.getObserver() instanceof GroundStation ? null : new OnBoardAntennaOneWayGNSSRangeModifier(pattern(own), pattern(other), attitude(other));
            case OneWayGNSSPhase x -> x.getObserver() instanceof GroundStation ? null : new OnBoardAntennaOneWayGNSSPhaseModifier(pattern(own), pattern(other), attitude(other));
            case InterSatellitesRange x -> new OnBoardAntennaInterSatellitesRangeModifier(pattern(own), pattern(other));
            case InterSatellitesPhase x -> new OnBoardAntennaInterSatellitesPhaseModifier(pattern(own), pattern(other));
            default -> null;
        }, Effect.antennas(rounded(own), rounded(other)));
    }

    /** Any correction of a measurement; those of angles need the kind. */
    static Both correction(SplittableRandom r, ObservedMeasurement<?> m, Sort sort, OneAxisEllipsoid earth, Antenna own, Antenna other, Numbers numbers) {
        return switch (sort) {
            case TROPOSPHERE -> troposphere(r, m, numbers);
            case IONOSPHERE -> ionosphere(r, m, earth, numbers);
            case REFRACTION -> {
                double pressure = 1e5 - 3e4 * r.nextDouble(), temperature = 260 + 40 * r.nextDouble();
                yield new Both(m instanceof AngularAzEl ? new AngularRadioRefractionModifier(new EarthStandardAtmosphereRefraction(pressure, temperature)) : null, Effect.refraction(pressure, temperature));
            }
            case PARALLACTIC_REFRACTION -> {
                double height = 6e3 + 4e3 * r.nextDouble(), index = 1 + 5e-4 * r.nextDouble();
                yield new Both(m instanceof AngularRaDec ? new ParallacticRefractionModifier(height, index) : null, Effect.parallacticRefraction(height, index));
            }
            case ABERRATION -> new Both(m instanceof AngularRaDec ? new AberrationModifier() : null, Effect.aberration(m instanceof AngularRaDec a
                ? CelestialBodyFactory.getSolarSystemBarycenter().getPVCoordinates(m.getDate(), a.getReferenceFrame()).getVelocity() : Vector3D.ZERO));
            case CLOCK -> clock(m);
            case CLOCK_FLATTENING -> flattening(m);
            case SHAPIRO -> shapiro(m);
            case ANTENNAS -> antennas(m, own, other);
        };
    }

    /** Adds the corrections to a measurement and gives them for Rust, or null if Orekit has none of them for this kind. */
    static List<Effect> correct(SplittableRandom r, ObservedMeasurement<?> m, List<Sort> sorts, OneAxisEllipsoid earth, Antenna own, Antenna other, Numbers numbers) {
        List<Effect> effects = new ArrayList<>();
        boolean any = false;
        for (Sort sort : sorts) {
            Both both = correction(r, m, sort, earth, own, other, numbers);
            effects.add(both.rust);
            if (both.java != null) { add(m, both.java); any = true; }
        }
        add(m, new Asking<>());
        return any ? effects : null;
    }

    /** The derivatives with respect to the numbers of the delays. */
    static long compareNumbers(PrintStream out, String name, int n, double[][] got, IntFunction<ObservedMeasurement<?>> measurement, IntFunction<SpacecraftState[]> states) {
        if (IntStream.range(0, n).noneMatch(i -> measurement.apply(i).getParametersDrivers().stream().anyMatch(d -> d.getName().startsWith(KNOWN)))) return 0;
        return compare(out, name + ", by the numbers of delays", NUMBERS, 1, got, i -> {
            EstimatedMeasurement<?> e;
            // compared before
            try { e = measurement.apply(i).estimate(0, 0, states.apply(i)); } catch (RuntimeException fails) { return got[i]; }
            double[] row = new double[NUMBERS];
            for (var d : measurement.apply(i).getParametersDrivers()) if (d.isSelected() && d.getName().startsWith(KNOWN)) row[Integer.parseInt(d.getName().substring(KNOWN.length()))] = e.getParameterDerivatives(d)[0];
            return row;
        });
    }

    static Details with(Details d, List<Effect> effects) { return new Details(d.clocks(), d.offsets(), effects, d.moves(), d.shifts(), d.chosen()); }

    static Case corrected(SplittableRandom r, int i, Case c, List<Sort> sorts, OneAxisEllipsoid earth) {
        Antenna own = antenna(r, i), other = antenna(r, i / 3);
        List<Effect> effects = correct(r, c.java(), sorts, earth, own, other, some(r));
        Measurement m = c.rust();
        return effects == null ? null : new Case(c.java(), new Measurement(m.kind(), m.twoWay(), m.date(), m.stateDate(), m.state(), m.station(), m.near(), m.axes(), m.second(), m.signal(), with(m.details(), effects)),
            turned(c.state(), own), c.numbers(), c.moves());
    }

    static Pair corrected(SplittableRandom r, int i, Pair c, List<Sort> sorts, OneAxisEllipsoid earth) {
        Antenna own = antenna(r, i), other = antenna(r, i / 3);
        List<Effect> effects = correct(r, c.java(), sorts, earth, own, other, some(r));
        Between m = c.rust();
        SpacecraftState[] states = c.states().clone();
        for (int k = 0; k < states.length; k++) states[k] = turned(states[k], k == 0 ? own : other);
        return effects == null ? null : new Pair(c.java(), new Between(m.kind(), m.way(), m.date(), m.states(), m.wavelength(), m.ambiguity(), with(m.details(), effects)), states, c.numbers());
    }

    /** {@code n} cases, or none if Orekit has no such correction. With {@code sort} null some of all, in any order. */
    static <T> List<T> cases(int n, SplittableRandom r, Sort sort, BiFunction<Integer, List<Sort>, T> make) {
        List<T> all = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            List<Sort> sorts = new ArrayList<>(sort == null ? List.of(Sort.values()) : List.of(sort));
            if (sort == null) { Collections.shuffle(sorts, new Random(r.nextLong())); sorts = sorts.subList(0, 1 + r.nextInt(sorts.size())); }
            T c = make.apply(i, sorts);
            if (c != null) all.add(c); else if (sort != null) return List.of();
        }
        return all;
    }

    public static void main(String[] args) throws Throwable {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 1_000;
        Path data = Setup.orekitData();
        AbsoluteDate start = new AbsoluteDate(2024, 3, 1, TimeScalesFactory.getUTC());
        OneAxisEllipsoid earth = earth();
        long failures;
        List<Sort> sorts = new ArrayList<>(List.of(Sort.values()));
        sorts.add(null);
        try (RustContext ctx = new RustContext(data)) {
            List<ToLongFunction<PrintStream>> jobs = new ArrayList<>();
            for (Sort sort : sorts) {
                String effect = sort == null ? "several" : sort.name();
                for (boolean turned : new boolean[] {false, true}) for (Kind kind : Kind.values()) for (int way = 0; way < (kind.ordinal() < 2 ? 2 : 1); way++) {
                    boolean twoWay = way == 1;
                    SplittableRandom r = Seeds.random((turned ? 20_000 : 0) + 100 * kind.ordinal() + 10 * way + sorts.indexOf(sort));
                    jobs.add(out -> {
                        List<Case> all = cases(turned ? n / 4 : n, r, sort, (i, some) -> corrected(r, i, ground(r, i, start, earth, kind, twoWay, true, true, turned, false), some, earth));
                        if (all.isEmpty()) return 0;
                        String name = effect + ", " + name(kind, twoWay) + (turned ? ", turned Earth" : "");
                        return compareGround(out, name, ctx, earth, all) + compareNumbers(out, name, all.size(), RustMeasurements.derivativesByNumber(ctx, earth, MU, all.stream().map(Case::rust).toList(), NUMBERS),
                            i -> all.get(i).java(), i -> new SpacecraftState[] {all.get(i).state()});
                    });
                }
                for (Kind kind : Kind.values()) for (int way = 0; way < (kind.ordinal() < 2 ? 2 : 1); way++) {
                    boolean twoWay = way == 1;
                    SplittableRandom r = Seeds.random(40_000 + 100 * kind.ordinal() + 10 * way + sorts.indexOf(sort));
                    jobs.add(out -> {
                        List<Case> all = cases(n / 4, r, sort, (i, some) -> corrected(r, i, free(ground(r, i, start, earth, kind, twoWay, true, true, false, false)), some, earth));
                        return all.isEmpty() ? 0 : compareGround(out, effect + ", " + name(kind, twoWay) + ", no central body", ctx, earth, 0, all);
                    });
                }
                for (Link kind : Link.values()) for (Way way : Way.values()) if (way != Way.KNOWN && (kind == Link.RANGE || way != Way.TWO)) {
                    SplittableRandom r = Seeds.random(45_000 + 100 * kind.ordinal() + 10 * way.ordinal() + sorts.indexOf(sort));
                    jobs.add(out -> {
                        List<Pair> all = cases(n / 4, r, sort, (i, some) -> corrected(r, i, free(link(r, i, start, kind, way, true)), some, earth));
                        return all.isEmpty() ? 0 : compareLinks(out, effect + ", " + name(kind, way) + ", no central body", ctx, earth, 0, all);
                    });
                }
                for (Link kind : Link.values()) for (Way way : Way.values()) if (kind == Link.RANGE || way != Way.TWO) {
                    SplittableRandom r = Seeds.random(5000 + 100 * kind.ordinal() + 10 * way.ordinal() + sorts.indexOf(sort));
                    jobs.add(out -> {
                        List<Pair> all = cases(n, r, sort, (i, some) -> corrected(r, i, link(r, i, start, kind, way, true), some, earth));
                        if (all.isEmpty()) return 0;
                        String name = effect + ", " + name(kind, way);
                        return compareLinks(out, name, ctx, earth, all) + compareNumbers(out, name, all.size(), RustMeasurements.linkDerivativesByNumber(ctx, earth, MU, all.stream().map(Pair::rust).toList(), NUMBERS),
                            i -> all.get(i).java(), i -> all.get(i).states());
                    });
                }
            }
            open(ctx, earth, start);
            // a random message of the ionosphere can move a satellite by years
            Moving.open(data, earth, new AbsoluteDate(1955, 1, 1, TimeScalesFactory.getUTC()), new AbsoluteDate(2045, 1, 1, TimeScalesFactory.getUTC()));
            failures = inOrder(jobs);
            close();
            Moving.close();
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}

package org.orekit.rust;

import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.lang.foreign.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.*;
import java.util.function.*;
import java.util.regex.Matcher;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.Vector3D;
import org.hipparchus.util.FastMath;
import org.orekit.bodies.*;
import org.orekit.data.*;
import org.orekit.forces.gravity.potential.*;
import org.orekit.frames.*;
import org.orekit.models.earth.*;
import org.orekit.models.earth.atmosphere.NRLMSISE00;
import org.orekit.models.earth.atmosphere.data.*;
import org.orekit.models.earth.displacement.*;
import org.orekit.models.earth.ionosphere.*;
import org.orekit.models.earth.troposphere.*;
import org.orekit.models.earth.weather.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.JAVA_DOUBLE;
import static org.orekit.rust.DamagedFilesParity.*;

/** The part of {@link DamagedFilesParity} for models of the troposphere, the ionosphere, the magnetic field, solar activity and ocean loading. */
final class DamagedEnvironment {
    private DamagedEnvironment() { }

    /** What a file says about the questions of a round, which are chosen from the text and are the same for both sides. */
    interface Model<T> { double[] at(T question) throws Exception; }

    /** Orekit reads a file and answers; an exception in an answer is no answer, for which Rust gives NaN. */
    interface Orekit<T> { Model<T> read(byte[] file) throws Exception; }

    interface Rust<T> { List<double[]> read(byte[] file, List<T> questions, RustReading how) throws IOException; }

    static String bits(double... values) { return Arrays.stream(values).mapToObj(v -> Double.isNaN(v) ? "NaN" : Double.toString(v)).collect(Collectors.joining("|")); }

    static class Endless extends RuntimeException { Endless(String why) { super(why); } }

    static <T> int compare(String name, String text, int width, Supplier<List<T>> ask, Orekit<T> orekit, Rust<T> rust) { return compare(name, text, "x", width, ask, orekit, rust); }

    /** The same for files that have a name in the errors of Orekit. */
    static <T> int compare(String name, String text, String file, int width, Supplier<List<T>> ask, Orekit<T> orekit, Rust<T> rust) {
        List<T> questions = new ArrayList<>();
        return text(name, text, StandardCharsets.UTF_8, file, bytes -> {
            Model<T> java;
            try { java = orekit.read(bytes); } catch (RuntimeException e) { throw e; } catch (Exception e) { throw new IllegalStateException(e); }
            questions.addAll(ask.get());
            return questions.stream().map(q -> {
                try { return bits(java.at(q)); } catch (Exception e) { return "NaN" + "|NaN".repeat(width - 1); }
            }).collect(Collectors.joining("\n"));
        }, (bytes, how) -> rust.read(bytes, questions, how).stream().map(DamagedEnvironment::bits).collect(Collectors.joining("\n")));
    }

    /** Files that Orekit never finishes, or for which it needs all memory, must be refused. */
    static int endless(String name, String why, String text, Text rust) {
        GnssFilesParity.context = name;
        try (RustReading how = RustReading.likeOrekit()) { rust.read(text.getBytes(StandardCharsets.UTF_8), how); GnssFilesParity.fail("not refused, " + why); }
        catch (IOException e) { GnssFilesParity.kept.merge(why, 1, Integer::sum); }
        return 2;
    }

    static List<double[]> rows(MemorySegment out, int n, int width) {
        return IntStream.range(0, n).mapToObj(i -> out.asSlice(8L * width * i, 8L * width).toArray(JAVA_DOUBLE)).toList();
    }

    static final EnvironmentCheck C = new EnvironmentCheck(5);
    static RustContext context;
    static TimeScale utc;
    static OneAxisEllipsoid earth;

    static void prepare() throws Exception {
        context = GnssFilesParity.ctx;
        utc = TimeScalesFactory.getUTC();
        earth = new OneAxisEllipsoid(IonosphereParity.AE, IonosphereParity.F, new Frame(FramesFactory.getGCRF(), new ExactEarth(false), "exact ITRF"));
    }

    static List<GeodeticPoint> places(int n) {
        return IntStream.range(0, n).mapToObj(i -> new GeodeticPoint(FastMath.toRadians(i % 4 == 0 ? pick(List.of(-90, -30, 0, 30, 90)) : R.nextDouble(-90, 90)),
            FastMath.toRadians(i % 3 == 0 ? pick(List.of(-180, -90, 0, 45, 180)) : R.nextDouble(-200, 380)), R.nextDouble(-100, 4000))).toList();
    }

    /** The dates that a text gives as year, month and day, some moments near them, and any others. */
    static List<AbsoluteDate> dates(int n, String text, String pattern) {
        List<AbsoluteDate> found = new ArrayList<>();
        java.util.regex.Pattern.compile("(?m)" + pattern).matcher(text).results().forEach(m -> {
            try { found.add(new AbsoluteDate(Integer.parseInt(m.group(1).trim()), Integer.parseInt(m.group(2).trim()), Integer.parseInt(m.group(3).trim()),
                m.groupCount() > 3 ? Integer.parseInt(m.group(4).trim()) : 0, m.groupCount() > 4 ? Integer.parseInt(m.group(5).trim()) : 0, 0, utc)); } catch (RuntimeException e) { }
        });
        if (found.isEmpty()) found.add(AbsoluteDate.J2000_EPOCH);
        return IntStream.range(0, n).mapToObj(i -> pick(found).shiftedBy(switch (i % 4) { case 0 -> 0; case 1 -> R.nextInt(-1, 2) * 1e-3; case 2 -> R.nextDouble(-9000, 9000); default -> R.nextDouble(-2e5, 2e5); })).toList();
    }

    // ---- mapping functions of Vienna

    static String vienna(RustTroposphere.Mapping kind) {
        boolean one = kind == RustTroposphere.Mapping.VIENNA_ONE;
        double[] y = pick(List.of(new double[] {-90, 90, 45}, new double[] {-87.5, 87.5, 35}, new double[] {-30, 30, 30})), x = pick(List.of(new double[] {0, 360, 60}, new double[] {2.5, 357.5, 71}, new double[] {0, 355, 71}, new double[] {350, 360, 2.5}));
        StringBuilder s = new StringBuilder("! Version:            1.0\n! Epoch:              2018 11 25 00 00  0.0\n! Scale_factor:       1.e+00\n");
        s.append(String.format("! Range/resolution:   %s %s %s %s %s %s\n! Comment:            made up\n", y[0], y[1], x[0], x[1], y[2], x[2]));
        int rows = 0, columns = 0;
        for (double v = y[0]; v <= y[1]; v += y[2]) rows++;
        for (double v = x[0]; v <= x[1]; v += x[2]) { columns++; if (one && v >= 357.5) break; }
        for (int i = rows - 1; i >= 0; i--) for (int j = 0; j < columns; j++) s.append(String.format("%5.1f  %5.1f  %.8f  %.8f  %.4f  %.4f\n", y[0] + i * y[2], x[0] + j * x[2], R.nextDouble(1e-3, 2e-3), R.nextDouble(1e-4, 1e-3), R.nextDouble(1, 3), R.nextDouble(0, 0.3)));
        return s.toString();
    }

    static Reader viennaReader(RustTroposphere.Mapping kind) {
        ViennaModelType type = kind == RustTroposphere.Mapping.VIENNA_ONE ? ViennaModelType.VIENNA_ONE : ViennaModelType.VIENNA_THREE;
        Rust<GeodeticPoint> rust = (bytes, questions, how) -> {
            try (Arena arena = Arena.ofConfined(); var grid = new RustTroposphere.ViennaGrid(kind, bytes, "x", how)) {
                int n = questions.size();
                MemorySegment out = arena.allocate(32L * n + 8, 8);
                grid.at(n, points(arena, questions), out);
                return rows(out, n, 4);
            }
        };
        return (name, text) -> {
            if (longRange(text, kind == RustTroposphere.Mapping.VIENNA_ONE)) return endless(name, "Orekit never ends, or takes all memory", text, (bytes, how) -> rust.read(bytes, List.of(), how).toString());
            return DamagedEnvironment.<GeodeticPoint>compare(name, text, 4, () -> places(12), bytes -> {
                // a reader for each place
                Model<GeodeticPoint> java = q -> {
                    var loader = new ViennaModelCoefficientsLoader(".*", q.getLatitude(), q.getLongitude(), type);
                    loader.loadData(new ByteArrayInputStream(bytes), "x");
                    return new double[] {loader.getA()[0], loader.getA()[1], loader.getZenithDelay()[0], loader.getZenithDelay()[1]};
                };
                // a place can be outside of the grid
                try { java.at(new GeodeticPoint(0, 0, 0)); }
                catch (org.hipparchus.exception.MathIllegalArgumentException e) { if (Arrays.stream(e.getStackTrace()).anyMatch(s -> s.getClassName().contains("BilinearInterpolatingFunction") && s.getMethodName().equals("<init>"))) throw e; }
                return java;
            }, rust);
        };
    }

    static MemorySegment points(Arena arena, List<GeodeticPoint> points) {
        MemorySegment s = arena.allocate(24L * points.size() + 8, 8);
        for (int i = 0; i < points.size(); i++) MemorySegment.copy(new double[] {points.get(i).getLatitude(), points.get(i).getLongitude(), points.get(i).getAltitude()}, 0, s, JAVA_DOUBLE, 24L * i, 3);
        return s;
    }

    /** Whether the ranges of a file have more lines than a grid can have. */
    static boolean longRange(String text, boolean one) {
        double lines = 0;
        for (String line : text.lines().map(String::trim).filter(l -> l.startsWith("! Range/resolution:")).toList()) {
            String[] f = line.split("\\s+");
            for (int i = 0; i < 2; i++) try {
                double to = Double.parseDouble(f[3 + 2 * i]), step = Double.NaN;
                for (double v = Double.parseDouble(f[2 + 2 * i]); v <= to; v += step) { step = Double.parseDouble(f[6 + i]); if (++lines > 100_000) return true; if (one && i == 1 && v >= 357.5) break; }
            } catch (RuntimeException e) { return false; }
        }
        return false;
    }

    // ---- global pressure and temperature

    static final Map<RustTroposphere.Version, String> HEADERS = new HashMap<>();

    static String climate(RustTroposphere.Version version) {
        String header = HEADERS.computeIfAbsent(version, v -> {
            try (var in = java.nio.file.Files.lines(Path.of(System.getProperty("orekit.repo"), "src/test/resources/gpt-grid", List.of("gpt2_5.grd", "gpt2_5w.grd", "gpt3_5.grd").get(v.ordinal())))) { return in.findFirst().orElseThrow().trim(); }
            catch (IOException e) { throw new UncheckedIOException(e); }
        });
        String[] names = header.substring(1).trim().split("\\s+");
        StringBuilder s = new StringBuilder(header).append("\n");
        for (double lat : new double[] {60, 0, -60}) for (double lon : pick(List.of(new double[] {45, 135, 225, 315}, new double[] {0, 120, 240}, new double[] {17.5, 107.5, 197.5, 287.5}))) {
            String model = "";
            for (String name : names) {
                if (name.contains(":")) model = name;
                boolean mean = name.contains(":");
                s.append(String.format(" %.4f", switch (name) {
                    case "lat" -> lat;
                    case "lon" -> lon;
                    case "undu" -> R.nextDouble(-80, 80);
                    case "Hs" -> R.nextDouble(-10, 3000);
                    default -> model.startsWith("p:") ? mean ? R.nextDouble(6e4, 1.02e5) : R.nextDouble(-400, 400) : model.startsWith("T") ? mean ? R.nextDouble(240, 300) : R.nextDouble(-9, 9) : R.nextDouble(-1, 2);
                }));
            }
            s.append("\n");
        }
        // the longitudes must be the same for all latitudes
        List<String> lines = s.toString().lines().collect(Collectors.toList());
        Set<String> first = new LinkedHashSet<>();
        for (String l : lines.subList(1, lines.size())) if (l.startsWith(" 60")) first.add(l.trim().split(" ")[1]);
        StringBuilder all = new StringBuilder(lines.getFirst()).append("\n");
        for (String lat : List.of("60.0000", "0.0000", "-60.0000")) for (String lon : first) all.append(" ").append(lat).append(" ").append(lon).append(pick(lines.subList(1, lines.size())).trim().replaceFirst("^\\S+ \\S+", "")).append("\n");
        return all.toString();
    }

    record Moment(AbsoluteDate date, GeodeticPoint place) { }

    static Reader climateReader(RustTroposphere.Version version) {
        java.util.regex.Pattern infinite = java.util.regex.Pattern.compile("(?m)^\\s*(\\S+\\s+)?[-+]?(Infinity|\\d+[eE]\\+?999)\\s");
        return (name, text) -> infinite.matcher(text).find() ? endless(name, "a place at infinity", text, (bytes, how) -> { new RustTroposphere.Climate(version, bytes, "x", how).close(); return ""; }) : DamagedEnvironment.<Moment>compare(name, text, 12, () -> places(8).stream().map(p -> new Moment(AbsoluteDate.J2000_EPOCH.shiftedBy(R.nextDouble(-3e8, 1e9)), p)).toList(), bytes -> {
            DataSource source = new DataSource("x", () -> new ByteArrayInputStream(bytes));
            TimeScales scales = DataContext.getDefault().getTimeScales();
            AbstractGlobalPressureTemperature java = switch (version) {
                case GPT2 -> new GlobalPressureTemperature2(source, scales);
                case GPT2W -> new GlobalPressureTemperature2w(source, scales);
                case GPT3 -> new GlobalPressureTemperature3(source, utc);
            };
            // a grid with a single latitude has no answer for any place
            java.getWeatherParameters(new GeodeticPoint(FastMath.PI / 2, 0, 0), AbsoluteDate.J2000_EPOCH);
            return q -> {
                double[] r = new double[12];
                Arrays.fill(r, Double.NaN);
                System.arraycopy(TroposphereParity.row(java.getWeatherParameters(q.place(), q.date())), 0, r, 0, 6);
                ViennaACoefficients v = java.getA(q.place(), q.date());
                r[6] = v.getAh(); r[7] = v.getAw();
                AzimuthalGradientCoefficients g = java.getGradientCoefficients(q.place(), q.date());
                if (g != null) { r[8] = g.getGnh(); r[9] = g.getGeh(); r[10] = g.getGnw(); r[11] = g.getGew(); }
                return r;
            };
        }, (bytes, questions, how) -> {
            try (Arena arena = Arena.ofConfined(); var grid = new RustTroposphere.Climate(version, bytes, "x", how)) {
                int n = questions.size();
                MemorySegment out = arena.allocate(96L * n + 8, 8);
                grid.at(context, n, RustTles.epochs(arena, questions.stream().map(Moment::date).toList()), points(arena, questions.stream().map(Moment::place).toList()), out, 1);
                return rows(out, n, 12);
            }
        });
    }

    // ---- ionosphere

    static String klobuchar() {
        StringBuilder s = new StringBuilder("     2              NAVIGATION DATA     GPS                 RINEX VERSION / TYPE\nCODE'S KLOBUCHAR-STYLE IONOSPHERE MODEL                     COMMENT             \n");
        for (String kind : List.of("ALPHA", "BETA ")) {
            s.append("  ");
            for (int i = 0; i < 4; i++) s.append(String.format(" %11.4E", R.nextDouble(-9, 9) * Math.pow(10, kind.equals("ALPHA") ? -8 : 5)).replace("E", pick(List.of("D", "E"))));
            s.append(" ".repeat(10)).append("ION ").append(kind).append("          \n");
        }
        return s.append(" ".repeat(60)).append("END OF HEADER       \n").toString();
    }

    static int klobuchar(String name, String text) {
        return text(name, text, StandardCharsets.UTF_8, bytes -> {
            var loader = new KlobucharIonoCoefficientsLoader(".*");
            try { loader.loadData(new ByteArrayInputStream(bytes), "x"); } catch (IOException | java.text.ParseException e) { throw new IllegalStateException(e); }
            return bits(loader.getAlpha()) + "|" + bits(loader.getBeta());
        }, (bytes, how) -> bits(RustIonosphere.klobuchar(bytes, "file", how)));
    }

    static String maps() { return IonosphereParity.madeUpMaps(C, new AbsoluteDate(2019, 1, 15, utc).shiftedBy(3600 * C.random.nextInt(0, 6)), 0, utc); }

    record Ray(AbsoluteDate date, IonosphereParity.Signal signal) { }

    static final java.util.regex.Pattern UNDATED = java.util.regex.Pattern.compile("(?m)^.{30}\\s*[-+]?NaN.*EPOCH OF CURRENT MAP");

    static int ionex(String name, String text) {
        if (UNDATED.matcher(text).find()) return endless(name, "a map without a number for its seconds", text, (bytes, reading) -> {
            new RustIonosphere.Maps(context, reading, Arrays.stream(text.split("\0", -1)).map(s -> s.getBytes(StandardCharsets.UTF_8)).toArray(byte[][]::new)).close(); return "";
        });
        byte[][] files = Arrays.stream(text.split("\0", -1)).map(s -> s.getBytes(StandardCharsets.UTF_8)).toArray(byte[][]::new);
        var how = RustIonosphere.Interpolation.values()[R.nextInt(3)];
        return DamagedEnvironment.<Ray>compare(name + ", " + how, text, "maps", 1, () -> {
            int n = 15;
            var signals = IonosphereParity.signals(C, earth, places(n).toArray(GeodeticPoint[]::new));
            List<AbsoluteDate> dates = dates(n, text, "^ *(\\d{1,5}) +(\\d{1,5}) +(\\d{1,5}) +(\\d{1,5}) +(\\d{1,5}) .*EPOCH OF CURRENT MAP");
            return IntStream.range(0, n).mapToObj(i -> new Ray(dates.get(i), signals[i])).toList();
        }, bytes -> {
            // answers about dates can depend on the ones before
            java.util.concurrent.Callable<GlobalIonosphereMapModel> java = () -> new GlobalIonosphereMapModel(earth, utc, GlobalIonosphereMapModel.TimeInterpolator.valueOf(how.name()),
                Arrays.stream(files).map(f -> new DataSource("maps", () -> new ByteArrayInputStream(f))).toArray(DataSource[]::new));
            java.call();
            return q -> new double[] {q.signal().delay(java.call(), q.date())};
        }, (bytes, questions, reading) -> {
            try (Arena arena = Arena.ofConfined(); var maps = new RustIonosphere.Maps(context, reading, files)) {
                int n = questions.size();
                if (n == 0) return List.of();
                MemorySegment out = arena.allocate(8L * n, 8), paths = arena.allocate(72L * n, 8);
                for (int i = 0; i < n; i++) MemorySegment.copy(questions.get(i).signal().row(), 0, paths, JAVA_DOUBLE, 72L * i, 9);
                maps.delay(IonosphereParity.AE, IonosphereParity.F, how, 1575.42e6, n, RustTles.epochs(arena, questions.stream().map(Ray::date).toList()), paths, out, 1);
                return rows(out, n, 1);
            }
        });
    }

    // ---- magnetic field

    record Year(double year, GeodeticPoint place) { }

    static int terms(GeoMagneticField f) {
        try { var g = GeoMagneticField.class.getDeclaredField("g"); g.setAccessible(true); return ((double[]) g.get(f)).length; } catch (ReflectiveOperationException e) { throw new IllegalStateException(e); }
    }

    static int magnetic(String name, String text) {
        // Orekit asks for more at the end of a file for ever if it ends within a model
        class Bytes extends ByteArrayInputStream {
            int ends = 0;
            Bytes() { super(text.getBytes(StandardCharsets.UTF_8)); }
            @Override public int read(byte[] b, int from, int n) { int k = super.read(b, from, n); if (k < 0 && ++ends > 100_000) throw new Endless("Orekit never ends"); return k; }
        }
        Rust<Year> rust = (bytes, questions, how) -> {
            try (Arena arena = Arena.ofConfined(); var models = new RustMagneticField.Models(bytes, "file", how)) {
                List<double[]> all = new ArrayList<>();
                MemorySegment out = arena.allocate(56, 8);
                for (Year q : questions) {
                    try (var field = models.in(q.year())) { field.at(1, points(arena, List.of(q.place())), out, 1); all.add(out.toArray(JAVA_DOUBLE)); }
                    catch (IllegalArgumentException e) { double[] none = new double[7]; Arrays.fill(none, Double.NaN); all.add(none); }
                }
                return all;
            }
        };
        List<GeoMagneticField> models;
        RuntimeException[] refused = {null};
        try { models = new GeoMagneticModelParser().parse(new DataSource("x", Bytes::new)); }
        catch (Endless e) { return endless(name, e.getMessage(), text, (bytes, how) -> rust.read(bytes, List.of(), how).toString()); }
        catch (OutOfMemoryError e) { return endless(name, "too much memory for Orekit", text, (bytes, how) -> rust.read(bytes, List.of(), how).toString()); }
        catch (RuntimeException e) { models = null; refused[0] = e; } catch (IOException e) { models = null; refused[0] = new IllegalStateException(e); }
        if (models != null && models.stream().mapToLong(DamagedEnvironment::terms).sum() > text.length() + 1_000_000)
            return endless(name, "a degree so high that the file cannot have the terms", text, (bytes, how) -> rust.read(bytes, List.of(), how).toString());
        var found = models;
        return DamagedEnvironment.<Year>compare(name, text, 7, () -> {
            List<Year> years = new ArrayList<>();
            for (int i = 0; i < 12; i++) {
                GeoMagneticField f = pick(found);
                double y = pick(List.of(f.getEpoch(), f.validFrom(), f.validTo()));
                years.add(new Year(switch (i % 4) { case 0 -> y; case 1 -> Math.nextUp(y); case 2 -> Math.nextDown(y); default -> y + R.nextDouble(-3, 3); }, places(1).getFirst()));
            }
            return years;
        }, bytes -> {
            if (found == null) throw refused[0];
            DataProvidersManager one = new DataProvidersManager();
            one.addProvider((supported, visitor, manager) -> {
                try { visitor.loadData(new ByteArrayInputStream(bytes), "WMM.COF"); } catch (IOException | java.text.ParseException e) { throw new IllegalStateException(e); }
                return true;
            });
            var lazy = new LazyLoadedGeoMagneticFields(one);
            return q -> MagneticParity.row(lazy.getWMM(q.year()).calculateField(q.place().getLatitude(), q.place().getLongitude(), q.place().getAltitude()));
        }, rust);
    }

    // ---- solar activity

    static String solar() { return solar(R.nextInt(2_450_450, 2_460_000)); }

    static String solar(int first) {
        StringBuilder s = new StringBuilder("# F10, S10, M10, Y10 data\n");
        int n = R.nextInt(8, 14);
        DateComponents day = new DateComponents(DateComponents.JULIAN_EPOCH, first);
        for (int i = 0; i < n; i++) {
            DateComponents d = new DateComponents(day, i);
            s.append(String.format("  %d %3d   %d.%d", d.getYear(), d.getDayOfYear(), first + i, 0));
            for (int k = 0; k < 8; k++) s.append(String.format(" %5.1f", R.nextDouble(60, 250)));
            s.append("  1B11\n");
        }
        s.append('\0');
        for (int i = -1; i <= n; i++) {
            DateComponents d = new DateComponents(day, i);
            s.append(String.format("DTC %d %3d ", d.getYear(), d.getDayOfYear()));
            for (int h = 0; h < 24; h++) s.append(String.format("%4d", R.nextInt(-20, 200)));
            s.append("\n");
        }
        return s.toString();
    }

    static int solar(String name, String text) {
        int cut = text.indexOf('\0');
        byte[] fluxes = text.substring(0, cut < 0 ? text.length() : cut).getBytes(StandardCharsets.UTF_8), storms = text.substring(cut + 1).getBytes(StandardCharsets.UTF_8);
        JB2008SpaceEnvironmentData[] read = new JB2008SpaceEnvironmentData[1];
        return DamagedEnvironment.<AbsoluteDate>compare(name, text, 9, () -> {
            AbsoluteDate from = read[0].getMinDate(), to = read[0].getMaxDate();
            double span = Math.min(to.durationFrom(from), 2e6);
            return IntStream.range(0, 24).mapToObj(i -> switch (i % 4) {
                case 0 -> from.shiftedBy(R.nextInt(0, 14) * 86400.0);
                case 1 -> to.shiftedBy(R.nextInt(-14, 3) * 43200.0);
                case 2 -> from.shiftedBy(R.nextInt(0, 400) * 3600.0);
                default -> from.shiftedBy(R.nextDouble(-0.1, 1.1) * span);
            }).toList();
        }, bytes -> {
            Supplier<JB2008SpaceEnvironmentData> made = () -> new JB2008SpaceEnvironmentData(new DataSource("x", () -> new ByteArrayInputStream(fluxes)), new DataSource("x", () -> new ByteArrayInputStream(storms)), utc);
            read[0] = made.get();
            return d -> {
                // next to numbers that are not finite, answers for a date of the file depend on the ones before
                var java = made.get();
                if (d.isBefore(java.getMinDate()) || d.isAfter(java.getMaxDate())) throw new IllegalStateException();
                return new double[] {java.getF10(d), java.getF10B(d), java.getS10(d), java.getS10B(d), java.getXM10(d), java.getXM10B(d), java.getY10(d), java.getY10B(d), java.getDSTDTC(d)};
            };
        }, (bytes, questions, how) -> {
            try (Arena arena = Arena.ofConfined(); var indices = new RustAirDensity.SolarIndices(context, fluxes, storms, "files", how)) {
                int n = questions.size();
                MemorySegment out = arena.allocate(72L * n + 8, 8);
                indices.at(n, RustTles.epochs(arena, questions), out);
                return rows(out, n, 9);
            }
        });
    }

    static String weather() {
        StringBuilder s = new StringBuilder("DATATYPE CssiSpaceWeather\nVERSION 1.2\nUPDATED 2020 Feb 22 06:40:00.01\n#\n");
        DateComponents day = new DateComponents(R.nextInt(1960, 2040), R.nextInt(1, 13), R.nextInt(1, 28));
        List<String> sections = List.of("OBSERVED", "DAILY_PREDICTED", "MONTHLY_FIT");
        for (int k = 0; k < 3; k++) {
            int n = R.nextInt(2, 6);
            s.append(k == 2 ? "NUM_MONTHLY_FIT_POINTS " : "NUM_POINTS ").append(n).append("\nBEGIN ").append(sections.get(k)).append("\n");
            for (int i = 0; i < n; i++) {
                s.append(String.format("%4d %02d %02d %4d %2d", day.getYear(), day.getMonth(), day.getDay(), R.nextInt(2000, 3000), R.nextInt(1, 28)));
                for (int j = 0; j < 8; j++) s.append(String.format(" %2d", R.nextInt(0, 91)));
                s.append(String.format(" %3d", R.nextInt(0, 700)));
                for (int j = 0; j < 8; j++) s.append(String.format(" %3d", R.nextInt(0, 401)));
                s.append(String.format(" %3d %3.1f %d %3d %5.1f %d", R.nextInt(0, 281), R.nextDouble(0, 2.5), R.nextInt(10), R.nextInt(0, 400), R.nextDouble(60, 400), R.nextInt(5)));
                for (int j = 0; j < 5; j++) s.append(String.format(" %5.1f", R.nextDouble(60, 400)));
                s.append("\n");
                day = k < 2 ? new DateComponents(day, 1) : new DateComponents(new DateComponents(day.getYear(), day.getMonth(), 1), 31);
            }
            s.append("END ").append(sections.get(k)).append("\n#\n");
        }
        return s.toString();
    }

    static int weather(String name, String text) {
        // the indices at a date, and the density of the air at a place
        return DamagedEnvironment.<AbsoluteDate>compare(name, text, 5, () -> dates(16, text, "^(\\d{4}) +(\\d{1,2}) +(\\d{1,2}) "), bytes -> {
            var java = new CssiSpaceWeatherData(new DataSource("x", () -> new ByteArrayInputStream(bytes)), utc);
            var density = new NRLMSISE00(java, CelestialBodyFactory.getSun(), earth);
            // without the lines at which the predictions begin there are no indices at all
            if (java.getMinDate() != null) java.getInstantFlux(java.getMinDate());
            java.getThreeHourlyKP(java.getMinDate());
            java.getAverageFlux(java.getMinDate());
            return d -> {
                double[] r = {Double.NaN, Double.NaN, Double.NaN, Double.NaN, Double.NaN};
                try { r = new double[] {java.getInstantFlux(d), java.getMeanFlux(d), java.getThreeHourlyKP(d), java.get24HoursKp(d), Double.NaN}; } catch (org.orekit.errors.OrekitException e) { }
                try { r[4] = density.getDensity(d, PLACE, earth.getBodyFrame()); } catch (org.orekit.errors.OrekitException e) { }
                return r;
            };
        }, (bytes, questions, how) -> {
            try (Arena arena = Arena.ofConfined(); var weather = new RustWeather(context, bytes, "file", how)) {
                int n = questions.size();
                MemorySegment epochs = RustTles.epochs(arena, questions), four = arena.allocate(32L * n + 8, 8), density = arena.allocate(8L * n + 8, 8), at = arena.allocate(24L * n + 8, 8);
                for (int i = 0; i < n; i++) MemorySegment.copy(PLACE.toArray(), 0, at, JAVA_DOUBLE, 24L * i, 3);
                RustAirDensity.indices(context, weather, n, epochs, four);
                weather.density(context, IonosphereParity.AE, IonosphereParity.F, n, epochs, at, density);
                return IntStream.range(0, n).mapToObj(i -> { double[] r = Arrays.copyOf(four.asSlice(32L * i, 32).toArray(JAVA_DOUBLE), 5); r[4] = density.getAtIndex(JAVA_DOUBLE, i); return r; }).toList();
            }
        });
    }

    static final Vector3D PLACE = new Vector3D(5.0e6, 3.1e6, 3.4e6);

    static final List<String> FORECASTS = new ArrayList<>();

    static String forecast() {
        if (FORECASTS.isEmpty()) try (var all = java.nio.file.Files.list(Path.of(Setup.orekitData().toString(), "MSAFE"))) {
            for (Path p : all.filter(p -> p.toString().contains("f10")).sorted().limit(40).toList()) FORECASTS.add(java.nio.file.Files.readString(p, StandardCharsets.ISO_8859_1).lines().limit(30).collect(Collectors.joining("\n", "", "\n")));
        } catch (IOException e) { throw new UncheckedIOException(e); }
        return pick(FORECASTS);
    }

    /** For a single month Orekit has an exception at once, and Rust no answer for any date. */
    static int oneMonth(String name, byte[][] files, RustEarthModels.Forecast.Strength strength) {
        GnssFilesParity.context = name;
        try { new MarshallSolarActivityFutureEstimation("file", MarshallSolarActivityFutureEstimation.StrengthLevel.valueOf(strength.name()), EarthModelsParity.files(files), utc); GnssFilesParity.fail("Orekit reads a single month"); } catch (RuntimeException e) { }
        try (Arena arena = Arena.ofConfined(); var rust = new RustEarthModels.Forecast(context, strength, files)) {
            MemorySegment out = arena.allocate(56 * 400, 8);
            rust.at(context, 400, RustTles.epochs(arena, IntStream.range(0, 400).mapToObj(i -> new AbsoluteDate(1995 + i / 12, 1 + i % 12, 1, utc)).toList()), out, 1);
            if (rows(out, 400, 7).stream().anyMatch(r -> Arrays.stream(r).anyMatch(v -> !Double.isNaN(v)))) GnssFilesParity.fail("an answer from a single month");
        } catch (IOException e) { return 0; }
        GnssFilesParity.kept.merge("a single month", 1, Integer::sum);
        return 2;
    }

    static int forecast(String name, String text) {
        byte[][] files = Arrays.stream(text.split("\0", -1)).map(s -> s.getBytes(StandardCharsets.UTF_8)).toArray(byte[][]::new);
        var strength = pick(List.of(RustEarthModels.Forecast.Strength.values()));
        // a month whose name or numbers are damaged does not count, so Orekit is asked
        try { new MarshallSolarActivityFutureEstimation("file", MarshallSolarActivityFutureEstimation.StrengthLevel.valueOf(strength.name()), EarthModelsParity.files(files), utc); }
        catch (RuntimeException e) { if (String.valueOf(e.getMessage()).contains("cached neighbors: 1 ")) return oneMonth(name, files, strength); }
        MarshallSolarActivityFutureEstimation[] read = new MarshallSolarActivityFutureEstimation[1];
        return DamagedEnvironment.<AbsoluteDate>compare(name + ", " + strength, text, 5, () -> IntStream.range(0, 16).mapToObj(i ->
            (i % 2 == 0 ? read[0].getMinDate() : read[0].getMaxDate()).shiftedBy(86400 * (i % 4 == 0 ? R.nextInt(-2, 40) : R.nextDouble(-80, 80)))).toList(), bytes -> {
            var java = new MarshallSolarActivityFutureEstimation("file", MarshallSolarActivityFutureEstimation.StrengthLevel.valueOf(strength.name()), EarthModelsParity.files(files), utc);
            read[0] = java;
            return d -> {
                DateComponents file;
                try { file = java.getFileDate(d); } catch (org.orekit.errors.OrekitException e) { file = null; }
                return new double[] {EarthModelsParity.orNan(() -> java.getInstantFlux(d)), EarthModelsParity.orNan(() -> java.getAp(d)[3]), EarthModelsParity.orNan(() -> java.get24HoursKp(d)),
                    file == null ? Double.NaN : file.getYear(), file == null ? Double.NaN : file.getMonth()};
            };
        }, (bytes, questions, how) -> {
            try (Arena arena = Arena.ofConfined(); var rust = new RustEarthModels.Forecast(context, strength, files)) {
                int n = questions.size();
                MemorySegment out = arena.allocate(56L * n + 8, 8);
                rust.at(context, n, RustTles.epochs(arena, questions), out, 1);
                // the mean over 81 days depends in Orekit on what was asked before
                return rows(out, n, 7).stream().map(r -> new double[] {r[0], r[1], r[2], r[5], r[6]}).toList();
            }
        });
    }

    // ---- ocean loading

    static String ocean() {
        StringBuilder s = new StringBuilder("$$ Ocean loading displacement\n$$\n$$ END HEADER\n$$\n");
        for (int k = R.nextInt(1, 5); k > 0; k--) {
            s.append("  Site ").append(k).append("\n$$").append(" ".repeat(R.nextInt(3))).append("Site ").append(k).append(R.nextBoolean() ? ",   RADI TANG  " : ", ").append("lon/lat:")
                .append(String.format(" %.4f %.4f %.3f%n", R.nextDouble(-180, 360), R.nextDouble(-90, 90), R.nextDouble(-400, 9000)));
            for (int row = 0; row < 6; row++) { for (int j = 0; j < 11; j++) s.append(row > 2 ? String.format("%7.1f", R.nextDouble(-180, 180)) : String.format("  .%05d", R.nextInt(100_000))); s.append("\n"); }
        }
        return s.append("$$ END TABLE\n").toString();
    }

    static int ocean(String name, String text) {
        AbsoluteDate date = AbsoluteDate.J2000_EPOCH.shiftedBy(R.nextDouble(-2e8, 7e8));
        Vector3D place = earth.transform(places(1).getFirst());
        return text(name, text, StandardCharsets.UTF_8, bytes -> {
            var elements = IERSConventions.IERS_2010.getNutationArguments(TimeScalesFactory.getUT1(IERSConventions.IERS_2010, true)).evaluateAll(date);
            StringBuilder s = new StringBuilder("sites");
            for (var c : new OceanLoadingCoefficientsBlqParser().parse(new DataSource("x", () -> new ByteArrayInputStream(bytes)))) {
                GeodeticPoint g = c.getSiteLocation();
                s.append("\n").append(c.getSiteName().replace('\ufffd', '?')).append("|").append(bits(g.getLatitude(), g.getLongitude(), g.getAltitude())).append("|")
                    .append(bits(new OceanLoading(earth, c).displacement(elements, earth.getBodyFrame(), place).toArray()));
            }
            return s.toString();
        }, (bytes, how) -> {
            try (Arena arena = Arena.ofConfined(); var rust = new RustDisplacement.Ocean(bytes, "file", how)) {
                int n = rust.size();
                MemorySegment where = arena.allocate(24L * n + 8, 8), which = arena.allocate(4L * n + 8, 8), out = arena.allocate(24L * n + 8, 8);
                for (int i = 0; i < n; i++) { MemorySegment.copy(place.toArray(), 0, where, JAVA_DOUBLE, 24L * i, 3); which.setAtIndex(ValueLayout.JAVA_INT, i, i); }
                if (n > 0) rust.displacement(context, earth, 1, RustTles.epochs(arena, List.of(date)), n, where, which, out, 1);
                StringBuilder s = new StringBuilder("sites");
                for (int i = 0; i < n; i++) {
                    s.append("\n").append(rust.name(i).replace('\ufffd', '?')).append("|").append(bits(rust.place(i))).append("|").append(bits(out.asSlice(24L * i, 24).toArray(JAVA_DOUBLE)));
                }
                return s.toString();
            }
        });
    }

    static void all(Predicate<String> wanted, int rounds) throws Exception {
        prepare();
        for (var kind : List.of(RustTroposphere.Mapping.VIENNA_ONE, RustTroposphere.Mapping.VIENNA_THREE)) if (wanted.test(kind.name())) run("grids for " + kind, rounds, () -> vienna(kind), viennaReader(kind));
        for (var version : RustTroposphere.Version.values()) if (wanted.test(version.name())) run("grids for " + version, rounds, () -> climate(version), climateReader(version));
        if (wanted.test("KLOBUCHAR")) run("Klobuchar coefficients", rounds, DamagedEnvironment::klobuchar, DamagedEnvironment::klobuchar);
        if (wanted.test("IONEX")) run("maps of the ionosphere", rounds, several(DamagedEnvironment::maps), DamagedEnvironment::ionex);
        if (wanted.test("MAGNETIC")) run("magnetic models", rounds, () -> MagneticParity.madeUp(R, R.nextBoolean()), DamagedEnvironment::magnetic);
        if (wanted.test("SOLAR")) run("solar indices for JB2008", rounds, DamagedEnvironment::solar, DamagedEnvironment::solar);
        if (wanted.test("WEATHER")) run("space weather", rounds, DamagedEnvironment::weather, DamagedEnvironment::weather);
        if (wanted.test("FORECAST")) run("solar activity forecasts", rounds, several(DamagedEnvironment::forecast), DamagedEnvironment::forecast);
        if (wanted.test("OCEAN")) run("ocean loading", rounds, DamagedEnvironment::ocean, DamagedEnvironment::ocean);
        if (wanted.test("purposely")) onPurpose();
    }

    /** Replaces one of the lines for which something is true. */
    static UnaryOperator<String> some(Predicate<String> which, UnaryOperator<String> change) {
        return text -> {
            List<String> lines = new ArrayList<>(text.lines().toList());
            List<Integer> found = IntStream.range(0, lines.size()).filter(i -> which.test(lines.get(i))).boxed().toList();
            if (found.isEmpty()) return text;
            int at = pick(found);
            lines.set(at, change.apply(lines.get(at)));
            return String.join("\n", lines) + "\n";
        };
    }

    /** A line with another word at one of its places. */
    static UnaryOperator<String> word(int place, String word) {
        return line -> { Matcher m = java.util.regex.Pattern.compile("\\S+").matcher(line); for (int i = 0; i <= place; i++) if (!m.find()) return line; return line.substring(0, m.start()) + word + line.substring(m.end()); };
    }

    static UnaryOperator<String> on(String start, UnaryOperator<String> change) { return some(l -> l.strip().startsWith(start), change); }

    static void onPurpose() {
        GnssFilesParity.likeOrekit = true;
        GnssFilesParity.R = R;
        var three = RustTroposphere.Mapping.VIENNA_THREE;
        Supplier<String> vienna = () -> vienna(three);
        Reader viennaReader = viennaReader(three);
        // the lines of a second range would need values
        purposely("a second range, which is added to the first one", vienna, before("Range/resolution", "! Range/resolution:   -95 -91 -9 -8 5 7").andThen(text -> text + text.lines().filter(l -> !l.startsWith("!")).limit(12).collect(Collectors.joining("\n", "", "\n"))
            + " 90 0 1e-3 1e-4 2 0.1\n".repeat(60))::apply, viennaReader);
        purposely("a range that is not one of a grid", vienna, on("! Range", word(3, "372.5")).andThen(text -> text + " 90 0 1e-3 1e-4 2 0.1\n".repeat(200))::apply, viennaReader);
        purposely("Orekit never ends, or takes all memory", vienna, on("! Range", word(6, pick(List.of("0", "-5", "1e-12")))), viennaReader);
        purposely("more lines than the grid has, which do not count", vienna, text -> text + " -90 0 1e-3 1e-4 2 0.1\n", viennaReader);
        for (String odd : List.of("NaN", "Infinity", "1e999")) purposely("a number that is not finite", vienna, some(l -> !l.startsWith("!"), word(R.nextInt(2, 6), odd)), viennaReader);

        for (var version : RustTroposphere.Version.values()) {
            Supplier<String> climate = () -> climate(version);
            Reader reader = climateReader(version);
            purposely("the first line does not start with %", climate, first("^%", pick(List.of("#", "!", "\""))), reader);
            purposely("a grid with a single longitude", climate, text -> { String lon = pick(List.of(" 45.0000 ", " 0.0000 ")); return text.lines().filter(l -> l.startsWith("%") || l.replaceFirst("^ \\S+", "").startsWith(lon)).collect(Collectors.joining("\n", "", "\n")); }, reader);
            purposely("a number that is not finite", climate, some(l -> !l.startsWith("%"), word(R.nextInt(2, 20), "NaN")), reader);
            purposely("a number that is not finite", climate, some(l -> !l.startsWith("%"), word(1, "NaN")), reader);
            refused("all longitudes NaN and a single latitude", climate, text -> text.lines().filter(l -> l.startsWith("%") || l.startsWith(" 0.0000")).collect(Collectors.joining("\n")), reader);
            // a column with a second value for a name, which moves the ones after it
            purposely("a column is there twice, and the last one counts", climate, text -> text.lines().map(l -> l.startsWith("%") ? l + " Hs undu Hs" : l + " 30.5 -40.5 850").map(l -> l.replace(" Hs undu Hs", " undu Hs")).map(l -> l.startsWith("%") ? l : l.replaceFirst(" 30.5 ", " ")).collect(Collectors.joining("\n")), reader);
            purposely("a number that is not one, in a column that is not used", climate, text -> text.lines().map(l -> l + (l.startsWith("%") ? " other" : pick(List.of(" x", " 1", " --")))).collect(Collectors.joining("\n")), reader);
            for (int i : new int[] {0, 1}) purposely("a place at infinity", climate, some(l -> !l.startsWith("%"), word(i, pick(List.of("1e999", "-Infinity")))), reader);
            refused("a line with one number more", climate, some(l -> !l.startsWith("%"), l -> l + " 1"), reader);
            refused("names in another order", climate, first(" A1    B1 +A2", " B1 A1 A2"), reader);
        }

        for (String odd : List.of("NaN", "1D999", "-Infinity")) purposely("a number that is not finite", DamagedEnvironment::klobuchar, some(l -> l.contains("ION "), word(R.nextInt(4), odd)), DamagedEnvironment::klobuchar);
        refused("a line without a coefficient", DamagedEnvironment::klobuchar, some(l -> l.contains("ION "), word(3, "")), DamagedEnvironment::klobuchar);

        Supplier<String> maps = DamagedEnvironment::maps, two = () -> maps() + "\0" + maps();
        Reader ionex = DamagedEnvironment::ionex;
        purposely("a file without the end of its header, which has that of the file before", two, text -> { int cut = text.indexOf('\0'); return text.substring(0, cut) + text.substring(cut).replaceFirst("(?m)^ *END OF HEADER\\s*?\n", ""); }, ionex);
        refused("the first file without the end of its header", maps, text -> text.replaceFirst("(?m)^ *END OF HEADER\\s*?\n", ""), ionex);
        purposely("a map starts within another one, which goes on", maps, text -> {
            int last = text.lastIndexOf('\n', text.lastIndexOf("LAT/LON1/LON2/DLON/H")) + 1;
            return text.substring(0, last) + header("     1", "START OF TEC MAP") + "\n" + text.substring(last);
        }, ionex);
        purposely("the file ends within a map", maps, text -> text + header("     9", "START OF TEC MAP") + "\n", ionex);
        UnaryOperator<String> noMaps = text -> text.substring(0, text.indexOf("END OF HEADER") + 13).replaceFirst("(?m)^.{60}# OF MAPS IN FILE.*$", header("     0", "# OF MAPS IN FILE")) + "\n";
        purposely("a file without maps", maps, noMaps, ionex);
        purposely("a file without maps", two, text -> { int cut = text.indexOf('\0'); return noMaps.apply(text.substring(0, cut)) + text.substring(cut); }, ionex);
        purposely("a map without a number for its seconds", maps, text -> text.replaceFirst("(?m)^(.{30}).{13}(.*EPOCH OF CURRENT MAP)", "$1          NaN$2"), ionex);
        purposely("a map without a date", maps, text -> { int end = text.indexOf("END OF TEC MAP"); return text.substring(0, end + 14).replaceFirst("(?m)^.{60}# OF MAPS IN FILE.*$", header("     1", "# OF MAPS IN FILE")).replaceFirst("(?m)^.{60}EPOCH OF CURRENT MAP.*\n", "") + "\n"; }, ionex);
        for (int k = 0; k < 8; k++) purposely("maps that are not in the order of their dates", maps, text -> {
            // from four maps on, answers depend on the way of searching
            List<String> dates = text.lines().filter(l -> l.contains("EPOCH OF CURRENT MAP")).toList(), others = new ArrayList<>(dates);
            Collections.shuffle(others, R);
            for (int i = 0; i < dates.size(); i++) text = text.replace(dates.get(i), "\1" + i + "\2");
            for (int i = 0; i < dates.size(); i++) text = text.replace("\1" + i + "\2", others.get(i));
            return text;
        }, ionex);
        purposely("a map starts within another one, which goes on", maps, before("EPOCH OF CURRENT MAP", header("     9", "START OF TEC MAP")), ionex);
        purposely("a map with more values than its grid has, which do not count", maps, before("END OF TEC MAP", "  123  456"), ionex);
        for (double turn : new double[] {360, 720, -540}) purposely("a range that is not one of a grid", maps, some(l -> l.contains("LON1 / LON2 / DLON") && !l.contains("DLON/H"),
            l -> String.format("  %6.1f%6.1f", Double.parseDouble(l.substring(2, 8).trim()) + turn, Double.parseDouble(l.substring(8, 14).trim()) + turn) + l.substring(14)), ionex);
        purposely("a number that is not finite", maps, first("^.{8}(.*BASE RADIUS)", "     NaN$1"), ionex);
        // lines of a grid that change from one map to the next
        read("another grid for a later map", maps, text -> { int end = text.indexOf("END OF TEC MAP") + 14; return text.substring(0, end) + "\n" + text.lines().filter(l -> l.contains("LON1 / LON2 / DLON") && !l.contains("DLON/H")).findFirst().map(l -> "   " + pick(List.of("  0.0", " 10.0")) + l.substring(8).replaceFirst("^.{6}", " 370.0")).orElse("") + text.substring(end); }, ionex);

        Supplier<String> combined = () -> MagneticParity.madeUp(R, false), original = () -> MagneticParity.madeUp(R, true);
        Reader magnetic = DamagedEnvironment::magnetic;
        purposely("something that is not a number, for which the last one before it counts", combined, some(l -> l.matches(" +\\d+ +\\d+ .*"), word(R.nextInt(2, 6), "none")), magnetic);
        purposely("a model without a name", original, first("WMM-X", "2015"), magnetic);
        purposely("a date that is not one", original, first("/(\\d\\d)/", "/45/"), magnetic);
        purposely("a model whose first line ends too early", combined, first("(X1 .*?) +600.0", "$1\n 600.0"), magnetic);
        purposely("a degree that no model has", combined, first("^( +X1 +\\S+ +\\S+) +\\S+", "$1 -1"), magnetic);
        purposely("a term that is not the next one", combined, some(l -> l.matches(" +\\d+ +\\d+ .*"), word(1, "1")), magnetic);
        purposely("a term that is not the next one", original, some(l -> l.matches(" +[2-9] +\\d+ .*"), word(1, "7")), magnetic);
        purposely("a line that ends too early", original, some(l -> l.matches(" +\\d+ +\\d+ .*"), l -> l.replaceFirst("(\\S+)$", "\n$1")), magnetic);
        purposely("a word that is lost after a model", () -> original.get() + original.get(), first("^9{48}\n9{48}\n", "12 more\n"), magnetic);
        purposely("a line without the name of its model and a number after it", combined, some(l -> l.matches(" +\\d+ +\\d+ .*"), l -> l.replaceFirst("X\\d+ +1$", "5 6")), magnetic);
        purposely("Orekit never ends", combined, text -> text.substring(0, text.lastIndexOf('\n', text.length() - 2) + 1), magnetic);
        read("comments and quotes", combined, before("X1 ", "/ a comment\n// 'another"), magnetic);

        Reader solar = DamagedEnvironment::solar;
        purposely("a day further away than in any file", DamagedEnvironment::solar, first("^(DTC) \\d+", "$1 " + pick(List.of("1492", "2305"))), solar);
        for (int day : new int[] {400, 0, -7}) purposely("a day further away than in any file", DamagedEnvironment::solar, first("^(DTC \\d+) +\\d+", "$1 " + day), solar);
        // the last day of 2008 comes from a line for the day 0 of 2009
        purposely("a day further away than in any file", () -> solar(2_454_828), text -> text.replaceFirst("(?m)^DTC 2008 +366 .*\n", "").replaceFirst("(?m)^(DTC 2009) +1 ", "$1 0 "), solar);
        purposely("a day further away than in any file", DamagedEnvironment::solar, first("^(  \\d+ +\\d+) +\\d+", "$1 1234567"), solar);
        for (String day : List.of("99999999999999999999", "1e999", "-1e30")) purposely("a day further away than in any file", DamagedEnvironment::solar, first("^(  \\d+ +\\d+) +\\S+", "$1 " + day), solar);
        purposely("a number that is not finite", DamagedEnvironment::solar, on("", word(5, "NaN")), solar);
        purposely("a number that is not finite", DamagedEnvironment::solar, first("^(  \\d+ +\\d+) +\\S+", "$1 NaN"), solar);
        purposely("a second line for a date, which cannot be read", DamagedEnvironment::solar, first("^(DTC .*)( +\\S+)$", "$1$2\n$1"), solar);
        purposely("a second line for a date, which cannot be read", DamagedEnvironment::solar, first("^(  \\d+ +\\d+ +\\S+)(.*)$", "$1$2\n$1 x"), solar);
        refused("a line of fluxes that does not start with a blank", DamagedEnvironment::solar, first("^  (\\d{4} )", "$1"), solar);
        read("a part of a day with a leap second", () -> solar(2_453_730), text -> text.replace("2453736.0", "2453736.7"), solar);

        Reader weather = DamagedEnvironment::weather;
        purposely("a line that is not one of a day, and does not count", DamagedEnvironment::weather, some(l -> l.length() == 130, l -> l + pick(List.of("0", " x")).replace(" ", "1")), weather);
        purposely("a second line for a date, which cannot be read", DamagedEnvironment::weather, text -> { String day = pick(text.lines().filter(l -> l.length() == 130).toList()); return text.replace(day, day + "\n" + day.substring(0, 113) + "    x" + day.substring(118)); }, weather);
        purposely("a number that is not finite", DamagedEnvironment::weather, some(l -> l.length() == 130, l -> l.substring(0, 113) + "  NaN" + l.substring(118)), weather);
        for (String start : List.of("BEGIN DAILY_PREDICTED", "BEGIN MONTHLY_FIT")) refused("no " + start, DamagedEnvironment::weather, first("^" + start + "\n", ""), weather);
        read("no BEGIN OBSERVED", DamagedEnvironment::weather, first("^BEGIN OBSERVED\n", ""), weather);

        purposely("a single month", DamagedEnvironment::forecast, text -> { String month = text.lines().filter(l -> l.matches("\\s*\\d{4}\\.\\d+ +[A-Z]{3} .*")).findFirst().orElseThrow(); return month + "\n"; }, DamagedEnvironment::forecast);

        Reader ocean = DamagedEnvironment::ocean;
        purposely("a place that cannot be read, whose site is lost", DamagedEnvironment::ocean, first("lon/lat: +\\S+", "lon/lat:   12.3x"), ocean);
        purposely("numbers without a site, which are lost", DamagedEnvironment::ocean, text -> text + "  1".repeat(11) + "\n", ocean);
        purposely("a latitude beyond a pole", DamagedEnvironment::ocean, first("(lon/lat: +\\S+) +\\S+", "$1 " + pick(List.of("95.5", "-271", "90.0001"))), ocean);
        purposely("a number that is not finite", DamagedEnvironment::ocean, first("(lon/lat: +\\S+) +\\S+", "$1 1e999"), ocean);
        purposely("no site", () -> "", text -> text, ocean);
        purposely("a line with too few numbers, whose last ones are divided", DamagedEnvironment::ocean, some(l -> l.matches("[ .\\d-]+") && l.length() > 70, l -> l.replaceFirst(" +\\S+$", "")), ocean);
        for (String last : List.of("1.5e12", "2E-03", "7e+12")) purposely("a line with too few numbers, whose last ones are divided", DamagedEnvironment::ocean, some(l -> l.matches("[ .\\d-]+") && l.length() > 70, l -> "  .1".repeat(9) + " " + last), ocean);
        for (String odd : List.of("1e999", "-1e400")) purposely("a number that is not finite", DamagedEnvironment::ocean, first("(lon/lat: +\\S+ +\\S+) +\\S+", "$1 " + odd), ocean);
        reportPurposes();
        GnssFilesParity.likeOrekit = false;
    }
}

package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.lang.reflect.InvocationTargetException;
import java.util.*;
import org.hipparchus.CalculusFieldElement;
import org.hipparchus.exception.MathRuntimeException;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.attitudes.*;
import org.orekit.errors.*;
import org.orekit.frames.Frame;
import org.orekit.orbits.*;
import org.orekit.rust.AttitudeFramesParity.Flight;
import org.orekit.rust.FieldCoordinateCases.*;
import org.orekit.rust.FrameTreeParity.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/**
 * Compares attitude laws at dates with derivatives, for satellites whose motion has derivatives too, with Orekit bit for bit: the value and every derivative of all types of numbers, of the attitude
 * with its rate and acceleration, of the rotation alone, and of what a law that points at the ground looks at. The laws, frames and satellites are those of AttitudeFramesParity. Argument: laws for
 * each type of number.
 */
public final class FieldAttitudeParity {
    private static final MethodHandle ATTITUDES = Native.bind("orekit_rs_framed_field_attitudes",
        FunctionDescriptor.of(JAVA_INT, ADDRESS, ADDRESS, JAVA_INT, ADDRESS, JAVA_LONG, JAVA_INT, ADDRESS, JAVA_INT, JAVA_DOUBLE, ADDRESS, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int ANSWER = 11, QUESTIONS = 6;

    private final EnvironmentCheck c = new EnvironmentCheck(99);
    private final SplittableRandom r = c.random;
    private final Map<String, long[]> met = new TreeMap<>();

    /** What is asked: 0 an attitude, 1 its rotation, 2 the target as it moves, 3 its position, 4 the yaw angle of a compensation. */
    record Question(int what, AbsoluteDate date, double[] shift, Pair to) { }

    /** Derivatives of any size for some numbers, a few of them zero. */
    private double[] varied(int size, double... values) {
        double[] x = new double[values.length * size];
        boolean fixed = r.nextInt(6) == 0;
        for (int i = 0; i < values.length; i++) for (int k = 0; k < size; k++) x[i * size + k] = k == 0 ? values[i] : fixed || r.nextInt(5) == 0 ? 0 : c.uniform(-1, 1) * (Math.abs(values[i]) + 1e-3);
        return x;
    }

    private static boolean expected(RuntimeException e) { return e instanceof OrekitException || e instanceof OrekitIllegalArgumentException || e instanceof MathRuntimeException; }

    @SuppressWarnings("unchecked")
    private <T extends CalculusFieldElement<T>> double[] answer(FieldKind<T> kind, Flight f, FieldPVCoordinatesProvider<T> satellite, Question q) {
        Results<T> out = new Results<>(kind);
        FieldAbsoluteDate<T> at = FieldCoordinateCases.at(kind, q.date, new Numbers<>(kind, q.shift).next());
        Frame to = q.to.orekit();
        int given = 0;
        try {
            switch (q.what) {
                case 0 -> { FieldAttitude<T> a = f.orekit().getAttitude(satellite, at, to); out.rotation(a.getRotation()); out.vector(a.getSpin()); out.vector(a.getRotationAcceleration()); out.put(a.getDate().durationFrom(at)); given = 11; }
                case 1 -> { out.rotation(f.orekit().getAttitudeRotation(satellite, at, to)); given = 4; }
                case 4 -> { out.put(((YawCompensation) f.orekit()).getYawAngle(satellite, at, to)); given = 1; }
                default -> {
                    var asked = GroundPointing.class.getDeclaredMethod(q.what == 2 ? "getTargetPV" : "getTargetPosition", FieldPVCoordinatesProvider.class, FieldAbsoluteDate.class, Frame.class);
                    asked.setAccessible(true);
                    Object got = asked.invoke(f.orekit(), satellite, at, to);
                    if (q.what == 2) out.place((FieldPVCoordinates<T>) got); else out.vector((FieldVector3D<T>) got);
                    given = q.what == 2 ? 9 : 3;
                }
            }
        } catch (InvocationTargetException e) {
            if (!(e.getCause() instanceof RuntimeException cause && expected(cause))) throw new IllegalStateException(e);
        } catch (ReflectiveOperationException e) { throw new IllegalStateException(e);
        } catch (RuntimeException e) { if (!expected(e)) throw e; }
        long[] n = met.computeIfAbsent(List.of("attitude", "rotation", "target", "target position", "yaw angle").get(q.what) + " of " + f.kind(), k -> new long[2]);
        n[given > 0 ? 0 : 1]++;
        for (int i = given; i < ANSWER; i++) out.put(kind.field.getZero().newInstance(Double.NaN));
        return out.row(ANSWER);
    }

    private <T extends CalculusFieldElement<T>> void compare(World world, FieldKind<T> kind, int trees, int laws) throws Exception {
        List<Flight> flights = new ArrayList<>();
        List<Question> questions = new ArrayList<>();
        List<FieldPVCoordinatesProvider<T>> satellites = new ArrayList<>();
        MemorySegment out = c.allocate((long) trees * laws * QUESTIONS * ANSWER * kind.size);
        AbsoluteDate start = AbsoluteDate.J2000_EPOCH.shiftedBy(c.uniform(-1e8, 6e8));
        for (int k = 0; k < trees; k++) {
            AbsoluteDate near = start.shiftedBy(r.nextInt(5) == 0 ? 0 : c.uniform(-1e6, 1e6));
            AttitudeFramesParity.flights(world, r, near, laws, (tree, all) -> {
                for (int i = 0; i < laws; i++) {
                    Flight f = all.flight();
                    TimeStampedPVCoordinates pv = switch (f.satellite()) {
                        case Orbit o -> o.getPVCoordinates();
                        case AbsolutePVCoordinates s -> s.getPVCoordinates();
                        default -> new TimeStampedPVCoordinates(near, PVCoordinates.ZERO);
                    };
                    int moves = f.satellite() instanceof Orbit ? 1 : f.satellite() instanceof AbsolutePVCoordinates ? 2 : 0;
                    double mu = f.satellite() instanceof Orbit o ? o.getMu() : Constants.EIGEN5C_EARTH_MU;
                    Vector3D p = pv.getPosition(), v = pv.getVelocity(), a = pv.getAcceleration();
                    double[] place = varied(kind.size, p.getX(), p.getY(), p.getZ(), v.getX(), v.getY(), v.getZ(), a.getX(), a.getY(), a.getZ());
                    Numbers<T> x = new Numbers<>(kind, place);
                    var state = new FieldPVCoordinates<>(x.vector(), x.vector(), x.vector());
                    var date = new FieldAbsoluteDate<>(kind.field, pv.getDate());
                    satellites.add(switch (moves) {
                        case 1 -> new FieldCartesianOrbit<>(new FieldPVCoordinates<>(state.getPosition(), state.getVelocity()), ((Orbit) f.satellite()).getFrame(), date, kind.field.getZero().newInstance(mu));
                        case 2 -> coasting(new FieldAbsolutePVCoordinates<>(((AbsolutePVCoordinates) f.satellite()).getFrame(), date, state));
                        default -> ((FrameAdapter) f.satellite()).toFieldPVCoordinatesProvider(kind.field);
                    });
                    List<Question> own = new ArrayList<>();
                    for (int q = 0; q < QUESTIONS; q++) {
                        AbsoluteDate at = !f.moments().isEmpty() && r.nextInt(4) == 0 ? f.moments().get(r.nextInt(f.moments().size())) : q > 0 && r.nextInt(4) == 0 ? own.get(r.nextInt(q)).date : near.shiftedBy(c.uniform(-1, 1) * (r.nextInt(4) == 0 ? 1e5 : 1000));
                        own.add(new Question(f.ground() && f.orekit() instanceof GroundPointing && r.nextBoolean() ? r.nextInt(f.orekit() instanceof YawCompensation ? 5 : 4) : r.nextInt(2), at, varied(kind.size, 0), all.frame()));
                    }
                    MemorySegment asked = c.arena.allocate(JAVA_INT, 2L * QUESTIONS), dates = c.allocate(2L * QUESTIONS);
                    for (int q = 0; q < QUESTIONS; q++) {
                        asked.setAtIndex(JAVA_INT, 2L * q, own.get(q).what);
                        asked.setAtIndex(JAVA_INT, 2L * q + 1, own.get(q).to.rust());
                        FieldCoordinateCases.write(dates, 2L * q, own.get(q).date);
                    }
                    MemorySegment part = out.asSlice(8L * flights.size() * QUESTIONS * ANSWER * kind.size, 8L * QUESTIONS * ANSWER * kind.size), begin = c.allocate(2);
                    FieldCoordinateCases.write(begin, 0, pv.getDate());
                    part.fill((byte) 0);
                    int rc;
                    try {
                        rc = (int) ATTITUDES.invokeExact(tree.handle, world.ephemeris.handle, kind.code, c.arena.allocateFrom(JAVA_LONG, f.rust().code()), (long) f.rust().code().length, f.source(), begin, moves, mu,
                            c.arena.allocateFrom(JAVA_DOUBLE, place), (long) QUESTIONS, asked, dates, c.rows(QUESTIONS, i2 -> own.get(i2).shift), part);
                    } catch (Throwable e) { throw RustTroposphere.wrap(e); }
                    if ((rc == 0) != (f.orekit() != null)) c.expect("both make the law " + f.kind(), false);
                    flights.add(f);
                    questions.addAll(own);
                }
            });
        }
        c.compare("attitude laws, " + kind.name, questions.size(), out, i -> {
            Flight f = flights.get(i / QUESTIONS);
            // Orekit's laws without torque keep many steps
            if (i % QUESTIONS == QUESTIONS - 1) flights.set(i / QUESTIONS, null);
            if (Boolean.getBoolean("names")) System.out.println("NAME " + kind.name + " " + i + " " + f.kind() + " " + questions.get(i).what + " " + questions.get(i).to.orekit() + " " + f.satellite().getClass().getSimpleName() + Arrays.toString(Arrays.copyOf(f.rust().code(), 5)));
            return f.orekit() == null ? new double[ANSWER * kind.size] : answer(kind, f, satellites.get(i / QUESTIONS), questions.get(i));
        });
    }

    /** The same place, whose position Orekit does not take into another frame. */
    private static <T extends CalculusFieldElement<T>> FieldPVCoordinatesProvider<T> coasting(FieldAbsolutePVCoordinates<T> state) {
        return new FieldPVCoordinatesProvider<>() {
            @Override public TimeStampedFieldPVCoordinates<T> getPVCoordinates(FieldAbsoluteDate<T> date, Frame to) { return state.getPVCoordinates(date, to); }
            @Override public FieldVector3D<T> getPosition(FieldAbsoluteDate<T> date, Frame to) {
                FieldVector3D<T> position = state.getPosition(date, state.getFrame());
                return to == state.getFrame() ? position : state.getFrame().getStaticTransformTo(to, date).transformPosition(position);
            }
        };
    }

    public static void main(String[] args) throws Exception {
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 200, laws = 14;
        var data = Setup.orekitData();
        FieldAttitudeParity p = new FieldAttitudeParity();
        TimeScale tdb = TimeScalesFactory.getTDB();
        try (World world = new World(data, new AbsoluteDate(1990, 1, 1, tdb), new AbsoluteDate(2149, 12, 1, tdb))) {
            for (FieldKind<?> kind : FieldOrbitParity.kinds()) p.compare(world, kind, Math.max(1, n / laws), laws);
        }
        p.met.forEach((name, k) -> System.out.printf("  %s: %d, none %d%n", name, k[0], k[1]));
        p.c.finish();
    }
}

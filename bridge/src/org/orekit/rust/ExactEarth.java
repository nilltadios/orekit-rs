package org.orekit.rust;

import java.lang.reflect.Method;
import java.util.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.orekit.frames.*;
import org.orekit.time.*;
import org.orekit.utils.IERSConventions;

/**
 * Orekit's GCRF to ITRF transform (IERS 2010) with every interpolating layer removed once, up front.
 * It is what FramesFactory.getNonInterpolatingTransform computes, except that with ocean tides that
 * method still takes UT1 through an hourly cache of tidal corrections; here UT1 is uncached too.
 */
final class ExactEarth implements TransformProvider {
    private final TransformProvider cirf, tirf, itrf;
    private final TimeScalarFunction era;
    private final boolean direct;
    final TimeScale ut1;
    /** One date is often asked for many times in a row. */
    private final ThreadLocal<Transform> last = new ThreadLocal<>();
    /** The dates before it: whoever tries many orbits from one start asks for most of them again. */
    private final ThreadLocal<Map<AbsoluteDate, Transform>> known = ThreadLocal.withInitial(() -> new LinkedHashMap<>(16, 0.75f, true) {
        @Override protected boolean removeEldestEntry(Map.Entry<AbsoluteDate, Transform> e) { return size() > 1000; }
    });

    ExactEarth(boolean tides) throws Exception { this(tides, false); }

    /**
     * @param direct whether transforms with derivatives are composed of those of the frames between, which works without tides
     * only, or are the plain transform with its rates; the last bits differ
     */
    ExactEarth(boolean tides, boolean direct) throws Exception {
        if (tides && direct) throw new IllegalArgumentException("with tides the angle of the original has no cache");
        this.direct = direct;
        Frame f = FramesFactory.getITRF(IERSConventions.IERS_2010, !tides);
        itrf = peel(f); tirf = peel(f.getParent()); cirf = peel(f.getParent().getParent());
        EOPHistory h = FramesFactory.getEOPHistory(IERSConventions.IERS_2010, !tides);
        // that method turns tides on even for a history built without them, so call it only when they are wanted
        EOPHistory history = tides ? h.getEOPHistoryWithoutCachedTidalCorrection() : h;
        UTCScale utc = TimeScalesFactory.getUTC();
        ut1 = new TimeScale() {
            public TimeOffset offsetFromTAI(AbsoluteDate d) { return utc.offsetFromTAI(d).add(new TimeOffset(history.getUT1MinusUTC(d))); }
            public <T extends org.hipparchus.CalculusFieldElement<T>> T offsetFromTAI(FieldAbsoluteDate<T> d) { throw new UnsupportedOperationException(); }
            public String getName() { return "UT1"; }
        };
        era = IERSConventions.IERS_2010.getEarthOrientationAngleFunction(ut1, TimeScalesFactory.getTAI());
    }

    static TransformProvider peel(Frame f) throws Exception {
        Method m = FramesFactory.class.getDeclaredMethod("peel", TransformProvider.class);
        m.setAccessible(true);
        return (TransformProvider) m.invoke(null, f.getTransformProvider());
    }

    @Override public Transform getTransform(AbsoluteDate d) {
        Transform t = last.get();
        if (t == null || !t.getDate().equals(d)) last.set(t = known.get().computeIfAbsent(d, this::compute));
        return t;
    }

    private Transform compute(AbsoluteDate d) {
        Transform spin = new Transform(d, new Rotation(Vector3D.PLUS_K, era.value(d), RotationConvention.FRAME_TRANSFORM), tirf.getTransform(d).getRotationRate());
        return new Transform(d, cirf.getTransform(d), new Transform(d, spin, itrf.getTransform(d)));
    }

    @Override public <T extends org.hipparchus.CalculusFieldElement<T>> FieldTransform<T> getTransform(FieldAbsoluteDate<T> d) {
        if (direct) return new FieldTransform<>(d, cirf.getTransform(d), new FieldTransform<>(d, tirf.getTransform(d), itrf.getTransform(d)));
        // the time derivative is that of the plain transform
        AbsoluteDate date = d.toAbsoluteDate();
        return new FieldTransform<>(d.getField(), getTransform(date)).shiftedBy(d.durationFrom(date));
    }
}

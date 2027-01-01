package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.Path;
import java.util.*;
import org.orekit.data.DataContext;
import org.orekit.frames.*;
import org.orekit.time.*;
import org.orekit.utils.*;

import static java.lang.foreign.ValueLayout.*;

/** Compares Earth orientation parameters that are predicted from the last months or years of the data ({@code EOPFitter}, {@code PredictedEOPHistory}) with Orekit bit for bit: the fitted curves, the new days, and values in between. */
public final class EopPredictionParity {
    private static final MethodHandle EXTENDED = Native.bind("orekit_rs_eop_extended",
        FunctionDescriptor.of(JAVA_LONG, ADDRESS, JAVA_LONG, JAVA_LONG, JAVA_INT, ADDRESS, JAVA_DOUBLE, JAVA_LONG, ADDRESS, ADDRESS, ADDRESS, ADDRESS));
    private static final int FIT = 12, NEW = 12, CURVE = 24;
    static final SplittableRandom r = Seeds.random(31);
    static long compared, differ;

    record Fit(double memory, double rms, int degree, double... rates) { SingleParameterFitter orekit() { return new SingleParameterFitter(memory, rms, degree, rates); } }

    static Fit fit(boolean ut1) {
        double sun = SingleParameterFitter.SUN_PULSATION, moon = SingleParameterFitter.MOON_DRACONIC_PULSATION, day = Constants.JULIAN_DAY;
        double[] usual = {sun, 2 * sun, 3 * sun, moon, 2 * moon, 3 * moon};
        return switch (r.nextInt(4)) {
            case 0 -> new Fit((ut1 ? 6 : 12) * day, 1.0e-12, 3, usual);
            case 1 -> new Fit(60 * day, 1.0e-12, 3, usual);
            default -> new Fit(Math.pow(10, 2.5 * r.nextDouble()) * day, r.nextInt(3) == 0 ? 1e-9 : 1e-12, r.nextInt(5), Arrays.stream(usual).filter(x -> r.nextInt(3) > 0).toArray());
        };
    }

    static void same(String what, double java, double rust) {
        compared++;
        if (Double.doubleToLongBits(java) != Double.doubleToLongBits(rust) && differ++ < 5) System.out.println("  " + what + ": Orekit " + java + ", Rust " + rust);
    }

    static double[] curve(SecularAndHarmonic s) { return s.getFittedParameters(); }

    /** Orekit interpolates the corrections by tides, which the port computes. */
    static EOPHistory uncached(EOPHistory h) { return h.cachesTidalCorrection() ? h.getEOPHistoryWithoutCachedTidalCorrection() : h; }

    public static void main(String[] args) throws Throwable {
        int passes = args.length > 0 ? Integer.parseInt(args[0]) : 30, failures = 0;
        Path data = Setup.orekitData();
        TimeScales scales = DataContext.getDefault().getTimeScales();
        // the usual ones are those of Orekit
        double day = Constants.JULIAN_DAY;
        Map<SingleParameterFitter, Double> usual = Map.of(SingleParameterFitter.createDefaultDut1FitterShortTermPrediction(), 6 * day, SingleParameterFitter.createDefaultDut1FitterLongTermPrediction(), 60 * day,
            SingleParameterFitter.createDefaultPoleFitterShortTermPrediction(), 12 * day, SingleParameterFitter.createDefaultPoleFitterLongTermPrediction(), 60 * day,
            SingleParameterFitter.createDefaultNutationFitterShortTermPrediction(), 12 * day, SingleParameterFitter.createDefaultNutationFitterLongTermPrediction(), 60 * day);
        for (IERSConventions c : IERSConventions.values()) for (boolean tides : new boolean[] {false, true}) try (RustContext ctx = RustEarthFrames.context(data, c, tides)) {
            compared = differ = 0;
            EOPHistory whole = FramesFactory.getEOPHistory(c, !tides);
            int refused = 0;
            for (int k = 0; k < passes; k++) {
                List<EOPEntry> all = whole.getEntries();
                // the data have leap seconds in 2012, 2015 and 2017
                int length = r.nextInt(8) == 0 ? r.nextInt(4, 30) : r.nextInt(30, 1500), from = r.nextInt(all.size() - length), to = from + length;
                EOPHistory raw = uncached(new EOPHistory(c, 3, all.subList(from, to), !tides, scales));
                List<Fit> fits = new ArrayList<>();
                for (int i = 0; i < 5; i++) fits.add(fit(i == 0));
                if (k < 6) {
                    var fitters = new ArrayList<>(usual.entrySet());
                    var chosen = fitters.get(k);
                    fits.set(0, new Fit(chosen.getValue(), 1e-12, 3, fit(true).rates));
                    // compared by what they give
                    double[] a = curve(chosen.getKey().fit(raw, EOPEntry::getX)), b = curve(new SingleParameterFitter(chosen.getValue(), 1e-12, 3, SingleParameterFitter.SUN_PULSATION, 2 * SingleParameterFitter.SUN_PULSATION, 3 * SingleParameterFitter.SUN_PULSATION,
                        SingleParameterFitter.MOON_DRACONIC_PULSATION, 2 * SingleParameterFitter.MOON_DRACONIC_PULSATION, 3 * SingleParameterFitter.MOON_DRACONIC_PULSATION).fit(raw, EOPEntry::getX));
                    if (!Arrays.equals(a, b)) throw new IllegalStateException("another usual fitter");
                }
                double seconds = (r.nextInt(5) == 0 ? r.nextInt(-3, 3) : r.nextInt(200)) * day * (r.nextBoolean() ? 1 : r.nextDouble());
                EOPHistory java = null;
                RuntimeException thrown = null;
                EOPFittedModel model = null;
                try {
                    model = new EOPFitter(fits.get(0).orekit(), fits.get(1).orekit(), fits.get(2).orekit(), fits.get(3).orekit(), fits.get(4).orekit()).fit(raw);
                    java = uncached(new PredictedEOPHistory(raw, seconds, model));
                } catch (RuntimeException e) { refused++; java = null; thrown = e; }
                List<AbsoluteDate> dates = new ArrayList<>();
                AbsoluteDate first = all.get(from).getDate(), last = all.get(to - 1).getDate();
                for (int i = 0; i < 60; i++) dates.add(i < 10 ? first.shiftedBy(r.nextDouble() * last.durationFrom(first)) : last.shiftedBy((r.nextDouble() * 1.1 - 0.05) * (seconds + 3 * day)));
                try (Arena arena = Arena.ofConfined()) {
                    MemorySegment how = arena.allocate(JAVA_DOUBLE, 5 * FIT), curves = arena.allocate(JAVA_DOUBLE, 5 * CURVE), added = arena.allocate(JAVA_DOUBLE, 210L * NEW), values = arena.allocate(JAVA_DOUBLE, 6L * dates.size());
                    for (int i = 0; i < 5; i++) {
                        Fit f = fits.get(i);
                        how.setAtIndex(JAVA_DOUBLE, i * FIT, f.memory);
                        how.setAtIndex(JAVA_DOUBLE, i * FIT + 1, f.rms);
                        how.setAtIndex(JAVA_LONG, i * FIT + 2, f.degree);
                        how.setAtIndex(JAVA_LONG, i * FIT + 3, f.rates.length);
                        MemorySegment.copy(f.rates, 0, how, JAVA_DOUBLE, 8L * (i * FIT + 4), f.rates.length);
                    }
                    long n = (long) EXTENDED.invokeExact(ctx.handle, (long) from, (long) to, tides ? 1 : 0, how, seconds, (long) dates.size(), RustTles.epochs(arena, dates), curves, added, values);
                    same("pass " + k + ": days", java == null ? -1 : java.getEntries().size(), n);
                    String other = thrown != null && n < 0 ? RustErrors.difference(thrown, ctx, false) : null;
                    if (other != null) { differ++; System.out.println(other); }
                    if (java == null || n < 0) continue;
                    double[][] want = {curve(model.getDUT1()), curve(model.getXp()), curve(model.getYp()), curve(model.getDx()), curve(model.getDy())};
                    for (int i = 0; i < 5; i++) for (int j = 0; j < want[i].length; j++) same("curve " + i, want[i][j], curves.getAtIndex(JAVA_DOUBLE, i * CURVE + j));
                    for (int i = length; i < n; i++) {
                        EOPEntry e = java.getEntries().get(i);
                        double[] a = {e.getDate().durationFrom(first), e.getUT1MinusUTC(), e.getLOD(), e.getX(), e.getY(), e.getXRate(), e.getYRate(), e.getDx(), e.getDy(), e.getDdPsi(), e.getDdEps(), e.getITRFType().getYear() + 65536 * e.getEopDataType().ordinal()};
                        for (int j = 0; j < NEW; j++) same("day " + (i - length) + ", value " + j, a[j], added.getAtIndex(JAVA_DOUBLE, (long) (i - length) * NEW + j));
                    }
                    for (int i = 0; i < dates.size(); i++) {
                        AbsoluteDate d = dates.get(i);
                        PoleCorrection p = java.getPoleCorrection(d);
                        double[] o = java.getNonRotatingOriginNutationCorrection(d), a = {java.getUT1MinusUTC(d), java.getLOD(d), p.getXp(), p.getYp(), o[0], o[1]};
                        for (int j = 0; j < 6; j++) same("value " + j + " at " + d, a[j], values.getAtIndex(JAVA_DOUBLE, 6L * i + j));
                    }
                }
            }
            if (differ != 0) failures++;
            System.out.printf("%s %s %s tides: %d histories, %d without a prediction; %,d values, %,d differ%n", differ == 0 ? "PASS" : "FAIL", c, tides ? "with" : "without", passes, refused, compared, differ);
        }
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " TESTS FAILED, VALUES DIFFER");
        System.exit(failures == 0 ? 0 : 1);
    }
}

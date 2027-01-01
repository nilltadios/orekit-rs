package org.orekit.rust;

import java.util.*;
import java.util.regex.Pattern;
import java.util.stream.*;
import org.orekit.bodies.JPLEphemeridesLoader;
import org.orekit.files.ilrs.CRDParser;
import org.orekit.files.rinex.observation.RinexObservationParser;
import org.orekit.forces.gravity.potential.GravityFieldFactory;
import org.orekit.frames.*;
import org.orekit.gnss.antenna.AntexLoader;
import org.orekit.models.earth.atmosphere.data.*;
import org.orekit.models.earth.displacement.OceanLoadingCoefficientsBLQFactory;
import org.orekit.models.earth.ionosphere.KlobucharIonoCoefficientsLoader;
import org.orekit.models.earth.troposphere.ViennaModelCoefficientsLoader;
import org.orekit.time.*;

/**
 * Compares the names by which files are found with the regular expressions of Orekit's loaders, for names like those in use and copies of them with changes.
 * Arguments: the number of names for each kind.
 */
public final class DataNamesParity {
    /** A name that a kind of file has, or one like it. */
    record Kind(String name, Pattern pattern, List<String> examples) {
        Kind(String name, String pattern, String... examples) { this(name, Pattern.compile(pattern), List.of(examples)); }
    }

    /** Some names in Orekit are private. */
    static String hidden(Class<?> c, String field) throws ReflectiveOperationException {
        var f = c.getDeclaredField(field);
        f.setAccessible(true);
        return (String) f.get(null);
    }

    /** In the order of the Rust side. */
    static List<Kind> kinds() throws Exception {
        List<Kind> all = new ArrayList<>(List.of(
            new Kind("tai-utc.dat", TAIUTCDatFilesLoader.DEFAULT_SUPPORTED_NAMES, "tai-utc.dat"),
            new Kind("UTC-TAI.history", hidden(UTCTAIHistoryFilesLoader.class, "SUPPORTED_NAMES"), "UTC-TAI.history"),
            new Kind("LeapSecond.dat", AGILeapSecondFilesLoader.DEFAULT_SUPPORTED_NAMES, "LeapSecond.dat"),
            new Kind("itrf-versions.conf", ITRFVersionLoader.SUPPORTED_NAMES, "itrf-versions.conf", "itrf-versions-conf"),
            new Kind("ICGEM", GravityFieldFactory.ICGEM_FILENAME, "eigen-6s.gfc", ".gfc", "g007_eigen_coef", "g007_eigen_05c_coef", "g12_eigen-cg03c_coef"),
            new Kind("SHM", GravityFieldFactory.SHM_FILENAME, "eigen_cg03c_coef", "eigen-5c_coef"),
            new Kind("EGM", GravityFieldFactory.EGM_FILENAME, "egm96_to360.ascii", "EGM2008_to2190_TideFree", "Egm008_to2"),
            new Kind("GRGS", GravityFieldFactory.GRGS_FILENAME, "grim5_C1.dat", "grim4_s4_gr"),
            new Kind("SHA", GravityFieldFactory.SHA_FILENAME, "sha.grgm1200b_sigma", "sha."),
            new Kind("FES coefficients", GravityFieldFactory.FES_CNM_SNM_FILENAME, "fes2004_Cnm-Snm.dat", "fes2004_Cnm-Snm_dat"),
            new Kind("FES heights", GravityFieldFactory.FES_CHAT_EPSILON_FILENAME, "fes2004.dat", "fes4xdat"),
            new Kind("FES amplitudes", GravityFieldFactory.FES_HF_FILENAME, "hf-fes2004.dat"),
            new Kind("DE", JPLEphemeridesLoader.DEFAULT_DE_SUPPORTED_NAMES, "lnxp1900.405", "unxm3000p3000.431", "lnxm13000p17000.441"),
            new Kind("DE of 2021", JPLEphemeridesLoader.DEFAULT_DE_2021_SUPPORTED_NAMES, "linux_p1550p2650.440", "linux_m13000p17000.441"),
            new Kind("INPOP", JPLEphemeridesLoader.DEFAULT_INPOP_SUPPORTED_NAMES, "inpop19a_TDB_m100_p100_bigendian.dat", "inpop.dat"),
            new Kind("IGRF", "^IGRF\\.COF$", "IGRF.COF"),
            new Kind("WMM", "^WMM\\.COF$", "WMM.COF"),
            new Kind("CSSI", CssiSpaceWeatherData.DEFAULT_SUPPORTED_NAMES, "SpaceWeather-All-v1.2.txt", "SW-Last5Years.txt", "SpaceW-All.txt", "SWeather-.txt"),
            new Kind("SOLFSMY", JB2008SpaceEnvironmentData.DEFAULT_SUPPORTED_NAMES_SOLFSMY, "SOLFSMY.TXT", "SOLFSMY_trunc.txt"),
            new Kind("DTCFILE", JB2008SpaceEnvironmentData.DEFAULT_SUPPORTED_NAMES_DTC, "DTCFILE.TXT", "DTCFILE_TXT"),
            new Kind("Marshall", MarshallSolarActivityFutureEstimation.DEFAULT_SUPPORTED_NAMES, "Jul2021F10.txt", "Mar2010F10-prd.TXT", "jan2001f10_prd.txt"),
            new Kind("SEM", hidden(org.orekit.gnss.SEMParser.class, "DEFAULT_SUPPORTED_NAMES"), "current.al3", ".al3"),
            new Kind("YUMA", hidden(org.orekit.gnss.YUMAParser.class, "DEFAULT_SUPPORTED_NAMES"), "001.alm", ".alm"),
            new Kind("ANTEX", AntexLoader.DEFAULT_ANTEX_SUPPORTED_NAMES, "igs14.atx", "igs14_2000.atx"),
            new Kind("BLQ", OceanLoadingCoefficientsBLQFactory.DEFAULT_BLQ_SUPPORTED_NAMES, "hardisp.blq", "a.blq"),
            new Kind("RINEX 2", RinexObservationParser.DEFAULT_RINEX_2_NAMES, "jnu10110.17o", "zimm032a15.19O"),
            new Kind("RINEX 3", RinexObservationParser.DEFAULT_RINEX_3_NAMES, "ZIMM00CHE_R_20190320000_15M_30S_MO.rnx"),
            new Kind("CRD", CRDParser.DEFAULT_CRD_SUPPORTED_NAMES, "lageos1_201802.frd", "a_20180201.npt", "a_b_2018020.np2", "0000_201802.frd", "abcdefghijkl_201802.frd"),
            new Kind("Klobuchar", KlobucharIonoCoefficientsLoader.DEFAULT_SUPPORTED_NAMES, "CGIM0.N", "CGIMM0..N", "CGIM0150.18N"),
            new Kind("Vienna", ViennaModelCoefficientsLoader.DEFAULT_SUPPORTED_NAMES, "VMF_*.H", "VMFF_\\*..H", "VMFG_20120101.H00"),
            new Kind("finals of 1980", FramesFactory.RAPID_DATA_PREDICTION_COLUMNS_1980_FILENAME, "finals.all", "finals."),
            new Kind("XML of 1980", FramesFactory.XML_1980_FILENAME, ":finals.daily.xml", "eopc04_20.2022-now.xml", "eopc04_08..xml"),
            new Kind("C04 of 1980", FramesFactory.EOPC04_1980_FILENAME, "eopc04_08.62", "eopc04.21"),
            new Kind("Bulletin B of 1980", FramesFactory.BULLETINB_1980_FILENAME, "bulletinb_IAU1980-216.txt", "bulletinb.270", "bulletinb-216.txt"),
            new Kind("Bulletin A of 1980", FramesFactory.BULLETINA_FILENAME, "bulletina-xxvi-040.txt", "bulletina-i-040.txt"),
            new Kind("CSV of 1980", FramesFactory.CSV_FILENAME, "eopc04_20.2022-now.csv", "bulletina.csv", "bulletinb-1.csv"),
            new Kind("finals of 2000", FramesFactory.RAPID_DATA_PREDICTION_COLUMNS_2000_FILENAME, "finals2000A.all", "finals2000A.daily"),
            new Kind("XML of 2000", FramesFactory.XML_2000_FILENAME, ":finals2000A.daily.xml", "eopc04_08_IAU2000.2022-now.xml"),
            new Kind("C04 of 2000", FramesFactory.EOPC04_2000_FILENAME, "eopc04_08_IAU2000.62", "eopc04.21"),
            new Kind("Bulletin B of 2000", FramesFactory.BULLETINB_2000_FILENAME, "bulletinb_IAU2000-216.txt", "bulletinb_IAU2000.216"),
            new Kind("Bulletin A of 2000", FramesFactory.BULLETINA_FILENAME, "bulletina-mdclxvi-040.txt"),
            new Kind("CSV of 2000", FramesFactory.CSV_FILENAME, "eopc04.csv", "bulletinb.csv")));
        return all;
    }

    /** Characters that patterns tell apart: letters and digits of other scripts, ends of lines, and those of the names. */
    static final String ODD = "0123456789abcxyzABCXYZoOdDtTpm.-_:*\\/ \n\r\u0085\u2028\u2029\u00e9\u0663\u212a\u0130\ud83d";

    static String changed(SplittableRandom r, String name, List<String> all) {
        StringBuilder s = new StringBuilder(name);
        for (int k = r.nextInt(3); k >= 0; k--) {
            int at = r.nextInt(s.length() + 1);
            String other = all.get(r.nextInt(all.size()));
            switch (r.nextInt(7)) {
                case 0 -> s.insert(at, odd(r));
                case 1 -> { if (at < s.length()) s.deleteCharAt(at); }
                case 2 -> { if (at < s.length()) s.replace(at, at + 1, odd(r)); }
                case 3 -> { if (at < s.length()) s.insert(at, s.charAt(at)); }
                case 4 -> { if (at < s.length() && Character.isDigit(s.charAt(at))) s.setCharAt(at, (char) ('0' + r.nextInt(10))); }
                case 5 -> { if (at < s.length()) s.setCharAt(at, Character.isUpperCase(s.charAt(at)) ? Character.toLowerCase(s.charAt(at)) : Character.toUpperCase(s.charAt(at))); }
                default -> { if (r.nextInt(4) == 0) s.replace(at, s.length(), other.substring(Math.min(r.nextInt(other.length() + 1), other.length()))); }
            }
        }
        return new String(s.toString().getBytes(java.nio.charset.StandardCharsets.UTF_8), java.nio.charset.StandardCharsets.UTF_8);
    }

    static String odd(SplittableRandom r) { char c = ODD.charAt(r.nextInt(ODD.length())); return Character.isSurrogate(c) ? "\ud83d\ude80" : "" + c; }

    public static void main(String[] args) throws Exception {
        List<Kind> kinds = kinds();
        List<String> examples = kinds.stream().flatMap(k -> k.examples.stream()).toList();
        int n = args.length > 0 ? Integer.parseInt(args[0]) : 20000;
        SplittableRandom r = Seeds.random(125_1);
        List<String> names = new ArrayList<>(examples);
        for (Kind k : kinds) for (int i = 0; i < n; i++) names.add(changed(r, k.examples.get(r.nextInt(k.examples.size())), examples));
        List<String> got = RustDataSet.kinds(names);
        long[] fit = new long[kinds.size()], differ = new long[kinds.size()];
        int shown = 0;
        for (int i = 0; i < names.size(); i++) {
            Set<Integer> rust = Arrays.stream(got.get(i).split(",")).filter(s -> !s.isEmpty()).map(Integer::valueOf).collect(Collectors.toSet());
            for (int k = 0; k < kinds.size(); k++) {
                boolean want = kinds.get(k).pattern.matcher(names.get(i)).matches();
                if (want) fit[k]++;
                if (want != rust.contains(k)) { differ[k]++; if (shown++ < 10) System.out.printf("  %s: %s %s%n", kinds.get(k).name, names.get(i), want ? "fits only in Orekit" : "fits only in Rust"); }
            }
        }
        Counted.values((long) names.size() * kinds.size());
        long bad = 0;
        for (int k = 0; k < kinds.size(); k++) {
            boolean ok = differ[k] == 0 && fit[k] > 2;
            System.out.printf("%s names of %s: %,d of %,d fit, %d differ%n", ok ? "PASS" : "FAIL", kinds.get(k).name, fit[k], names.size(), differ[k]);
            if (!ok) bad++;
        }
        System.out.println(bad == 0 ? "ALL IDENTICAL" : "VALUES DIFFER");
        if (bad > 0) System.exit(1);
    }
}

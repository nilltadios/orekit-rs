package org.orekit.rust;

import java.io.*;
import java.net.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.*;
import org.orekit.data.DataContext;
import org.orekit.errors.*;
import org.orekit.frames.*;
import org.orekit.gnss.metric.messages.ParsedMessage;
import org.orekit.gnss.metric.ntrip.*;
import org.orekit.gnss.metric.parser.*;

/**
 * Compares the client for casters with Orekit's {@code NtripClient}: both ask a server that this program starts, which gives both the same answers, good and damaged, in pieces, too late or not at all.
 * Compared are the source tables, the messages that observers hear, bit for bit, what each request says and how many there are, and the reasons why a stream ends.
 */
public final class NtripParity {
    /** An answer: its bytes, how long the server waits before it, and whether it leaves the connection open and silent after it. */
    record Answer(byte[] bytes, int delay, boolean silent) { Answer(byte[] bytes) { this(bytes, 0, false); } }

    /** A caster that answers the requests for each path one after the other. The last answer is given again and again. */
    static final class Caster implements AutoCloseable {
        final ServerSocket socket;
        final Map<String, List<Answer>> answers;
        final Map<String, List<String>> requests = new TreeMap<>();
        final List<Socket> open = new ArrayList<>();
        final ExecutorService threads = Executors.newCachedThreadPool(r -> { Thread t = new Thread(r); t.setDaemon(true); return t; });
        /** Answers as a SOCKS proxy first. */
        final boolean socks;

        Caster(Map<String, List<Answer>> answers, boolean socks) throws IOException {
            this.answers = answers;
            this.socks = socks;
            socket = new ServerSocket(0, 50, InetAddress.getByName("127.0.0.1"));
            threads.execute(() -> { try { while (true) { Socket s = socket.accept(); synchronized (open) { open.add(s); } threads.execute(() -> talk(s)); } } catch (IOException e) { /* closed */ } });
        }

        void talk(Socket s) {
            try {
                InputStream in = s.getInputStream();
                if (socks) {
                    in.readNBytes(in.readNBytes(2)[1]);
                    s.getOutputStream().write(new byte[] {5, 0});
                    byte[] head = in.readNBytes(4);
                    in.readNBytes((head[3] == 1 ? 4 : in.read()) + 2);
                    s.getOutputStream().write(new byte[] {5, 0, 0, 1, 0, 0, 0, 0, 0, 0});
                }
                StringBuilder all = new StringBuilder();
                while (all.indexOf("\r\n\r\n") < 0) { int b = in.read(); if (b < 0) break; all.append((char) b); }
                String[] lines = all.toString().split("\r\n");
                if (lines.length < 2) return;
                String path = lines[0].split(" ")[1];
                // what Java adds itself, and the order, do not count
                TreeSet<String> request = new TreeSet<>(Arrays.asList(lines).subList(1, lines.length));
                request.removeIf(l -> l.startsWith("Proxy-Connection"));
                request.add(lines[0]);
                int n;
                synchronized (requests) {
                    List<String> list = requests.computeIfAbsent(path, p -> new ArrayList<>());
                    list.add(String.join(" / ", request).replaceAll(":" + socket.getLocalPort(), ":PORT"));
                    n = list.size();
                }
                List<Answer> list = answers.getOrDefault(path.replaceFirst("http://[^/]*", ""), List.of(new Answer("HTTP/1.1 404 Not Found\r\n\r\n".getBytes())));
                Answer a = list.get(Math.min(n, list.size()) - 1);
                if (a.delay > 0) Thread.sleep(a.delay);
                OutputStream out = s.getOutputStream();
                Random r = new Random(a.bytes.length);
                int most = List.of(7, 100, 1500, 100000).get(r.nextInt(4));
                for (int at = 0; at < a.bytes.length;) { int size = Math.min(a.bytes.length - at, a.bytes.length > 5000 && most < 100 ? 1500 : 1 + r.nextInt(most)); out.write(a.bytes, at, size); out.flush(); at += size; }
                if (a.silent) return;
                // what was not read would reset the connection
                s.shutdownOutput();
                while (in.read() >= 0) { /* until the client closes it */ }
                s.close();
            } catch (IOException | InterruptedException e) { /* the client is gone */ }
        }

        @Override public void close() throws IOException { socket.close(); threads.shutdownNow(); synchronized (open) { for (Socket s : open) s.close(); } }
    }

    static RustContext ctx;
    static Frame gcrf;
    static long compared, differ;
    /** How long Orekit and the port took for the last comparison (s). */
    static final double[] lasted = new double[2];
    static int failures;

    static String hex(double x) { return Double.isNaN(x) ? "NaN" : Long.toHexString(Double.doubleToRawLongBits(x)); }

    static final class Text {
        final StringBuilder all = new StringBuilder();
        Text line(String name) { all.append('\n').append(name); return this; }
        Text text(Object... o) { for (Object x : o) all.append('|').append(x); return this; }
        Text number(double... v) { for (double x : v) all.append('|').append(hex(x)); return this; }
    }

    /** As the other side writes a message. */
    static String message(ParsedMessage m) {
        long[][] orbit = {null};
        double[] values;
        try { values = GnssMessageParity.values(m, orbit); } catch (Exception e) { throw new IllegalStateException(e); }
        Text t = new Text().text(m.getTypeCode()).number(values).text("orbit");
        if (orbit[0] != null) for (long x : orbit[0]) t.text(Long.toUnsignedString(x));
        return t.all.toString();
    }

    static String why(RuntimeException e, String table) {
        if (e instanceof NumberFormatException || e instanceof IndexOutOfBoundsException) return "table";
        if (e instanceof IllegalArgumentException && !(e instanceof OrekitIllegalArgumentException)) return "no streams";
        if (!(e instanceof OrekitException o)) return e.toString();
        Object[] parts = o.getParts();
        return switch ((OrekitMessages) o.getSpecifier()) {
            case CANNOT_PARSE_SOURCETABLE, CANNOT_PARSE_GNSS_DATA -> "network";
            case FAILED_AUTHENTICATION -> "authentication";
            case CONNECTION_ERROR -> "refused " + parts[1];
            case UNEXPECTED_CONTENT_TYPE -> "type " + parts[0];
            case MISSING_HEADER -> "no flags";
            case SOURCETABLE_PARSE_ERROR -> "table " + parts[1] + " " + parts[2];
            case UNKNOWN_CARRIER_PHASE_CODE, UNKNOWN_NAVIGATION_SYSTEM, UNKNOWN_DATA_FORMAT, UNKNOWN_AUTHENTICATION_METHOD -> "table";
            case MOUNPOINT_ALREADY_CONNECTED -> "started " + parts[0];
            case STREAM_REQUIRES_NMEA_FIX -> "no fix";
            case END_OF_ENCODED_MESSAGE -> "end";
            case UNKNOWN_ENCODED_MESSAGE_NUMBER -> "unknown";
            default -> o.getSpecifier().toString();
        };
    }

    static String last(java.util.function.Supplier<String> s) { try { return s.get(); } catch (IndexOutOfBoundsException e) { return ""; } }

    static void table(SourceTable t, Text out) {
        out.line("table").text(t.getNtripFlags());
        for (CasterRecord c : t.getCasters())
            out.line("caster").text(c.getHostOrIPAddress(), c.getPort(), c.getSourceIdentifier(), c.getOperator(), c.canReceiveNMEA(), c.getCountry()).number(c.getLatitude(), c.getLongitude())
                .text(c.getFallbackHostOrIPAddress(), c.getFallbackPort(), c.getMisc());
        for (NetworkRecord n : t.getNetworks())
            out.line("network").text(n.getNetworkIdentifier(), n.getOperator(), n.getAuthentication().ordinal(), n.areFeesRequired(), last(n::getNetworkInfoAddress), last(n::getStreamInfoAddress),
                last(n::getRegistrationAddress), n.getMisc());
        for (DataStreamRecord s : t.getDataStreams()) {
            out.line("stream").text(s.getMountPoint(), s.getSourceIdentifier(), s.getFormat().ordinal());
            for (StreamedMessage m : s.getFormatDetails()) out.text(m.getId(), m.getRate());
            out.text(s.getCarrierPhase().ordinal());
            for (NavigationSystem x : s.getNavigationSystems()) out.text(x.ordinal());
            out.text(s.getNetwork(), s.getCountry()).number(s.getLatitude(), s.getLongitude()).text(s.isNMEARequired(), s.isNetworked(), s.getGenerator(), s.getCompressionEncryption(),
                s.getAuthentication().ordinal(), s.areFeesRequired(), s.getBitRate(), s.getMisc());
        }
    }

    /** Does with Orekit what {@link RustNtrip#run} does. */
    static String orekit(List<String> lines) throws Exception {
        Text out = new Text();
        Map<String, StringBuilder> heard = new TreeMap<>();
        NtripClient client = null;
        for (String line : lines) {
            String[] w = line.split("\t", -1);
            RuntimeException failed = null;
            switch (w[0]) {
                case "server" -> { client = new NtripClient(w[1], Integer.parseInt(w[2]), DataContext.getDefault().getTimeScales(), 20, gcrf, gcrf); client.setTimeout(Integer.parseInt(w[3])); }
                case "proxy" -> client.setProxy(w[1].equals("1") ? Proxy.Type.HTTP : Proxy.Type.SOCKS, w[2], Integer.parseInt(w[3]));
                case "secret" -> Authenticator.setDefault(new Authenticator() { @Override protected PasswordAuthentication getPasswordAuthentication() { return new PasswordAuthentication(w[1], w[2].toCharArray()); } });
                case "retries" -> client.setReconnectParameters(Double.parseDouble(w[1]), Double.parseDouble(w[2]), Integer.parseInt(w[3]));
                case "fix" -> {
                    double[] x = Arrays.stream(w).skip(3).mapToDouble(Double::parseDouble).toArray();
                    client.setFix(Integer.parseInt(w[1]), Integer.parseInt(w[2]), x[0], x[1], x[2], x[3], x[4]);
                    var gga = NtripClient.class.getDeclaredMethod("getGGA");
                    gga.setAccessible(true);
                    out.line("fix").text(gga.invoke(client));
                }
                case "observe" -> client.addObserver(Integer.parseInt(w[2]), w.length > 3 ? w[3] : null, (mount, m) -> { synchronized (heard) { heard.computeIfAbsent(w[1] + " " + mount, k -> new StringBuilder()).append(message(m)); } });
                case "empty" -> { /* Orekit cannot skip them */ }
                case "table" -> { try { table(client.getSourceTable(), out); } catch (RuntimeException e) { out.line("table").text(why(e, line)); } }
                case "start" -> { try { client.startStreaming(w[1], w[2].equals("1") ? Type.IGS_SSR : Type.RTCM, w[3].equals("1"), w[4].equals("1")); } catch (RuntimeException e) { failed = e; } }
                case "wait" -> {
                    var field = NtripClient.class.getDeclaredField("executorService");
                    field.setAccessible(true);
                    ExecutorService service = (ExecutorService) field.get(client);
                    if (service != null) { service.shutdown(); if (!service.awaitTermination(60, TimeUnit.SECONDS)) throw new IllegalStateException("does not end"); }
                }
                case "stop" -> { try { client.stopStreaming(Integer.parseInt(w[1])); } catch (RuntimeException e) { failed = e; } }
                case "check" -> { try { client.checkException(); } catch (RuntimeException e) { failed = e; } }
                default -> throw new IllegalArgumentException(line);
            }
            if (Set.of("start", "stop", "check").contains(w[0])) out.line(w[0]).text(failed == null ? "good" : why(failed, line));
        }
        synchronized (heard) { heard.forEach((name, all) -> out.line("heard").text(name).text(all)); }
        return out.all.toString();
    }

    static void compare(String what, Map<String, List<Answer>> answers, String host, int timeout, int proxy, String... lines) throws Exception { compare(what, answers, answers, host, timeout, proxy, lines); }

    static void compare(String what, Map<String, List<Answer>> toOrekit, Map<String, List<Answer>> toRust, String host, int timeout, int proxy, String... lines) throws Exception {
        List<String> said = new ArrayList<>();
        List<Map<String, List<String>>> asked = new ArrayList<>();
        for (boolean rust : new boolean[] {false, true}) {
            try (Caster caster = new Caster(rust ? toRust : toOrekit, proxy == 2)) {
                int port = caster.socket.getLocalPort();
                List<String> all = new ArrayList<>(List.of("server\t" + (proxy > 0 ? "caster.example" : host) + "\t" + (proxy > 0 ? 2101 : port) + "\t" + timeout));
                if (proxy > 0) all.add("proxy\t" + proxy + "\t127.0.0.1\t" + port);
                all.addAll(List.of(lines));
                long start = System.nanoTime();
                said.add(rust ? RustNtrip.run(ctx, all) : orekit(all));
                lasted[rust ? 1 : 0] = 1e-9 * (System.nanoTime() - start);
                synchronized (caster.requests) { asked.add(new TreeMap<>(caster.requests)); }
            }
        }
        if (RECORD != null) record(what, toRust, proxy == 2, host, timeout, proxy, lines, said.get(0), asked.get(0));
        compared += said.get(0).chars().filter(c -> c == '|').count() + asked.get(0).values().stream().mapToInt(List::size).sum();
        // Java sends a password at once when it knows it
        if (what.equals("password")) asked.forEach(a -> a.values().forEach(list -> { if (list.size() > 2) list.subList(2, list.size()).clear(); }));
        // records that cannot be read have a reason of their own in Orekit
        boolean same = said.get(0).equals(said.get(1)) || said.get(0).equals(said.get(1).replaceAll("(?m)^(table\\|table|start\\|table) \\d+ .*$", "$1"));
        if (!same || !asked.get(0).equals(asked.get(1))) {
            if (differ++ < 3) {
                String[] a = said.get(0).split("\n"), b = said.get(1).split("\n");
                for (int i = 0; i < Math.max(a.length, b.length); i++) {
                    String x = i < a.length ? a[i] : "nothing", y = i < b.length ? b[i] : "nothing";
                    if (!x.equals(y)) { int k = 0; while (k < Math.min(x.length(), y.length()) && x.charAt(k) == y.charAt(k)) k++; k = Math.max(0, k - 40);
                        System.out.println("  " + what + ": " + x.substring(k, Math.min(x.length(), k + 160)) + "\n    and " + y.substring(k, Math.min(y.length(), k + 160))); break; }
                }
                if (!asked.get(0).equals(asked.get(1))) System.out.println("  " + what + " asks: " + asked.get(0) + "\n    and " + asked.get(1));
            }
        }
    }

    /** For tests/replay/casters.rs: -Dorekit.casters=file writes down what the server answers, what the client is told, and what Orekit has made of it, if all is the same in Rust. */
    private static final String RECORD = System.getProperty("orekit.casters");
    private static final ByteArrayOutputStream WRITTEN = new ByteArrayOutputStream();
    private static int written = 0;
    private static void number(long n) { while ((n & ~127L) != 0) { WRITTEN.write((int) (n & 127 | 128)); n >>>= 7; } WRITTEN.write((int) n); }
    private static void put(byte[] b) { number(b.length); WRITTEN.writeBytes(b); }
    private static void record(String what, Map<String, List<Answer>> answers, boolean socks, String host, int timeout, int proxy, String[] lines, String said, Map<String, List<String>> asked) {
        written++;
        put(bytes(what)); number(socks ? 1 : 0);
        put(bytes("server\t" + (proxy > 0 ? "caster.example" : host) + "\t" + (proxy > 0 ? "2101" : "PORT") + "\t" + timeout + (proxy > 0 ? "\nproxy\t" + proxy + "\t127.0.0.1\tPORT" : "") + "\n" + String.join("\n", lines)));
        number(answers.size());
        for (var e : new TreeMap<>(answers).entrySet()) {
            put(bytes(e.getKey())); number(e.getValue().size());
            for (Answer a : e.getValue()) { put(a.bytes); number(a.delay); number(a.silent ? 1 : 0); }
        }
        put(bytes(said)); number(asked.size());
        asked.forEach((path, all) -> { put(bytes(path)); number(all.size()); all.forEach(s -> put(bytes(s))); });
    }

    static void report(String what) {
        if (differ != 0 || compared == 0) failures++;
        System.out.printf("%s %s: %,d values, %,d differ%n", differ == 0 && compared > 0 ? "PASS" : "FAIL", what, compared, differ);
        compared = differ = 0;
    }

    static byte[] bytes(String s) { return s.getBytes(StandardCharsets.UTF_8); }

    static byte[] join(byte[]... all) { ByteArrayOutputStream out = new ByteArrayOutputStream(); for (byte[] b : all) out.writeBytes(b); return out.toByteArray(); }

    static final String TABLE = "HTTP/1.1 200 OK\r\nNtrip-Flags: st_filter,st_auth\r\nContent-Type: gnss/sourcetable\r\n", DATA = "HTTP/1.1 200 OK\r\nContent-Type: gnss/data\r\n";
    static final String STREAM = "STR;A;Frankfurt;RTCM 3.1;1057(60),1058(5),1059;2;GPS+GLO;MISC;DEU;50.09;8.66;0;1;RTNet;none;B;N;1000;BKG\r\n";

    /** A body in chunks. */
    static byte[] chunked(SplittableRandom r, byte[] body) {
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        for (int at = 0; at < body.length;) {
            int n = Math.min(body.length - at, 1 + r.nextInt(body.length + 1));
            out.writeBytes(bytes((r.nextBoolean() ? Integer.toHexString(n) : Integer.toHexString(n).toUpperCase(Locale.ROOT)) + (r.nextInt(5) == 0 ? ";name=value" : "") + "\r\n"));
            out.write(body, at, n);
            out.writeBytes(bytes("\r\n"));
            at += n;
        }
        out.writeBytes(bytes("0\r\n\r\n"));
        return out.toByteArray();
    }

    /** A whole answer in one of the ways to send its body. */
    static byte[] sent(SplittableRandom r, String head, byte[] body) {
        return switch (r.nextInt(4)) {
            case 0 -> join(bytes(head + "Transfer-Encoding: chunked\r\n\r\n"), chunked(r, body));
            case 1 -> join(bytes(head + "Content-Length: " + body.length + "\r\nConnection: close\r\n\r\n"), body);
            default -> join(bytes(head + "\r\n"), body);
        };
    }

    static String pick(SplittableRandom r, String... all) { return all[r.nextInt(all.length)]; }

    /** A record with usual and unusual fields, sometimes with one that is wrong or missing. */
    static String record(SplittableRandom r) {
        String latitude = Double.toString(Math.rint(r.nextDouble(-9000, 9000)) / 100), longitude = pick(r, "8.66", "288.78", "-120", "1.5e2", "+7.", " 12.25 ");
        List<String> f = new ArrayList<>(switch (r.nextInt(4)) {
            case 0 -> List.of("CAS", pick(r, "h.example", "10.0.0.1"), "2101", "id " + r.nextInt(9), "BKG", pick(r, "0", "1", "2"), "DEU", latitude, longitude, "0.0.0.0", "0", "http://x.example/");
            case 1 -> List.of("NET", "IGS", "op", pick(r, "N", "B", "D"), pick(r, "N", "Y", "y"), "http://a", "http://b", pick(r, "http://c", "none"), "misc");
            default -> List.of("STR", "M" + r.nextInt(99), "Place", pick(r, "RTCM 2", "RTCM 2.3", "RTCM 3", "RTCM 3.1", "RTCM SAPOS", "CMR", "CMR  ", "CMR ", "SAPOS-AdV", "RTCA", "RAW", "RINEX", "SP3", "BINEX"),
                pick(r, "", "1004(1),1005(30)", "1057(60),1058", ",,1(2)", "1019()", "a(b)", "(5)", "x(1)y", "1004 (10)", "a)b(1)"), pick(r, "0", "1", "2"), pick(r, "GPS", "GPS+GLO+GAL+BDS+QZS+SBAS+IRS", "", "GPS+", "+GPS", "+"),
                "NET", "FRA", latitude, longitude, pick(r, "0", "1"), pick(r, "0", "1", "-1"), "gen", "none", pick(r, "N", "B", "D"), pick(r, "N", "Y"), "9600", pick(r, "misc", "a;b", "", "\"q", "\"a\";\"b\";\"c\""));
        });
        int k = r.nextInt(f.size());
        switch (r.nextInt(12)) {
            case 0 -> f.set(k, pick(r, "", "?", "x", "\"", "9999999999", "3", "GLONASS", "RTCM 4", "CMR +", "RTCM 3x", " "));
            case 1 -> { f.set(k, "\"quoted"); if (k + 1 < f.size()) f.set(k + 1, "field\""); }
            case 2 -> { f.set(k, f.get(k) + "\""); if (k + 1 < f.size()) f.set(k + 1, "\"" + f.get(k + 1)); }
            case 3 -> f = f.subList(0, k);
            case 4 -> f.add("");
            default -> { }
        }
        return String.join(";", f);
    }

    static void tables(int passes) throws Exception {
        SplittableRandom r = Seeds.random(5);
        for (int i = 0; i < passes; i++) {
            StringBuilder t = new StringBuilder();
            for (int n = r.nextInt(6); n > 0; n--) t.append(record(r)).append(pick(r, "\r\n", "\r\n", "\n", "\r", "\r\n\r\n", " \t\r\n"));
            if (r.nextInt(3) > 0) t.append("ENDSOURCETABLE\r\n").append(pick(r, "", "nothing\r\n"));
            if (r.nextInt(20) == 0) t.insert(0, pick(r, "hello\r\n", "cas;\r\n", "C\r\n", "CASx\r\n", "\u00e4\r\n"));
            compare("table " + i, Map.of("/", List.of(new Answer(sent(r, TABLE, bytes(t.toString()))))), "localhost", 5000, 0, "table", "table");
            if (SHOW == i) System.out.println(t);
        }
        report("random source tables");
        for (String file : List.of("sourcetable-products.igs-ip.net.txt", "gone.txt", "forbidden-request.txt", "missing-flags.txt", "requires-basic-authentication.txt", "wrong-content-type.txt", "wrong-record-type.txt", "zero-length-response.txt"))
            compare(file, Map.of("/", List.of(new Answer(bytes(String.join("\r\n", Files.readAllLines(TESTS.resolve(file))) + "\r\n")))), "127.0.0.1", 5000, 0, "table", "retries\t0.001\t1\t1", "start\tA\t0\t0\t1", "wait");
        report("answers of Orekit's tests");
    }

    static final int SHOW = Integer.getInteger("show", -1);
    static Path TESTS;

    /** Answers to a request that are strange, late or damaged. */
    static void answers() throws Exception {
        String c = "CAS;h;1;P;B;0;DEU;5;8;0;0;m\r\n", e = "ENDSOURCETABLE\r\n", size = Integer.toHexString(c.length()) + "\r\n";
        Map<String, String> all = new LinkedHashMap<>();
        all.put("empty", ""); all.put("short", "HTTP/1"); all.put("other protocol", "ICY 200 OK\r\n\r\n" + c); all.put("version 2", TABLE.replace("1.1", "2") + "\r\n" + c); all.put("version 1.0", TABLE.replace("1.1", "1.0") + "\r\n" + c);
        all.put("cut in the header", TABLE); all.put("only line feeds", (TABLE + "\r\n" + c).replace("\r", "")); all.put("continue", "HTTP/1.1 100 Continue\r\n\r\n" + TABLE + "\r\n" + c);
        for (String s : List.of("404 Not Found", "404", "201 Created", "204 No Content", "abc Nothing", "401 Unauthorized", "302 Found", "500  Two  blanks ")) all.put(s, "HTTP/1.1 " + s + "\r\n\r\n");
        // a caster that sends more than it announces is left out: how much of that Java reads depends on the pieces in which it comes
        for (String n : List.of("0", "1000", "-5", "abc")) { all.put("length " + n, TABLE + "Content-Length: " + n + "\r\n\r\n" + c + c + e); all.put("length " + n + " without end", TABLE + "Content-Length: " + n + "\r\n\r\n" + c + c); }
        String chunks = TABLE + "Transfer-Encoding: chunked\r\n\r\n";
        all.put("chunk cut", chunks + "100\r\n" + c); all.put("chunk cut after the end", chunks + "100\r\n" + c + e); all.put("no last chunk", chunks + size + c + "\r\n"); all.put("no size", chunks + "zz\r\n" + c);
        all.put("size with a blank", chunks + size.replace("\r", " \r") + c + "\r\n0\r\n\r\n"); all.put("chunk too long", chunks + size + c + "0\r\n\r\n"); all.put("trailer", chunks + size + c + "\r\n0\r\nA: b\r\n\r\n"); all.put("no end after the last chunk", chunks + size + c + "\r\n0\r\n");
        all.put("both", TABLE + "Content-Length: 5\r\nTransfer-Encoding: CHUNKED\r\n\r\n" + size + c + "\r\n0\r\n\r\n"); all.put("other encoding", TABLE + "Transfer-Encoding: gzip, chunked\r\n\r\n" + size + c);
        all.put("type with a parameter", TABLE.replace("sourcetable\r", "sourcetable; charset=utf-8\r") + "\r\n" + c); all.put("no type", "HTTP/1.1 200 OK\r\nNtrip-Flags: x\r\n\r\n" + c);
        all.put("twice", TABLE + "ntrip-flags:  y \t\r\n\r\n" + c); all.put("folded", TABLE.replace("st_filter,", "a\r\n  b") + "\r\n" + c); all.put("blank before the colon", TABLE.replace("Flags", "Flags ") + "\r\n" + c); all.put("line without a colon", TABLE + "nonsense\r\n\r\n" + c);
        all.put("empty flags", TABLE.replace("st_filter,st_auth", "") + "\r\n" + c); all.put("not ASCII", TABLE + "\r\n" + c.replace("B;", "B\u00fc\u20ac;")); all.put("wrong UTF-8", "");
        for (var a : all.entrySet()) {
            byte[] bytes = a.getKey().equals("wrong UTF-8") ? (TABLE + "\r\n" + c.replace("B;", "B\u00fc;")).getBytes(StandardCharsets.ISO_8859_1) : bytes(a.getValue());
            compare(a.getKey(), Map.of("/", List.of(new Answer(bytes))), "localhost", 5000, 0, "table");
            // the same for a stream
            byte[] stream = join(bytes(a.getValue().replace("gnss/sourcetable", "gnss/data")));
            compare(a.getKey() + ", stream", Map.of("/", List.of(new Answer(bytes(TABLE + "\r\n" + STREAM + e))), "/A", List.of(new Answer(stream), new Answer(bytes(DATA + "\r\n")))), "localhost", 5000, 0, "retries\t0.001\t1\t2", "observe\tx\t0", "start\tA\t0\t0\t1", "wait", "check");
        }
        compare("silent caster", Map.of("/", List.of(new Answer(new byte[0], 0, true))), "localhost", 150, 0, "table");
        report("strange answers");
    }

    /** Messages that Orekit reads, with dates. */
    static byte[] message(SplittableRandom r, boolean igs) {
        while (true) {
            byte[] m = GnssMessageParity.message(r, igs);
            EncodedMessage encoded = new ByteArrayEncodedMessage(m);
            encoded.start();
            try {
                var scales = DataContext.getDefault().getTimeScales();
                List<Integer> all = List.of(0);
                long[][] orbit = {null};
                GnssMessageParity.values((igs ? new IgsSsrMessagesParser(all, scales, gcrf, gcrf) : new RtcmMessagesParser(all, scales, gcrf, gcrf)).parse(encoded, false), orbit);
                if (orbit[0] == null || orbit[0].length != 16 || orbit[0][2] != -0xFF) return m;
            } catch (Exception e) { /* another one */ }
        }
    }

    static byte[] frames(SplittableRandom r, boolean igs, int most, boolean clean) {
        ByteArrayOutputStream out = new ByteArrayOutputStream();
        for (int n = r.nextInt(most + 1); n > 0; n--) {
            byte[] f = GnssMessageParity.frame(message(r, igs));
            switch (clean ? 9 : r.nextInt(16)) {
                case 0 -> f[r.nextInt(f.length)] ^= 4;
                case 1 -> f = Arrays.copyOf(f, r.nextInt(f.length));
                case 2 -> { GnssMessageParity.put(f, igs ? 39 : 24, igs ? 8 : 12, 999); GnssMessageParity.checked(f); }
                case 3 -> { if (r.nextInt(3) == 0) f = GnssMessageParity.frame(new byte[r.nextInt(3)]); }
                default -> { }
            }
            out.writeBytes(f);
        }
        return out.toByteArray();
    }

    static void streams(int passes) throws Exception {
        SplittableRandom r = Seeds.random(6);
        byte[] table = sent(r, TABLE, bytes(STREAM + STREAM.replace(";A;", ";B;") + STREAM.replace(";A;", ";C c;") + "ENDSOURCETABLE\r\n"));
        for (int i = 0; i < passes; i++) {
            Map<String, List<Answer>> answers = new HashMap<>(Map.of("/", List.of(new Answer(table))));
            List<String> lines = new ArrayList<>(List.of("retries\t" + pick(r, "0.001", "0", "0.0016") + "\t" + pick(r, "1", "1.5") + "\t" + r.nextInt(4)));
            for (int n = r.nextInt(4); n > 0; n--) lines.add("observe\t" + n + "\t" + pick(r, "0", "0", "1019", "1020", "1045", "1077", "1060", "1243", "21", "42", "999") + pick(r, "", "", "\tA", "\tB", "\tD"));
            boolean fixed = r.nextBoolean();
            if (fixed) lines.add("fix\t" + r.nextInt(24) + "\t" + r.nextInt(60) + "\t" + r.nextDouble(60) + "\t" + r.nextDouble(-1.57, 1.57) + "\t" + r.nextDouble(-3.14, 3.14) + "\t" + r.nextDouble(-100, 5000) + "\t" + r.nextDouble(-50, 50));
            // only one of them may fail, since which failure is reported is a matter of chance in Orekit
            int bad = r.nextInt(3);
            for (int k = 0; k < 1 + r.nextInt(3); k++) {
                boolean igs = r.nextInt(3) == 0, clean = k != bad;
                String mount = List.of("A", "B", "C c").get(k);
                List<Answer> list = new ArrayList<>();
                for (int n = 1 + r.nextInt(3); n > 0; n--) list.add(new Answer(sent(r, DATA, frames(r, igs, 4, clean))));
                // the caster ends with an answer without bytes, which is asked for until the client gives up, or with a refusal
                list.add(new Answer(bytes(clean || r.nextBoolean() ? DATA + "\r\n" : pick(r, "HTTP/1.1 404 Not Found\r\n\r\n", "HTTP/1.1 401 Unauthorized\r\n\r\n", DATA.replace("data", "x") + "\r\n", DATA + "Content-Length: 7\r\n\r\n"))));
                answers.put("/" + mount.replace(" ", "%20"), list);
                lines.add("start\t" + mount + "\t" + (igs ? 1 : 0) + "\t" + (!clean && r.nextInt(4) == 0 || fixed && r.nextBoolean() ? 1 : 0) + "\t" + (clean || r.nextBoolean() ? 1 : 0));
            }
            if (r.nextInt(5) == 0) lines.add("start\tA\t0\t0\t1");
            lines.add("wait");
            lines.add("check");
            // who comes late hears the last message of each stream
            lines.add("observe\tlate\t0");
            lines.add("observe\tlate too\t" + pick(r, "1019", "1077", "42") + pick(r, "", "\tA"));
            lines.add("stop\t1000");
            compare("streams " + i, answers, "localhost", 5000, 0, lines.toArray(String[]::new));
        }
        report("random streams, up to three at once");
    }

    static void others() throws Exception {
        SplittableRandom r = Seeds.random(7);
        byte[] table = bytes(TABLE + "\r\n" + STREAM + "ENDSOURCETABLE\r\n"), recorded = join(bytes(DATA + "\r\n"), Files.readAllBytes(TESTS.resolve("RTCM3EPH01.dat")));
        Answer end = new Answer(bytes(DATA + "\r\n"));
        String[] usual = {"retries\t0.001\t1\t2", "observe\tall\t0", "observe\t1020\t1020", "start\tA\t0\t0\t1", "wait", "check"};
        byte[] file = Files.readAllBytes(TESTS.resolve("RTCM3EPH01.dat"));
        compare("recorded stream", Map.of("/", List.of(new Answer(table)), "/A", List.of(new Answer(new String(file, 0, 5, StandardCharsets.ISO_8859_1).equals("HTTP/") ? file : recorded), end)), "localhost", 5000, 0, usual);
        byte[] some = join(bytes(DATA + "\r\n"), frames(r, false, 5, true), GnssMessageParity.frame(message(r, false)));
        // a caster that says nothing more, or answers late, is asked again; bytes that came in the meantime are lost with the old connection
        compare("silence", Map.of("/", List.of(new Answer(table)), "/A", List.of(new Answer(some, 0, true), new Answer(some, 0, false), new Answer(some, 400, true), end)), "localhost", 200, 0, usual);
        compare("no streams", Map.of("/", List.of(new Answer(bytes(TABLE + "\r\nENDSOURCETABLE\r\n")))), "localhost", 5000, 0, "start\tA\t0\t0\t1");
        compare("a fix that is missing", Map.of("/", List.of(new Answer(table)), "/A", List.of(end)), "localhost", 5000, 0, "start\tA\t0\t1\t1", "wait", "check", "stop\t100");
        for (int proxy = 1; proxy <= 2; proxy++) compare("proxy " + proxy, Map.of("/", List.of(new Answer(table)), "/A", List.of(new Answer(some), end)), "localhost", 5000, proxy, usual);
        // what the port hears with empty frames in between is what Orekit hears without them
        byte[] none = GnssMessageParity.frame(new byte[0]);
        compare("empty frames", Map.of("/", List.of(new Answer(table)), "/A", List.of(new Answer(some), end)), Map.of("/", List.of(new Answer(table)), "/A", List.of(new Answer(join(bytes(DATA + "\r\n"), none, Arrays.copyOfRange(some, DATA.length() + 2, some.length), none)), end)),
            "localhost", 5000, 0, java.util.stream.Stream.concat(java.util.stream.Stream.of("empty"), Arrays.stream(usual)).toArray(String[]::new));
        // after an answer the delays start anew: 0.2 s four times and once 2.4 s; else the last one would be 346 s
        compare("delays", Map.of("/", List.of(new Answer(table)), "/A", List.of(new Answer(some), new Answer(some), new Answer(some), end)), "localhost", 5000, 0, "retries\t0.2\t12\t2", usual[1], usual[2], usual[3], usual[4], usual[5]);
        if (Math.abs(lasted[1] - lasted[0]) > 1) { differ++; System.out.printf("  delays: Orekit waits for %.1f s, Rust for %.1f s%n", lasted[0], lasted[1]); }
        report("recorded, silent and distant casters");
        for (int i = 0; i < 20000; i++) {
            double second = r.nextInt(4) == 0 ? r.nextInt(60000) / 1000.0 + 0.0005 : r.nextDouble(60), latitude = r.nextInt(5) == 0 ? Math.toRadians(r.nextInt(-5400, 5401) / 60.0) : r.nextDouble(-1.6, 1.6);
            double longitude = r.nextInt(5) == 0 ? Math.toRadians(r.nextInt(-10800, 10801) / 60.0) : r.nextDouble(-6.3, 6.3), altitude = r.nextInt(4) == 0 ? r.nextInt(-200, 2000) / 100.0 : r.nextDouble(-500, 9000);
            if (i < 8) { double x = i < 4 ? 0.0 : -0.0; latitude = longitude = altitude = x; if (i % 4 == 1) latitude = -Double.MIN_VALUE; if (i % 4 == 2) altitude = -0.04; if (i % 4 == 3) altitude = Double.NaN; }
            fixes.add("fix\t" + r.nextInt(24) + "\t" + r.nextInt(60) + "\t" + second + "\t" + latitude + "\t" + longitude + "\t" + altitude + "\t" + r.nextDouble(-100, 100));
        }
        compare("fixes", Map.of(), "localhost", 5000, 0, fixes.toArray(String[]::new));
        report("sentences for the position");
        // with a password, last, because Java keeps it
        byte[] refusal = bytes("HTTP/1.1 401 Unauthorized\r\nWWW-Authenticate: Basic realm=\"/A\"\r\nContent-Length: 0\r\n\r\n");
        compare("password", Map.of("/", List.of(new Answer(table)), "/A", List.of(new Answer(refusal), new Answer(some), new Answer(bytes("HTTP/1.1 404 Not Found\r\n\r\n")))), "localhost", 5000, 0, "secret\tuser\tpass w\u00f6rd", usual[0], usual[1], usual[2], usual[3], usual[4], usual[5]);
        report("caster that wants a password");
    }

    static final List<String> fixes = new ArrayList<>();

    public static void main(String[] args) throws Throwable {
        int passes = args.length > 0 ? Integer.parseInt(args[0]) : 1000;
        ctx = new RustContext(Setup.orekitData());
        gcrf = FramesFactory.getGCRF();
        GnssMessageParity.scales = DataContext.getDefault().getTimeScales();
        TESTS = Path.of(System.getProperty("orekit.repo"), "src/test/resources/gnss/ntrip");
        tables(passes);
        answers();
        streams(passes);
        others();
        System.out.println(failures == 0 ? "ALL BIT-IDENTICAL" : failures + " TESTS FAILED, VALUES DIFFER");
        if (RECORD != null && failures == 0) {
            byte[] all = WRITTEN.toByteArray();
            WRITTEN.reset();
            number(written);
            Files.write(Path.of(RECORD), Tape.packed(join(WRITTEN.toByteArray(), all), "", new byte[0]));
            System.out.println("KEPT " + written + " cases");
        }
        System.exit(failures == 0 ? 0 : 1);
    }
}

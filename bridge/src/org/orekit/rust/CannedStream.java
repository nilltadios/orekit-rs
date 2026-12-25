package org.orekit.rust;

import java.io.*;
import java.net.*;
import java.util.*;
import java.util.function.IntUnaryOperator;
import org.orekit.data.DataContext;
import org.orekit.errors.OrekitException;
import org.orekit.frames.FramesFactory;
import org.orekit.gnss.metric.ntrip.*;

/** What Orekit's reader of streams makes of given bytes: an answer to its request that never leaves this program. */
final class CannedStream extends HttpURLConnection {
    private static byte[] bytes;
    /** How many of at most so many bytes come at once. */
    private static IntUnaryOperator piece;

    static {
        URL.setURLStreamHandlerFactory(protocol -> !protocol.equals("http") ? null : new URLStreamHandler() {
            @Override protected URLConnection openConnection(URL url) { return new CannedStream(url); }
            @Override protected URLConnection openConnection(URL url, Proxy proxy) { return new CannedStream(url); }
        });
    }

    private CannedStream(URL url) { super(url); }
    @Override public void connect() { }
    @Override public void disconnect() { }
    @Override public boolean usingProxy() { return false; }
    @Override public int getResponseCode() { return HTTP_OK; }
    @Override public String getContentType() { return "gnss/data"; }
    @Override public InputStream getInputStream() {
        return new ByteArrayInputStream(bytes) {
            @Override public synchronized int read(byte[] to, int at, int most) { return super.read(to, at, Math.max(1, Math.min(most, piece.applyAsInt(most)))); }
        };
    }

    /**
     * Reads a stream to its end, or until Orekit gives up.
     * @param observers for the numbers of the messages they want, 0 for all
     * @return why Orekit gave up, null if it did not. Exceptions that are not Orekit's own are thrown.
     */
    static OrekitException read(byte[] stream, IntUnaryOperator pieces, Type type, boolean ignoreUnknown, Map<Integer, MessageObserver> observers) {
        StreamMonitor monitor = monitor(stream, pieces, type, ignoreUnknown);
        observers.forEach(monitor::addObserver);
        monitor.run();
        return monitor.getException();
    }

    /** Orekit's reader of a stream, to be run once before the next one is made. */
    static StreamMonitor monitor(byte[] stream, IntUnaryOperator pieces, Type type, boolean ignoreUnknown) {
        bytes = stream;
        piece = pieces;
        var gcrf = FramesFactory.getGCRF();
        // once, without a pause after it. The Earth-fixed frame, slow to make, is not part of the contents
        return new StreamMonitor(new NtripClient("caster.invalid", 1, DataContext.getDefault().getTimeScales(), 1, gcrf, gcrf), "x", type, false, ignoreUnknown, 0, 1, 1, gcrf, gcrf);
    }
}

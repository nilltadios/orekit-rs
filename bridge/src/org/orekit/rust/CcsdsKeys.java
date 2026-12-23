package org.orekit.rust;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.lang.reflect.*;
import java.nio.file.*;
import java.util.*;
import java.util.concurrent.ConcurrentHashMap;
import java.util.regex.*;
import java.util.stream.*;
import org.hipparchus.geometry.euclidean.threed.*;
import org.hipparchus.linear.RealMatrix;
import org.orekit.files.ccsds.definitions.*;
import org.orekit.time.AbsoluteDate;
import org.orekit.utils.units.Unit;

/**
 * Values that Orekit read from a CCSDS message, by key. Which field of an object belongs to a key is found in Orekit's
 * sources: the enumeration of the keys names a setter, and the setter a field.
 */
final class CcsdsKeys {
    /** Key, field and up to two indices in it. */
    record Key(String name, Field field, int i, int j) { }

    private static final Map<List<Class<?>>, List<Key>> CACHE = new ConcurrentHashMap<>();
    private static final Pattern CONSTANT = Pattern.compile("(?m)^ {4}([A-Z][A-Z0-9_]*)\\s*\\(\\(\\w+, (?:parser, )?\\w+, (\\w+)(?:, \\w+)?\\) ->");

    private CcsdsKeys() { }

    private static String source(Class<?> type) {
        try {
            String text = Files.readString(Path.of(System.getProperty("orekit.repo"), "src/main/java", type.getName().replace('.', '/') + ".java"));
            return text.replaceAll("(?s)/\\*.*?\\*/", "").replaceAll("(?m)//.*$", "");
        } catch (IOException e) { throw new UncheckedIOException(e); }
    }

    static List<Key> keys(Class<?> container, Class<?> names) {
        return CACHE.computeIfAbsent(List.of(container, names), k -> {
            String text = source(names);
            Matcher m = CONSTANT.matcher(text);
            List<Key> keys = new ArrayList<>();
            for (boolean more = m.find(); more; ) {
                String name = m.group(1), object = m.group(2);
                int from = m.end();
                more = m.find();
                String body = text.substring(from, more ? m.start() : text.length());
                Matcher setter = Pattern.compile(object + "\\s*(?:::|\\.)\\s*((?:set(?!Labeled)|add(?!Comment))\\w+)").matcher(body), index = Pattern.compile("processAs(?:Doubly)?(?:Indexed|Labeled)\\w*\\((\\d+), (?:(\\d+),)?").matcher(body);
                if (!setter.find()) continue;
                boolean indexed = index.find();
                Key written = written(container, setter.group(1));
                keys.add(new Key(name, written.field, indexed ? Integer.parseInt(index.group(1)) : written.i,
                    indexed && index.group(2) != null ? Integer.parseInt(index.group(2)) : written.j));
            }
            return keys;
        });
    }

    /** The field that a setter of a class or its parents writes, with its indices if the setter has them. */
    private static Key written(Class<?> type, String setter) {
        for (Class<?> c = type; c != Object.class; c = c.getSuperclass()) {
            Matcher m = Pattern.compile("void " + setter + "\\([^)]*\\)[^{]*\\{(.*?)\\n    }", Pattern.DOTALL).matcher(source(c));
            if (!m.find()) continue;
            Matcher other = Pattern.compile("(set\\w+)\\((\\d), (\\d), ").matcher(m.group(1));
            if (other.find()) return new Key(setter, written(type, other.group(1)).field, Integer.parseInt(other.group(2)), Integer.parseInt(other.group(3)));
            Matcher written = Pattern.compile("(?:this\\.)?(\\w+)(?:\\[[^]]*])*\\s*=[^=]|(\\w+)\\.(?:setEntry|addAll|add|put)\\(").matcher(m.group(1));
            String name = null;
            while (written.find()) name = written.group(1) != null ? written.group(1) : written.group(2);
            Matcher same = Pattern.compile("(set\\w+)\\(\\w+\\)").matcher(m.group(1));
            if (name == null && same.find()) return written(type, same.group(1));
            for (Class<?> d = c; d != Object.class; d = d.getSuperclass()) {
                try {
                    Field f = d.getDeclaredField(name);
                    f.setAccessible(true);
                    return new Key(setter, f, -1, -1);
                } catch (NoSuchFieldException e) { }
            }
            throw new IllegalStateException("no field " + name + " for " + setter + " in " + c);
        }
        throw new IllegalStateException("no " + setter + " in " + type);
    }

    /** Values by key, in the form of the sections of {@link RustCcsds}. */
    static Map<String, String> values(Object container, Class<?>... names) {
        Map<String, String> values = new LinkedHashMap<>();
        for (Class<?> n : names) for (Key k : keys(container.getClass(), n)) {
            try {
                Object v = k.field.get(container);
                if (v != null && k.i >= 0) v = v instanceof RealMatrix m ? (Object) m.getEntry(k.i, k.j) : v instanceof Map<?, ?> m ? m.get(k.i) : Array.get(v, k.i);
                String text = show(v);
                if (text != null) values.put(k.name, text);
            } catch (IllegalAccessException e) { throw new IllegalStateException(e); }
        }
        return values;
    }

    /** Keys that write the same place of an object as another one. */
    static boolean twins(Class<?> container, Class<?>[] names, String a, String b) {
        Map<String, Key> all = new HashMap<>();
        for (Class<?> n : names) for (Key k : keys(container, n)) all.put(k.name, k);
        Key x = all.get(a), y = all.get(b);
        return x != null && y != null && x.field.equals(y.field) && x.i == y.i && x.j == y.j;
    }

    /** Null for a missing value; a number that is NaN counts as one. */
    static String show(Object v) {
        return switch (v) {
            case null -> null;
            case Optional<?> o -> show(o.orElse(null));
            case Double d -> d.isNaN() ? null : "n:" + Long.toHexString(Double.doubleToLongBits(d));
            case double[] a -> "N:" + Arrays.stream(a).mapToObj(d -> Long.toHexString(Double.doubleToLongBits(d))).collect(Collectors.joining(" "));
            case Vector3D u -> show(u.toArray());
            case Rotation q -> show(new double[] {q.getQ1(), q.getQ2(), q.getQ3(), q.getQ0()});
            case Integer i -> "i:" + i;
            case int[] a -> "I:" + Arrays.stream(a).mapToObj(String::valueOf).collect(Collectors.joining(" "));
            case Boolean b -> "b:" + b;
            case Character c -> "t:" + c;
            case String s -> "t:" + s;
            case AbsoluteDate d -> "d:" + d.getSeconds() + " " + d.getAttoSeconds();
            case FrameFacade f when f.getName() == null -> null;
            case FrameFacade f -> "f:" + (f.asCelestialBodyFrame().isPresent() ? "C" : f.asOrbitRelativeFrame().isPresent() ? "O" : f.asSpacecraftBodyFrame().isPresent() ? "S" : "-") + f.getName();
            case SpacecraftBodyFrame f -> "f:S" + f;
            case OdMethodFacade m -> "t:" + m.getName() + (m.getTool() == null ? "" : ": " + m.getTool());
            case BodyFacade b -> "c:" + center(b);
            case PocMethodFacade p -> "m:" + p.getName() + "\n" + (p.getType() == null ? "" : p.getType().name());
            case org.orekit.files.ccsds.ndm.cdm.Maneuvrable m -> "t:" + m.getValue();
            case List<?> l when l.isEmpty() -> null;
            case Unit u -> "t:" + u.getName();
            case Enum<?> e -> "t:" + e.name();
            case List<?> l when l.getFirst() instanceof BodyFacade -> "C:" + l.stream().map(b -> center((BodyFacade) b)).collect(Collectors.joining("\n"));
            case List<?> l -> "T:" + l.stream().map(x -> show(x).substring(2)).collect(Collectors.joining("\n"));
            default -> throw new IllegalStateException("cannot show " + v.getClass());
        };
    }

    private static String center(BodyFacade b) { return (b.getBody().isPresent() ? "+" : "-") + b.getName(); }
}

package org.orekit.rust;

import java.lang.foreign.*;
import java.lang.invoke.MethodHandle;
import java.nio.file.Path;

import static java.lang.foreign.ValueLayout.*;

/** Loads the Rust library and binds its functions (path from -Dorekit.rs.lib). */
public final class Native {
    static final int ABI = 196;
    private static final Linker LINKER = Linker.nativeLinker();
    private static final SymbolLookup LIB =
        SymbolLookup.libraryLookup(Path.of(System.getProperty("orekit.rs.lib")), Arena.global());

    static {
        try {
            int v = (int) bind("orekit_rs_abi_version", FunctionDescriptor.of(JAVA_INT)).invokeExact();
            if (v != ABI) throw new IllegalStateException("liborekit_rs ABI " + v + ", expected " + ABI);
        } catch (RuntimeException e) { throw e; } catch (Throwable t) { throw new IllegalStateException(t); }
    }

    private Native() { }

    static MethodHandle bind(String name, FunctionDescriptor d, Linker.Option... options) {
        return Counted.calls(Tape.watch(name, LINKER.downcallHandle(LIB.find(name).orElseThrow(() -> new IllegalStateException("missing " + name)), d, options), d));
    }
}

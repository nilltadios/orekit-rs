package org.orekit.rust;

/**
 * Times calls of one propagator after the other on one thread: Orekit's objects and the interface in Rust, with the random settings of {@link PropagatorParity}, and the numbers compared as there.
 * Both write all numbers of each state into a list, and Rust also makes its propagator within the time. Arguments as there; the first half of the cases is only for the JVM.
 */
public final class PropagatorBench {
    public static void main(String[] args) throws Exception { PropagatorParity.compare(args.length > 0 ? args : new String[] {"40"}, PropagatorParity.Focus.SPEED); }
}

package org.orekit.rust;

import java.io.File;
import java.nio.file.Path;
import org.orekit.data.*;

/** Points Orekit at the same data folder the Rust side reads. */
final class Setup {
    static Path orekitData() {
        Path data = Path.of(System.getProperty("orekit.data"));
        DataContext.getDefault().getDataProvidersManager().addProvider(new DirectoryCrawler(new File(data.toString())));
        return data;
    }

    static Path weather(Path data) { return data.resolve("CSSI-Space-Weather-Data/SpaceWeather-All-v1.2.txt"); }

    static Path ephemeris(Path data) { return data.resolve("DE-440-ephemerides/lnxp1990.440"); }
}

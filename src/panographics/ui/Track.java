package panographics.ui;

import panographics.model.CoordMap;
import panographics.model.Pangenome;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

/**
 * A numeric track from a bedGraph-like file ({@code name start end value}, 0-based half-open), such as
 * vgan's {@code mappability.tsv}. Intervals on the reference numbering are mapped onto the backbone.
 */
public final class Track {
    final String name;
    final String chrom;
    final int[] start, end;
    final double[] value;
    double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;

    private Track(String name, String chrom, int[] start, int[] end, double[] value) {
        this.name = name;
        this.chrom = chrom;
        this.start = start;
        this.end = end;
        this.value = value;
        for (double v : value) {
            min = Math.min(min, v);
            max = Math.max(max, v);
        }
    }

    static Track read(Path file) throws IOException {
        List<int[]> iv = new ArrayList<>();
        List<Double> vals = new ArrayList<>();
        String chrom = null;
        try (BufferedReader r = Files.newBufferedReader(file, StandardCharsets.UTF_8)) {
            String line;
            int ln = 0;
            while ((line = r.readLine()) != null) {
                ln++;
                if (line.isBlank() || line.startsWith("#") || line.startsWith("track") || line.startsWith("browser")) continue;
                String[] f = line.trim().split("\\s+");
                if (f.length < 4) throw new IOException(file.getFileName() + " line " + ln + ": expected 4 columns (name start end value)");
                try {
                    iv.add(new int[]{Integer.parseInt(f[1]), Integer.parseInt(f[2])});
                    vals.add(Double.parseDouble(f[3]));
                } catch (NumberFormatException e) {
                    throw new IOException(file.getFileName() + " line " + ln + ": " + e.getMessage());
                }
                if (chrom == null) chrom = f[0];
            }
        }
        if (iv.isEmpty()) throw new IOException(file.getFileName() + " has no intervals");
        int n = iv.size();
        int[] s = new int[n], e = new int[n];
        double[] v = new double[n];
        for (int i = 0; i < n; i++) {
            s[i] = iv.get(i)[0];
            e[i] = iv.get(i)[1];
            v[i] = vals.get(i);
        }
        String nm = file.getFileName().toString().replaceFirst("\\.(tsv|bedgraph|bg|bed|txt)$", "");
        return new Track(nm, chrom, s, e, v);
    }

    /**
     * Value at backbone position {@code pos}, or NaN. Reference-named tracks (rCRS etc.) go through the numbering;
     * otherwise positions are taken as backbone positions.
     */
    double at(Pangenome pg, long pos) {
        long q = pos;
        CoordMap c = pg.coords();
        if (c != null && c.insIndex(pos) == 0) q = c.refPos(pos) - 1;
        else if (c != null) return Double.NaN;
        int lo = 0, hi = start.length - 1;
        while (lo <= hi) {
            int mid = (lo + hi) >>> 1;
            if (end[mid] <= q) lo = mid + 1;
            else if (start[mid] > q) hi = mid - 1;
            else return value[mid];
        }
        return Double.NaN;
    }
}

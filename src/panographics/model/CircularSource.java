package panographics.model;

import java.io.IOException;

/**
 * Reads a circular genome's paths as plain linear ones, so that the rest of the model never sees a repeat.
 *
 * <p>Tools that map reads across the origin of a circular genome store each haplotype as one full turn plus a few
 * nodes past the origin: the walk ends by repeating its own first steps (TrailMix and HaploCart do this, because a
 * GBZ keeps only edges that some haplotype walks). This wrapper drops that repeated tail and remembers that the
 * genome is closed. A genome also counts as closed when the input lists a link from a path's last node back to its
 * first one (see {@link GraphSource#hasLink}).
 *
 * <p>{@link #circular()} is final once every walk has been visited, which {@link SiteBuilder#build} does in its
 * first pass.
 */
public final class CircularSource implements GraphSource {
    private final GraphSource in;
    private volatile boolean closed;

    private CircularSource(GraphSource in) { this.in = in; }

    /** Wraps a source, or returns it unchanged if it already is one. */
    public static CircularSource of(GraphSource src) {
        return src instanceof CircularSource c ? c : new CircularSource(src);
    }

    /**
     * Length of {@code w[0, len)} without a tail that repeats its head: the smallest {@code j > 0} with
     * {@code w[j, len) == w[0, len - j)}, or {@code len} if there is none.
     */
    public static int unwrappedLength(int[] w, int len) {
        if (len < 2) return len;
        for (int j = 1; j < len; j++) {
            if (w[j] != w[0]) continue;
            int k = 0;
            while (j + k < len && w[j + k] == w[k]) k++;
            if (j + k == len) return j;
        }
        return len;
    }

    private int note(int[] w, int len) {
        int n = unwrappedLength(w, len);
        if (!closed && n > 0 && (n < len || in.hasLink(w[n - 1], w[0]))) closed = true;
        return n;
    }

    @Override public int pathCount() { return in.pathCount(); }

    @Override public String pathName(int path) { return in.pathName(path); }

    @Override public int maxNodeId() { return in.maxNodeId(); }

    @Override public boolean hasNode(int nodeId) { return in.hasNode(nodeId); }

    @Override public byte[] sequence(int nodeId) { return in.sequence(nodeId); }

    @Override
    public int[] walk(int path) throws IOException {
        int[] w = in.walk(path);
        int n = note(w, w.length);
        return n == w.length ? w : java.util.Arrays.copyOf(w, n);
    }

    @Override
    public void forEachWalk(WalkVisitor visitor) throws IOException {
        in.forEachWalk((p, w, len) -> visitor.visit(p, w, note(w, len)));
    }

    @Override public boolean hasLink(int from, int to) { return in.hasLink(from, to); }

    /** True if the input closes the genome into a circle (as far as the walks visited so far show). */
    @Override public boolean circular() { return closed || in.circular(); }

    @Override public String describe() { return in.describe(); }
}

package panographics.io;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Map;

/**
 * A pangenome graph and its haplotype paths loaded from a GBZ file (graph topology and walks from the
 * bidirectional GBWT, node labels from the GBWTGraph).
 *
 * <p>A <b>handle</b> is {@code 2 * nodeId + (reverse ? 1 : 0)}, which is also the GBWT node id.
 */
public final class GbzGraph {
    private final GbwtIndex gbwt;
    private final Sds.StringArray sequences;
    private final int seqIdBase; // sequence index of node id n is n - seqIdBase
    private final Map<String, String> tags;

    GbzGraph(GbwtIndex gbwt, Sds.StringArray sequences, Map<String, String> tags) {
        this.gbwt = gbwt;
        this.sequences = sequences;
        this.seqIdBase = gbwt.alphabetOffset() / 2 + 1;
        this.tags = tags;
    }

    public static GbzGraph read(Path file) throws IOException {
        return GbzReader.read(file);
    }

    public Map<String, String> tags() {
        return tags;
    }

    public static long handle(long nodeId, boolean reverse) {
        return nodeId * 2 + (reverse ? 1 : 0);
    }

    public static long nodeId(long handle) {
        return handle >> 1;
    }

    public static boolean isReverse(long handle) {
        return (handle & 1) != 0;
    }

    public static long flip(long handle) {
        return handle ^ 1;
    }

    // ---- nodes ----

    /** Smallest and largest node id present. */
    public long minNodeId() {
        return gbwt.minNode();
    }

    public long maxNodeId() {
        return gbwt.maxNode();
    }

    public boolean hasNode(long nodeId) {
        return gbwt.hasNode(nodeId * 2);
    }

    /** Number of nodes present (visited by at least one path). */
    public long nodeCount() {
        return gbwt.countNodes();
    }

    public int nodeLength(long nodeId) {
        return sequences.length((int) (nodeId - seqIdBase));
    }

    /** Sequence of the node as read in the given orientation of the handle. */
    public byte[] sequence(long handle) {
        int i = (int) (nodeId(handle) - seqIdBase);
        byte[] fwd = Arrays.copyOfRange(sequences.bytes(), sequences.start(i), sequences.end(i));
        return isReverse(handle) ? reverseComplement(fwd) : fwd;
    }

    static byte[] reverseComplement(byte[] s) {
        byte[] r = new byte[s.length];
        for (int i = 0; i < s.length; i++) r[s.length - 1 - i] = complement(s[i]);
        return r;
    }

    static byte complement(byte b) {
        return switch (b) {
            case 'A' -> 'T';
            case 'C' -> 'G';
            case 'G' -> 'C';
            case 'T' -> 'A';
            case 'a' -> 't';
            case 'c' -> 'g';
            case 'g' -> 'c';
            case 't' -> 'a';
            default -> b; // N and IUPAC codes are kept as they are
        };
    }

    // ---- edges ----

    /** Handles reachable from {@code handle} by one edge used on some path. */
    public long[] successors(long handle) {
        GbwtRecord r = gbwt.record((int) handle);
        int n = 0;
        long[] out = new long[r.sigma()];
        for (int w : r.edgeNode) if (w != 0) out[n++] = w;
        return Arrays.copyOf(out, n);
    }

    public boolean hasEdge(long from, long to) {
        for (long w : successors(from)) if (w == to) return true;
        return false;
    }

    // ---- paths ----

    public int pathCount() {
        return gbwt.pathCount();
    }

    public PathName pathName(int path) {
        return gbwt.pathName(path);
    }

    /** Total number of node visits over all forward paths. */
    public long totalSteps() {
        return gbwt.totalForwardSteps();
    }

    /** The oriented node visits of one haplotype path, as handles. */
    public long[] walk(int path) {
        return gbwt.walk(path);
    }
}

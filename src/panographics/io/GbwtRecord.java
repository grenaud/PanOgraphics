package panographics.io;

import java.util.Arrays;

/**
 * One decoded GBWT record (the outgoing edges and visit runs of a single oriented node).
 * Rank queries are answered by binary search over runs plus sparse per-edge checkpoints,
 * so walking a path costs O(log runs) per step without expanding the BWT.
 */
final class GbwtRecord {
    static final GbwtRecord EMPTY = new GbwtRecord(new int[0], new long[0], new int[0], new int[]{0}, 1, new int[0]);

    /** Destination GBWT node of each outgoing edge, ascending. */
    final int[] edgeNode;
    /** Number of occurrences of the destination in the BWT before this record. */
    final long[] edgeRank;
    private final int[] runEdge;       // edge index of each run
    private final int[] runStart;      // runs+1 entries; last is the total visit count
    private final int stride;          // checkpoint every `stride` runs
    private final int[] checkpoint;    // [row][edge] occurrences before run row*stride

    private GbwtRecord(int[] edgeNode, long[] edgeRank, int[] runEdge, int[] runStart, int stride, int[] checkpoint) {
        this.edgeNode = edgeNode;
        this.edgeRank = edgeRank;
        this.runEdge = runEdge;
        this.runStart = runStart;
        this.stride = stride;
        this.checkpoint = checkpoint;
    }

    int sigma() {
        return edgeNode.length;
    }

    int size() {
        return runStart[runStart.length - 1];
    }

    /** Decodes bytes {@code [from, to)} of {@code data}. */
    static GbwtRecord decode(byte[] data, int from, int to) {
        if (from == to) return EMPTY;
        int[] p = {from};
        int sigma = byteCode(data, p);
        if (sigma == 0) return EMPTY;
        int[] node = new int[sigma];
        long[] rank = new long[sigma];
        long prev = 0;
        for (int i = 0; i < sigma; i++) {
            prev += byteCode(data, p);
            node[i] = (int) prev;
            rank[i] = byteCode(data, p);
        }

        int cap = Math.max(4, (to - p[0]) / 2);
        int[] edges = new int[cap];
        int[] starts = new int[cap + 1];
        int runs = 0, total = 0;
        int threshold = sigma < 255 ? 256 / sigma : 0;
        while (p[0] < to) {
            int value, len;
            if (sigma < 255) {
                int b = data[p[0]++] & 0xff;
                value = b % sigma;
                len = b / sigma + 1;
                if (len == threshold) len += byteCode(data, p);
            } else {
                value = byteCode(data, p);
                len = byteCode(data, p) + 1;
            }
            if (runs == edges.length) {
                edges = Arrays.copyOf(edges, runs * 2);
                starts = Arrays.copyOf(starts, runs * 2 + 1);
            }
            if (value >= sigma) throw new IllegalStateException("GBWT run refers to edge " + value + " of " + sigma);
            edges[runs] = value;
            starts[runs] = total;
            total += len;
            runs++;
        }
        starts[runs] = total;
        edges = Arrays.copyOf(edges, runs);
        starts = Arrays.copyOf(starts, runs + 1);

        int stride = 1;
        while ((long) ((runs + stride - 1) / stride) * sigma > (1 << 18)) stride *= 2;
        int rows = (runs + stride - 1) / stride;
        int[] cp = new int[rows * sigma];
        int[] counts = new int[sigma];
        for (int r = 0; r < runs; r++) {
            if (r % stride == 0) System.arraycopy(counts, 0, cp, (r / stride) * sigma, sigma);
            counts[edges[r]] += starts[r + 1] - starts[r];
        }
        return new GbwtRecord(node, rank, edges, starts, stride, cp);
    }

    /** Edge index taken by the visit at {@code offset} (the BWT symbol), or -1 if out of range. */
    int edgeAt(int offset) {
        int r = runAt(offset);
        return r < 0 ? -1 : runEdge[r];
    }

    /** Number of visits at offsets {@code [0, offset)} that take edge {@code e}. */
    int rank(int offset, int e) {
        if (offset >= size()) {
            return occurrences(e);
        }
        int r = runAt(offset);
        int row = r / stride;
        int count = checkpoint[row * sigma() + e];
        for (int k = row * stride; k < r; k++) {
            if (runEdge[k] == e) count += runStart[k + 1] - runStart[k];
        }
        if (runEdge[r] == e) count += offset - runStart[r];
        return count;
    }

    int occurrences(int e) {
        int count = 0;
        for (int k = 0; k < runEdge.length; k++) {
            if (runEdge[k] == e) count += runStart[k + 1] - runStart[k];
        }
        return count;
    }

    /** Expands the whole body to its edge indexes (used for the endmarker). */
    int[] expand() {
        int[] out = new int[size()];
        for (int r = 0; r < runEdge.length; r++) Arrays.fill(out, runStart[r], runStart[r + 1], runEdge[r]);
        return out;
    }

    private int runAt(int offset) {
        if (offset < 0 || offset >= size()) return -1;
        int lo = 0, hi = runEdge.length - 1;
        while (lo < hi) {
            int mid = (lo + hi + 1) >>> 1;
            if (runStart[mid] <= offset) lo = mid;
            else hi = mid - 1;
        }
        return lo;
    }

    private static int byteCode(byte[] d, int[] p) {
        long v = 0;
        int shift = 0;
        while (true) {
            int b = d[p[0]++] & 0xff;
            v |= (long) (b & 0x7f) << shift;
            if (b < 0x80) break;
            shift += 7;
        }
        if (v > Integer.MAX_VALUE) throw new IllegalStateException("byte code value too large");
        return (int) v;
    }
}

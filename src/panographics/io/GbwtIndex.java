package panographics.io;

import java.io.IOException;
import java.util.Arrays;

/** A bidirectional GBWT in simple-sds format: topology records, path starts and path names. */
final class GbwtIndex {
    private static final int TAG = 0x6B376B37;
    private static final int METADATA_TAG = 0x6B375E7A;
    private static final long FLAG_BIDIRECTIONAL = 1, FLAG_METADATA = 2, FLAG_SIMPLE_SDS = 4;

    private final long sequences;
    private final long size;
    private final int offset;
    private final int alphabetSize;

    private final long[] recordStart;
    private final byte[] data;
    private final GbwtRecord[] records;

    private final PathName[] names; // null when the index has no path names

    // Start of each sequence: first node and its offset there, derived once from the endmarker.
    private int[] startNode;
    private int[] startOffset;

    private long minNode = -1, maxNode = -1, nodeCount = -1;

    private GbwtIndex(long sequences, long size, int offset, int alphabetSize, long[] recordStart, byte[] data, PathName[] names) {
        this.sequences = sequences;
        this.size = size;
        this.offset = offset;
        this.alphabetSize = alphabetSize;
        this.recordStart = recordStart;
        this.data = data;
        this.records = new GbwtRecord[recordStart.length];
        this.names = names;
    }

    static GbwtIndex read(SdsInput in) throws IOException {
        long w0 = in.readLong();
        if ((int) w0 != TAG) throw new IOException("not a GBWT header");
        int version = (int) (w0 >>> 32);
        long sequences = in.readLong();
        long size = in.readLong();
        long offset = in.readLong();
        long alphabetSize = in.readLong();
        long flags = in.readLong();
        if (version < 5) throw new IOException("GBWT version " + version + " is not simple-sds (need >= 5)");
        if (version > 5) throw new UnsupportedOperationException(
                "GBWT version " + version + " stores a zstd-compressed BWT; only version 5 is supported so far");
        if ((flags & FLAG_SIMPLE_SDS) == 0) throw new IOException("GBWT is in the old SDSL format; convert it to GBZ first");
        if ((flags & FLAG_BIDIRECTIONAL) == 0) throw new IOException("only bidirectional GBWTs are supported");
        if ((flags & ~7L) != 0) throw new IOException("unknown GBWT flags " + flags);

        Sds.StringArray.read(in); // GBWT tags

        Sds.SparseVector index = Sds.SparseVector.read(in);
        byte[] data = in.readPaddedBytes(in.readLong());
        int effective = (int) (alphabetSize - offset);
        if (index.ones().length != effective) throw new IOException("BWT record count / alphabet size mismatch");

        in.skipElements(in.readLong()); // document array samples (optional, unused here)

        PathName[] names = null;
        long metaLen = in.readLong();
        if ((flags & FLAG_METADATA) != 0 != (metaLen > 0)) throw new IOException("metadata flag / structure mismatch");
        if (metaLen > 0) names = readMetadata(in, sequences / 2);
        return new GbwtIndex(sequences, size, (int) offset, (int) alphabetSize, index.ones(), data, names);
    }

    private static PathName[] readMetadata(SdsInput in, long originalPaths) throws IOException {
        long w0 = in.readLong();
        if ((int) w0 != METADATA_TAG) throw new IOException("bad GBWT metadata header");
        in.readLong(); // sample count
        in.readLong(); // haplotype count
        in.readLong(); // contig count
        long flags = in.readLong();
        long n = in.readLong();
        long[] raw = in.readLongs(n * 2);
        Sds.StringArray samples = Sds.Dictionary.read(in).strings();
        Sds.StringArray contigs = Sds.Dictionary.read(in).strings();
        if ((flags & 1) == 0) return null;
        if (n != originalPaths) throw new IOException("path name count " + n + " != path count " + originalPaths);
        PathName[] names = new PathName[(int) n];
        for (int i = 0; i < names.length; i++) {
            int sample = (int) raw[2 * i], contig = (int) (raw[2 * i] >>> 32);
            int phase = (int) raw[2 * i + 1], fragment = (int) (raw[2 * i + 1] >>> 32);
            names[i] = new PathName(
                    sample < samples.size() ? samples.get(sample) : Integer.toString(sample),
                    contig < contigs.size() ? contigs.get(contig) : Integer.toString(contig),
                    phase, fragment);
        }
        return names;
    }

    int alphabetOffset() {
        return offset;
    }

    int pathCount() {
        return (int) (sequences / 2);
    }

    PathName pathName(int path) {
        if (names != null) return names[path];
        return new PathName("unnamed", Integer.toString(path), 0, 0);
    }

    long totalForwardSteps() {
        return (size - sequences) / 2;
    }

    /** Record for GBWT node {@code node}; empty if the node is absent. */
    GbwtRecord record(int node) {
        if (node < 0 || node >= alphabetSize) return GbwtRecord.EMPTY;
        int eff;
        if (node == 0) eff = 0;
        else if (node <= offset) return GbwtRecord.EMPTY;
        else eff = node - offset;
        GbwtRecord r = records[eff];
        if (r == null) {
            int from = (int) recordStart[eff];
            int to = eff + 1 < recordStart.length ? (int) recordStart[eff + 1] : data.length;
            r = GbwtRecord.decode(data, from, to);
            // Keep only records that are costly to decode: caching millions of small ones (a large graph) would
            // take gigabytes, and decoding a small one again is cheap.
            if (to - from > 48 || node == 0) records[eff] = r;
        }
        return r;
    }

    boolean hasNode(long gbwtNode) {
        return gbwtNode > 0 && gbwtNode < alphabetSize && record((int) gbwtNode).sigma() > 0;
    }

    private void scanNodes() {
        long min = Long.MAX_VALUE, max = -1, count = 0;
        for (int v = Math.max(2, offset + 1); v < alphabetSize; v++) {
            if ((v & 1) == 0 && record(v).sigma() > 0) {
                count++;
                min = Math.min(min, v / 2);
                max = Math.max(max, v / 2);
            }
        }
        minNode = min;
        maxNode = max;
        nodeCount = count;
    }

    long minNode() {
        if (nodeCount < 0) scanNodes();
        return minNode;
    }

    long maxNode() {
        if (nodeCount < 0) scanNodes();
        return maxNode;
    }

    long countNodes() {
        if (nodeCount < 0) scanNodes();
        return nodeCount;
    }

    private synchronized void ensureStarts() {
        if (startNode != null) return;
        GbwtRecord end = record(0);
        int[] body = end.expand();
        int[] count = new int[end.sigma()];
        int[] sn = new int[body.length];
        int[] so = new int[body.length];
        for (int j = 0; j < body.length; j++) {
            int e = body[j];
            sn[j] = end.edgeNode[e];
            so[j] = (int) (end.edgeRank[e] + count[e]++);
        }
        startOffset = so;
        startNode = sn;
    }

    /** Forward visits of original path {@code path} as GBWT nodes (handles). */
    long[] walk(int path) {
        ensureStarts();
        int seq = 2 * path;
        long[] out = new long[64];
        int n = 0;
        int node = startNode[seq], off = startOffset[seq];
        while (node != 0) {
            if (n == out.length) out = Arrays.copyOf(out, n * 2);
            out[n++] = node;
            GbwtRecord r = record(node);
            int e = r.edgeAt(off);
            if (e < 0) throw new IllegalStateException("walk left record of node " + node + " at offset " + off);
            off = (int) (r.edgeRank[e] + r.rank(off, e));
            node = r.edgeNode[e];
        }
        return Arrays.copyOf(out, n);
    }
}

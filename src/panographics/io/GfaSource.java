package panographics.io;

import java.io.Closeable;
import java.io.IOException;
import java.io.InputStream;
import java.nio.channels.Channels;
import java.nio.channels.FileChannel;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.zip.GZIPInputStream;

import panographics.model.GraphSource;

/**
 * A GFA 1.0/1.1 graph (plain or gzip-compressed) read as a {@link GraphSource}. Segments ({@code S}) give node
 * labels; paths ({@code P}) and walks ({@code W}) give the haplotypes. Links ({@code L}) are only consulted by
 * {@link #hasLink}, which tells whether a link closes a path into a circle; the paths define everything else.
 *
 * <p>Only segments and path names stay in memory. The constructor makes one pass over the file; walks are parsed
 * again on demand, by seeking to the remembered line offset for plain files or by streaming for gzip files.
 *
 * <p>If every segment name is a positive integer, the names are the node ids. Otherwise nodes are numbered 1..n in
 * order of appearance and {@link #segmentName(int)} gives the original name.
 */
public final class GfaSource implements GraphSource {
    private final Path file;
    private final boolean gzip;
    private final byte[][] seq;        // by node id
    private final int maxId;
    private final int segmentCount;
    /** Segment names by node id when the names are not plain numbers; null in numeric mode. */
    private final byte[][] names;
    private final int[] nameTable;     // open-addressing hash of node ids by name (non-numeric mode)
    private final ArrayList<String> pathNames = new ArrayList<>();
    private long[] pathOffset = new long[64];
    private final boolean nonzeroOverlaps;
    private final int linkCount;
    /** Links as {@link GfaWriter#canonical} keys; null if there are none. */
    private final GfaWriter.LongSet links;

    public GfaSource(Path file) throws IOException {
        this.file = file;
        this.gzip = isGzip(file);
        ArrayList<String> segNames = new ArrayList<>();
        ArrayList<byte[]> segSeqs = new ArrayList<>();
        boolean numeric = true;
        long maxNumeric = 0;
        boolean overlaps = false;
        int links = 0;
        ArrayList<String[]> rawLinks = new ArrayList<>();
        try (LineReader r = new LineReader(open(file), 1 << 20)) {
            while (r.readLine()) {
                byte[] a = r.buf;
                int off = r.off, end = r.off + r.len;
                if (r.len == 0 || a[off] == '#') continue;
                byte type = a[off];
                if (r.len > 1 && a[off + 1] != '\t') {
                    if (type == 'S' || type == 'P' || type == 'W' || type == 'L' || type == 'H') {
                        throw new IOException(where(r) + "record type must be followed by a tab");
                    }
                    continue;
                }
                switch (type) {
                    case 'S' -> {
                        int t1 = off + 1, t2 = indexOf(a, '\t', t1 + 1, end);
                        if (t2 < 0) throw new IOException(where(r) + "S line has no sequence field");
                        int t3 = indexOf(a, '\t', t2 + 1, end);
                        if (t3 < 0) t3 = end;
                        if (t2 == t1 + 1) throw new IOException(where(r) + "S line has an empty name");
                        String name = new String(a, t1 + 1, t2 - t1 - 1, StandardCharsets.UTF_8);
                        if (t3 - t2 - 1 == 1 && a[t2 + 1] == '*') {
                            throw new IOException(where(r) + "segment " + name
                                    + " has no sequence ('*'); GFA files without segment sequences are not supported");
                        }
                        if (t3 == t2 + 1) throw new IOException(where(r) + "segment " + name + " has an empty sequence");
                        long v = numeric ? parsePositive(a, t1 + 1, t2) : -1;
                        if (v < 0) numeric = false;
                        else maxNumeric = Math.max(maxNumeric, v);
                        segNames.add(name);
                        segSeqs.add(Arrays.copyOfRange(a, t2 + 1, t3));
                    }
                    case 'P' -> {
                        int t1 = off + 1, t2 = indexOf(a, '\t', t1 + 1, end);
                        if (t2 < 0) throw new IOException(where(r) + "P line has no steps field");
                        int t3 = indexOf(a, '\t', t2 + 1, end);
                        if (t3 >= 0 && !zeroOverlaps(a, t3 + 1, end)) overlaps = true;
                        addPath(new String(a, t1 + 1, t2 - t1 - 1, StandardCharsets.UTF_8), r.lineStart);
                    }
                    case 'W' -> {
                        int[] t = tabs(a, off, end, 6);
                        if (t == null) throw new IOException(where(r) + "W line needs 7 fields");
                        String sample = str(a, t[0] + 1, t[1]);
                        String hap = str(a, t[1] + 1, t[2]);
                        String seqId = str(a, t[2] + 1, t[3]);
                        String start = str(a, t[3] + 1, t[4]);
                        String name = PathName.GENERIC_SAMPLE.equals(sample) ? seqId : sample + "#" + hap + "#" + seqId;
                        // A walk that starts inside its contig is a fragment; name it like PathName does for GBZ.
                        if (!start.equals("*") && !start.equals("0") && !start.isEmpty()) name += "@" + start;
                        addPath(name, r.lineStart);
                    }
                    case 'L' -> {
                        links++;
                        int[] t = tabs(a, off, end, 4);
                        if (t != null) {
                            int e = indexOf(a, '\t', t[3] + 1, end);
                            rawLinks.add(new String[]{str(a, t[0] + 1, t[1]), str(a, t[1] + 1, t[2]),
                                    str(a, t[2] + 1, t[3]), str(a, t[3] + 1, e < 0 ? end : e)});
                        }
                    }
                    default -> { }
                }
            }
        }
        this.nonzeroOverlaps = overlaps;
        this.linkCount = links;
        this.segmentCount = segNames.size();
        int n = segmentCount;
        if (numeric && n > 0 && maxNumeric < (1 << 29) && maxNumeric <= 4L * n + 1_000_000) {
            maxId = (int) maxNumeric;
            seq = new byte[maxId + 1][];
            for (int i = 0; i < n; i++) {
                int id = Integer.parseInt(segNames.get(i));
                if (seq[id] != null) throw new IOException(file + ": segment " + id + " is defined twice");
                seq[id] = segSeqs.get(i);
            }
            names = null;
            nameTable = null;
        } else {
            if (n >= (1 << 29)) throw new IOException(file + ": too many segments");
            maxId = n;
            seq = new byte[n + 1][];
            names = new byte[n + 1][];
            int cap = Integer.highestOneBit(Math.max(4, n) * 2) * 2;
            nameTable = new int[cap];
            for (int i = 0; i < n; i++) {
                int id = i + 1;
                byte[] nm = segNames.get(i).getBytes(StandardCharsets.UTF_8);
                if (lookup(nm, 0, nm.length) != 0) {
                    throw new IOException(file + ": segment " + segNames.get(i) + " is defined twice");
                }
                names[id] = nm;
                seq[id] = segSeqs.get(i);
                int slot = hash(nm, 0, nm.length) & (cap - 1);
                while (nameTable[slot] != 0) slot = (slot + 1) & (cap - 1);
                nameTable[slot] = id;
            }
        }
        GfaWriter.LongSet ls = null;
        for (String[] l : rawLinks) {
            byte[] f = l[0].getBytes(StandardCharsets.UTF_8), t = l[2].getBytes(StandardCharsets.UTF_8);
            int from = nodeId(f, 0, f.length), to = nodeId(t, 0, t.length);
            boolean fo = l[1].equals("+") || l[1].equals("-"), tob = l[3].equals("+") || l[3].equals("-");
            if (from == 0 || to == 0 || !fo || !tob) continue; // a malformed link cannot close a circle; skip it
            if (ls == null) ls = new GfaWriter.LongSet(rawLinks.size());
            ls.add(GfaWriter.canonical(2 * from + (l[1].equals("-") ? 1 : 0), 2 * to + (l[3].equals("-") ? 1 : 0)));
        }
        this.links = ls;
    }

    @Override public boolean randomAccess() { return !gzip; }

    @Override
    public boolean hasLink(int from, int to) {
        return links != null && links.contains(GfaWriter.canonical(from, to));
    }

    private void addPath(String name, long offset) {
        int p = pathNames.size();
        if (p == pathOffset.length) pathOffset = Arrays.copyOf(pathOffset, p * 2);
        pathOffset[p] = offset;
        pathNames.add(name);
    }

    // ------------------------------------------------------------------ GraphSource

    @Override public int pathCount() { return pathNames.size(); }

    @Override public String pathName(int path) { return pathNames.get(path); }

    @Override public int maxNodeId() { return maxId; }

    @Override public boolean hasNode(int nodeId) { return nodeId > 0 && nodeId <= maxId && seq[nodeId] != null; }

    @Override public byte[] sequence(int nodeId) { return seq[nodeId]; }

    /** The segment name of a node id as written in the file. */
    public String segmentName(int id) {
        if (names == null) return Integer.toString(id);
        return new String(names[id], StandardCharsets.UTF_8);
    }

    public int segmentCount() { return segmentCount; }

    public boolean isGzip() { return gzip; }

    @Override
    public int[] walk(int path) throws IOException {
        if (path < 0 || path >= pathNames.size()) throw new IndexOutOfBoundsException("path " + path);
        int[][] result = new int[1][];
        if (!gzip) {
            try (FileChannel ch = FileChannel.open(file, StandardOpenOption.READ)) {
                ch.position(pathOffset[path]);
                try (LineReader r = new LineReader(Channels.newInputStream(ch), 1 << 16)) {
                    if (!r.readLine()) throw new IOException(file + ": path " + pathName(path) + " vanished (file changed?)");
                    int[][] buf = {new int[1024]};
                    int len = parseWalkLine(r, path, buf);
                    if (len < 0) throw new IOException(file + ": path " + pathName(path) + " vanished (file changed?)");
                    return Arrays.copyOf(buf[0], len);
                }
            }
        }
        scan(path, (p, h, len) -> result[0] = Arrays.copyOf(h, len));
        return result[0];
    }

    @Override
    public void forEachWalk(WalkVisitor visitor) throws IOException {
        scan(-1, visitor);
    }

    /** Streams the file and visits every path, or only {@code only} (stopping after it) when it is not -1. */
    private void scan(int only, WalkVisitor visitor) throws IOException {
        int[][] buf = {new int[1024]};
        int path = 0;
        try (LineReader r = new LineReader(open(file), 1 << 20)) {
            while (path < pathNames.size() && r.readLine()) {
                if (r.len < 2 || r.buf[r.off + 1] != '\t') continue;
                byte t = r.buf[r.off];
                if (t != 'P' && t != 'W') continue;
                if (only >= 0 && path != only) { path++; continue; }
                int len = parseWalkLine(r, path, buf);
                visitor.visit(path, buf[0], len);
                if (only >= 0) return;
                path++;
            }
        }
        if (path != pathNames.size()) throw new IOException(file + ": fewer paths than on the first read (file changed?)");
    }

    /** Parses the steps of the P or W line in {@code r} into {@code buf[0]} (grown as needed); -1 if not a path line. */
    private int parseWalkLine(LineReader r, int path, int[][] buf) throws IOException {
        byte[] a = r.buf;
        int off = r.off, end = r.off + r.len;
        if (r.len < 2 || a[off + 1] != '\t') return -1;
        int[] out = buf[0];
        int n = 0;
        if (a[off] == 'P') {
            int t2 = indexOf(a, '\t', off + 2, end);
            int t3 = indexOf(a, '\t', t2 + 1, end);
            if (t3 < 0) t3 = end;
            int i = t2 + 1;
            while (i < t3) {
                int j = i;
                while (j < t3 && a[j] != ',') j++;
                if (j - i < 2) throw new IOException(stepError(path, a, i, j));
                byte o = a[j - 1];
                if (o != '+' && o != '-') throw new IOException(stepError(path, a, i, j));
                int id = nodeId(a, i, j - 1);
                if (id <= 0) throw new IOException(unknown(path, a, i, j - 1));
                if (n == out.length) out = buf[0] = Arrays.copyOf(out, n * 2);
                out[n++] = 2 * id + (o == '-' ? 1 : 0);
                i = j + 1;
            }
        } else if (a[off] == 'W') {
            int[] t = tabs(a, off, end, 6);
            int i = t[5] + 1;
            int stop = indexOf(a, '\t', i, end);
            if (stop < 0) stop = end;
            if (stop - i == 1 && a[i] == '*') return 0;
            while (i < stop) {
                byte o = a[i];
                if (o != '>' && o != '<') throw new IOException(stepError(path, a, i, stop));
                int j = i + 1;
                while (j < stop && a[j] != '>' && a[j] != '<') j++;
                int id = nodeId(a, i + 1, j);
                if (id <= 0) throw new IOException(unknown(path, a, i + 1, j));
                if (n == out.length) out = buf[0] = Arrays.copyOf(out, n * 2);
                out[n++] = 2 * id + (o == '<' ? 1 : 0);
                i = j;
            }
        } else {
            return -1;
        }
        return n;
    }

    /** Node id of the segment name in {@code a[from, to)}, or 0 if there is no such segment. */
    private int nodeId(byte[] a, int from, int to) {
        if (names == null) {
            long v = parsePositive(a, from, to);
            return v > 0 && v <= maxId && seq[(int) v] != null ? (int) v : 0;
        }
        return lookup(a, from, to);
    }

    private int lookup(byte[] a, int from, int to) {
        int mask = nameTable.length - 1;
        int slot = hash(a, from, to) & mask;
        while (true) {
            int id = nameTable[slot];
            if (id == 0) return 0;
            byte[] nm = names[id];
            if (nm.length == to - from && Arrays.equals(nm, 0, nm.length, a, from, to)) return id;
            slot = (slot + 1) & mask;
        }
    }

    private static int hash(byte[] a, int from, int to) {
        int h = 0x811c9dc5;
        for (int i = from; i < to; i++) h = (h ^ a[i]) * 0x01000193;
        return h ^ (h >>> 16);
    }

    private String stepError(int path, byte[] a, int from, int to) {
        return file + ": path " + pathName(path) + ": malformed step '" + str(a, from, Math.min(to, from + 60)) + "'";
    }

    private String unknown(int path, byte[] a, int from, int to) {
        return file + ": path " + pathName(path) + " uses undefined segment '" + str(a, from, Math.min(to, from + 60)) + "'";
    }

    @Override
    public String describe() {
        StringBuilder sb = new StringBuilder("GFA ").append(file.getFileName());
        if (gzip) sb.append(" (gzip)");
        sb.append(": ").append(segmentCount).append(" segments, ").append(pathNames.size()).append(" paths");
        if (linkCount > 0) sb.append(", ").append(linkCount).append(" links");
        if (names != null) sb.append(", segment names renumbered");
        if (nonzeroOverlaps) sb.append("; WARNING: nonzero P-line overlaps ignored");
        return sb.toString();
    }

    @Override public String toString() { return describe(); }

    // ------------------------------------------------------------------ helpers

    private static String where(LineReader r) {
        return "line " + r.lineNo + ": ";
    }

    private static String str(byte[] a, int from, int to) {
        return new String(a, from, to - from, StandardCharsets.UTF_8);
    }

    static int indexOf(byte[] a, char c, int from, int to) {
        for (int i = from; i < to; i++) if (a[i] == c) return i;
        return -1;
    }

    /** Positions of the first {@code k} tabs of the line (the first one right after the record type), or null. */
    private static int[] tabs(byte[] a, int off, int end, int k) {
        int[] t = new int[k];
        int i = off;
        for (int f = 0; f < k; f++) {
            i = indexOf(a, '\t', i, end);
            if (i < 0) return null;
            t[f] = i++;
        }
        return t;
    }

    /** Decimal value of {@code a[from, to)} if it is a positive integer without sign or leading zero, else -1. */
    static long parsePositive(byte[] a, int from, int to) {
        if (from >= to || to - from > 12 || a[from] == '0') return -1;
        long v = 0;
        for (int i = from; i < to; i++) {
            int d = a[i] - '0';
            if (d < 0 || d > 9) return -1;
            v = v * 10 + d;
        }
        return v;
    }

    /** True if the overlaps field {@code a[from, to)} is empty, {@code *}, or only {@code 0M} entries. */
    private static boolean zeroOverlaps(byte[] a, int from, int to) {
        int t = indexOf(a, '\t', from, to);
        if (t >= 0) to = t; // optional tags follow
        if (to == from || (to - from == 1 && a[from] == '*')) return true;
        int i = from;
        while (i < to) {
            int j = i;
            while (j < to && a[j] != ',') j++;
            boolean zero = j - i >= 2 && a[j - 1] == 'M';
            for (int k = i; k < j - 1 && zero; k++) zero = a[k] == '0';
            if (!zero && j > i) return false;
            i = j + 1;
        }
        return true;
    }

    /** True if the file starts with the gzip magic bytes. */
    static boolean isGzip(Path p) throws IOException {
        try (InputStream in = Files.newInputStream(p)) {
            return in.read() == 0x1f && in.read() == 0x8b;
        }
    }

    /** Opens a file for reading, decompressing it if it is gzip (detected by content). */
    static InputStream open(Path p) throws IOException {
        InputStream in = Files.newInputStream(p);
        if (isGzip(p)) return new GZIPInputStream(in, 1 << 16);
        return in;
    }

    /**
     * Fast line reader over bytes. After {@link #readLine()} the line (without {@code \n} or {@code \r\n}) is
     * {@code buf[off, off + len)}; it is valid until the next call. {@link #lineStart} is its byte offset in the
     * (decompressed) stream.
     */
    static final class LineReader implements Closeable {
        private final InputStream in;
        private final byte[] chunk;
        private int pos, lim;
        private long chunkStart;
        private byte[] line = new byte[1 << 12];
        byte[] buf;
        int off, len;
        long lineStart;
        long lineNo;

        LineReader(InputStream in, int bufferSize) {
            this.in = in;
            this.chunk = new byte[bufferSize];
        }

        boolean readLine() throws IOException {
            lineStart = chunkStart + pos;
            boolean got = false;
            int n = 0; // bytes collected in 'line' when the line spans chunks
            while (true) {
                if (pos >= lim) {
                    if (!fill()) {
                        if (!got) return false;
                        buf = line;
                        off = 0;
                        len = n;
                        break;
                    }
                }
                got = true;
                byte[] c = chunk;
                int i = pos, l = lim;
                while (i < l && c[i] != '\n') i++;
                if (i < l) {
                    if (n == 0) {
                        buf = c;
                        off = pos;
                        len = i - pos;
                    } else {
                        n = append(n, c, pos, i - pos);
                        buf = line;
                        off = 0;
                        len = n;
                    }
                    pos = i + 1;
                    break;
                }
                n = append(n, c, pos, l - pos);
                pos = l;
            }
            if (len > 0 && buf[off + len - 1] == '\r') len--;
            lineNo++;
            return true;
        }

        private int append(int n, byte[] src, int from, int count) {
            if (n + count > line.length) line = Arrays.copyOf(line, Math.max(line.length * 2, n + count));
            System.arraycopy(src, from, line, n, count);
            return n + count;
        }

        private boolean fill() throws IOException {
            chunkStart += lim;
            pos = 0;
            lim = 0;
            while (true) {
                int k = in.read(chunk, 0, chunk.length);
                if (k < 0) return false;
                if (k > 0) { lim = k; return true; }
            }
        }

        @Override public void close() throws IOException { in.close(); }
    }
}

package panographics.io;

import java.io.IOException;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.AtomicMoveNotSupportedException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.Arrays;
import java.util.function.IntConsumer;
import java.util.zip.Deflater;
import java.util.zip.GZIPOutputStream;

import panographics.model.Allele;
import panographics.model.Pangenome;
import panographics.model.Site;

/**
 * Writes a {@link Pangenome} as GFA 1.1: the nodes in use, every edge some haplotype walks (once per
 * reverse-complement pair, overlap {@code 0M}), and one {@code P} line per haplotype. Gzip-compressed if the file
 * name ends with {@code .gz}. The file is written next to the target and then moved over it.
 */
public final class GfaWriter {
    private GfaWriter() {}

    public static void write(Pangenome pg, Path out, IntConsumer progressPercent) throws IOException {
        IntConsumer progress = progressPercent != null ? progressPercent : p -> { };
        Path abs = out.toAbsolutePath();
        Path tmp = abs.resolveSibling(abs.getFileName() + ".part");
        boolean gz = abs.getFileName().toString().toLowerCase().endsWith(".gz");
        boolean ok = false;
        try (OutputStream raw = Files.newOutputStream(tmp)) {
            OutputStream os = gz ? new FastGzip(raw) : raw;
            ByteSink w = new ByteSink(os);
            w.ascii("H\tVN:Z:1.1\n");

            // Segments.
            Analysis an = analyze(pg);
            boolean[] used = an.used();
            for (int id = 1; id < used.length; id++) {
                if (!used[id]) continue;
                w.ascii("S\t").num(id).tab().bytes(pg.nodes.forward(id)).nl();
            }
            progress.accept(2);

            // Links. A circular genome also gets the link from each haplotype's end back to its start; the paths
            // stay one turn long, as GFA paths of circular genomes usually are.
            long[] edges = pg.hasWrapEdge() ? withClosingLinks(pg, an.edges()) : an.edges();
            for (long e : edges) {
                int from = (int) (e >>> 32), to = (int) e;
                w.ascii("L\t").num(from >>> 1).tab().orient(from).tab().num(to >>> 1).tab().orient(to).ascii("\t0M\n");
            }
            progress.accept(5);

            // Paths.
            int haps = pg.hapCount();
            int lastPct = 5;
            for (int h = 0; h < haps; h++) {
                w.ascii("P\t").name(pg.hap(h).name()).tab();
                int[] walk = pg.walk(h);
                for (int k = 0; k < walk.length; k++) {
                    if (k > 0) w.ch(',');
                    w.num(walk[k] >>> 1).ch((walk[k] & 1) == 0 ? '+' : '-');
                }
                w.ascii("\t*\n");
                int pct = 5 + (int) (95L * (h + 1) / haps);
                if (pct != lastPct) progress.accept(lastPct = pct);
            }
            w.flush();
            if (gz) ((FastGzip) os).finish();
            ok = true;
        } finally {
            if (!ok) Files.deleteIfExists(tmp);
        }
        try {
            Files.move(tmp, abs, StandardCopyOption.REPLACE_EXISTING, StandardCopyOption.ATOMIC_MOVE);
        } catch (AtomicMoveNotSupportedException e) {
            Files.move(tmp, abs, StandardCopyOption.REPLACE_EXISTING);
        }
        progress.accept(100);
    }

    /** {@code edges} plus, for every haplotype, the edge from its last handle back to its first, sorted. */
    static long[] withClosingLinks(Pangenome pg, long[] edges) {
        LongSet set = new LongSet(edges.length + 16);
        for (long e : edges) set.add(e);
        for (int h = 0; h < pg.hapCount(); h++) {
            int[] w = pg.walk(h);
            if (w.length > 0) set.add(canonical(w[w.length - 1], w[0]));
        }
        long[] out = set.toArray();
        Arrays.sort(out);
        return out;
    }

    /** Nodes used by some haplotype walk, on the backbone, or in a site's reference allele, by node id. */
    static boolean[] usedNodes(Pangenome pg) {
        return analyze(pg).used;
    }

    /**
     * Every edge walked by some haplotype, from the site structure: backbone adjacencies outside site interiors, each
     * carried allele's internal edges and its edges to the anchors, and the anchor-to-anchor edge of carried empty
     * alleles and of missing data. Each edge is {@code (fromHandle << 32) | toHandle} in canonical orientation
     * (see {@link #canonical}), sorted.
     */
    public static long[] edges(Pangenome pg) {
        return analyze(pg).edges;
    }

    private record Analysis(boolean[] used, long[] edges) {}

    /**
     * Mirrors {@link Pangenome#walk}: a haplotype that departs at a tail site walks the backbone only up to that
     * site's anchor (ordinary sites at or after it are skipped) and then the tail allele; any other haplotype walks
     * the whole backbone. At a site it reaches, a negative code (missing) joins the two anchors directly. Allele use
     * is taken from the codes, not from the counts, so stale counts cannot produce a wrong file. A departing
     * haplotype whose last ordinary site reaches past its tail anchor (not expected from SiteBuilder) is handled by
     * walking it.
     */
    private static Analysis analyze(Pangenome pg) {
        int haps = pg.hapCount(), nb = pg.backboneNodes(), normal = pg.normalSites(), nsites = pg.siteCount();
        boolean[] used = new boolean[pg.nodes.maxId() + 1];
        for (int k = 0; k < nb; k++) used[pg.backboneHandle(k) >>> 1] = true;
        for (Site s : pg.sites()) {
            for (int i = 0; i < s.alleleCount(); i++) {
                Allele al = s.allele(i);
                if (al.count() > 0 || i == s.ref()) for (int x : al.walk) used[x >>> 1] = true;
            }
        }
        LongSet set = new LongSet(1 << 12);
        if (haps == 0) return new Analysis(used, new long[0]);

        // Extent of each haplotype along the backbone.
        int[] dep = new int[haps], stop = new int[haps];
        boolean[] irregular = new boolean[haps];
        int maxStop = 0;
        for (int h = 0; h < haps; h++) {
            dep[h] = pg.departure(h);
            stop[h] = dep[h] < 0 ? nb : pg.site(dep[h]).a() + 1;
            if (dep[h] >= 0) {
                for (int i = 0; i < normal && pg.site(i).a() < stop[h] - 1; i++) {
                    if (pg.site(i).b() >= stop[h]) irregular[h] = true;
                }
            }
            if (irregular[h]) {
                int[] w = pg.walk(h);
                for (int k = 0; k < w.length; k++) {
                    used[w[k] >>> 1] = true;
                    if (k + 1 < w.length) set.add(canonical(w[k], w[k + 1]));
                }
            } else {
                maxStop = Math.max(maxStop, stop[h]);
            }
        }

        boolean[] covered = new boolean[Math.max(0, nb - 1)];
        for (int i = 0; i < nsites; i++) {
            Site s = pg.site(i);
            int a = s.a(), b = s.b();
            boolean tail = i >= normal;
            if (!tail) for (int k = Math.max(0, a); k < Math.min(b, nb - 1); k++) covered[k] = true;
            boolean[] carried = new boolean[s.alleleCount()];
            boolean missing = false;
            for (int h = 0; h < haps; h++) {
                if (irregular[h]) continue;
                int c = s.code(h);
                if (tail) {
                    if (dep[h] == i && c > 0) carried[c] = true;
                } else if (dep[h] < 0 || a < stop[h] - 1) {
                    if (c >= 0) carried[c] = true;
                    else missing = true;
                }
            }
            for (int c = 0; c < carried.length; c++) {
                if (!carried[c]) continue;
                int[] w = s.allele(c).walk;
                for (int x : w) used[x >>> 1] = true;
                if (w.length == 0) {
                    if (!tail && a >= 0 && b < nb) set.add(canonical(pg.backboneHandle(a), pg.backboneHandle(b)));
                    continue;
                }
                if (a >= 0) set.add(canonical(pg.backboneHandle(a), w[0]));
                for (int k = 0; k + 1 < w.length; k++) set.add(canonical(w[k], w[k + 1]));
                if (!tail && b < nb) set.add(canonical(w[w.length - 1], pg.backboneHandle(b)));
            }
            if (missing && a >= 0 && b < nb) set.add(canonical(pg.backboneHandle(a), pg.backboneHandle(b)));
        }
        for (int k = 0; k + 1 < maxStop; k++) {
            if (!covered[k]) set.add(canonical(pg.backboneHandle(k), pg.backboneHandle(k + 1)));
        }
        long[] out = set.toArray();
        Arrays.sort(out);
        return new Analysis(used, out);
    }

    /** Brute-force edge set from every haplotype's walk, in the same form as {@link #edges}. For testing. */
    public static long[] edgesFromWalks(Pangenome pg) {
        LongSet set = new LongSet(1 << 12);
        for (int h = 0; h < pg.hapCount(); h++) {
            int[] w = pg.walk(h);
            for (int k = 0; k + 1 < w.length; k++) set.add(canonical(w[k], w[k + 1]));
        }
        long[] out = set.toArray();
        Arrays.sort(out);
        return out;
    }

    /** The edge {@code from -> to} or its reverse-complement twin {@code to^1 -> from^1}, whichever key is smaller. */
    public static long canonical(int from, int to) {
        long e = ((long) from << 32) | (to & 0xffffffffL);
        long r = ((long) (to ^ 1) << 32) | ((from ^ 1) & 0xffffffffL);
        return Math.min(e, r);
    }

    // ------------------------------------------------------------------ internals

    /** Open-addressing set of non-negative longs. */
    static final class LongSet {
        private long[] t;
        private int size;

        LongSet(int cap) { t = new long[Integer.highestOneBit(Math.max(16, cap)) * 2]; Arrays.fill(t, -1); }

        void add(long v) {
            int mask = t.length - 1;
            int i = mix(v) & mask;
            while (t[i] != -1) {
                if (t[i] == v) return;
                i = (i + 1) & mask;
            }
            t[i] = v;
            if (++size * 2 > t.length) grow();
        }

        private void grow() {
            long[] old = t;
            t = new long[old.length * 2];
            Arrays.fill(t, -1);
            size = 0;
            for (long v : old) if (v != -1) add(v);
        }

        boolean contains(long v) {
            int mask = t.length - 1;
            for (int i = mix(v) & mask; t[i] != -1; i = (i + 1) & mask) if (t[i] == v) return true;
            return false;
        }

        long[] toArray() {
            long[] out = new long[size];
            int n = 0;
            for (long v : t) if (v != -1) out[n++] = v;
            return out;
        }

        private static int mix(long v) {
            v *= 0x9E3779B97F4A7C15L;
            return (int) (v ^ (v >>> 29));
        }
    }

    /** Gzip at a fast compression level (GFA paths are very repetitive, so the ratio barely suffers). */
    private static final class FastGzip extends GZIPOutputStream {
        FastGzip(OutputStream out) throws IOException {
            super(out, 1 << 16);
            def.setLevel(Deflater.BEST_SPEED);
        }
    }

    /** Buffered byte writer with manual number formatting. */
    static final class ByteSink {
        private final OutputStream out;
        private final byte[] b = new byte[1 << 20];
        private int n;

        ByteSink(OutputStream out) { this.out = out; }

        private void room(int k) throws IOException {
            if (n + k > b.length) flushBuffer();
        }

        private void flushBuffer() throws IOException {
            out.write(b, 0, n);
            n = 0;
        }

        void flush() throws IOException {
            flushBuffer();
            out.flush();
        }

        ByteSink ch(char c) throws IOException {
            if (n == b.length) flushBuffer();
            b[n++] = (byte) c;
            return this;
        }

        ByteSink tab() throws IOException { return ch('\t'); }

        ByteSink nl() throws IOException { return ch('\n'); }

        ByteSink orient(int handle) throws IOException { return ch((handle & 1) == 0 ? '+' : '-'); }

        ByteSink ascii(String s) throws IOException {
            room(s.length());
            if (s.length() > b.length) { bytes(s.getBytes(StandardCharsets.US_ASCII)); return this; }
            for (int i = 0; i < s.length(); i++) b[n++] = (byte) s.charAt(i);
            return this;
        }

        ByteSink bytes(byte[] s) throws IOException {
            if (s.length > b.length - n) {
                flushBuffer();
                if (s.length > b.length) { out.write(s); return this; }
            }
            System.arraycopy(s, 0, b, n, s.length);
            n += s.length;
            return this;
        }

        /** A path name with whitespace replaced by '_'. */
        ByteSink name(String s) throws IOException {
            StringBuilder sb = null;
            for (int i = 0; i < s.length(); i++) {
                if (Character.isWhitespace(s.charAt(i))) {
                    if (sb == null) sb = new StringBuilder(s);
                    sb.setCharAt(i, '_');
                }
            }
            return bytes((sb != null ? sb.toString() : s).getBytes(StandardCharsets.UTF_8));
        }

        ByteSink num(int v) throws IOException {
            room(11);
            if (v < 0) { b[n++] = '-'; v = -v; }
            if (v < 10) { b[n++] = (byte) ('0' + v); return this; }
            int digits = 0;
            for (int x = v; x > 0; x /= 10) digits++;
            int end = n + digits;
            for (int i = end - 1; i >= n; i--) { b[i] = (byte) ('0' + v % 10); v /= 10; }
            n = end;
            return this;
        }
    }
}

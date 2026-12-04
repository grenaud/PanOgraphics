package panographics.model;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.function.Consumer;

/**
 * Turns a graph with haplotype paths into a {@link Pangenome} relative to a backbone path.
 *
 * <ol>
 *   <li><b>Anchors.</b> Along each path, the visits to backbone nodes (same orientation, increasing backbone index)
 *       are anchors. Virtual anchors {@code -1} and {@code n} sit before the start and after the end.</li>
 *   <li><b>Detours.</b> Between two consecutive anchors {@code i < j}, anything other than a plain step
 *       {@code j = i + 1} is a detour covering the open interval {@code (i, j)}.</li>
 *   <li><b>Sites.</b> Detours whose open intervals overlap are merged into sites.</li>
 *   <li><b>Alleles.</b> Each path's walk between a site's two anchors is its allele there. Every path hits every
 *       site boundary, because a path that skipped one would have a detour overlapping that site.</li>
 * </ol>
 */
public final class SiteBuilder {
    private static final String[] PREFERRED = {"rCRS", "NC_012920.1", "NC_012920", "H2a2a1"};

    private SiteBuilder() {}

    /**
     * A good default backbone: a path named like the revised Cambridge Reference Sequence (or {@code H2a2a1},
     * its haplogroup in PhyloTree) if present, so that mutations read like HaploGrep's; otherwise the first path
     * that never revisits a node.
     */
    public static int chooseBackbone(GraphSource source) throws IOException {
        GraphSource src = CircularSource.of(source);
        Map<String, Integer> byName = new HashMap<>();
        for (int p = 0; p < src.pathCount(); p++) byName.putIfAbsent(src.pathName(p), p);
        for (String n : PREFERRED) {
            Integer p = byName.get(n);
            if (p != null && repeatFree(src, src.walk(p))) return p;
        }
        for (int p = 0; p < src.pathCount(); p++) if (repeatFree(src, src.walk(p))) return p;
        throw new IllegalArgumentException("every path visits some node twice, so none can be the backbone");
    }

    static boolean repeatFree(GraphSource src, int[] walk) {
        BitSet seen = new BitSet(src.maxNodeId() + 1);
        for (int h : walk) {
            if (seen.get(h >>> 1)) return false;
            seen.set(h >>> 1);
        }
        return true;
    }

    /**
     * Thrown by {@link #build(GraphSource, int, Consumer, boolean)} when some paths never touch the backbone: the
     * graph probably has separate components (see {@link Components}), each needing its own backbone.
     */
    public static final class Detached extends RuntimeException {
        public final int paths;

        Detached(int paths) {
            super(paths + " paths never touch the backbone");
            this.paths = paths;
        }
    }

    public static Pangenome build(GraphSource source, int backbonePath, Consumer<String> log) throws IOException {
        return build(source, backbonePath, log, false);
    }

    /** Like {@link #build(GraphSource, int, Consumer)}; with {@code strict}, paths that never touch the backbone throw {@link Detached}. */
    public static Pangenome build(GraphSource source, int backbonePath, Consumer<String> log, boolean strict) throws IOException {
        final CircularSource src = CircularSource.of(source); // paths that run past the origin are cut back to one turn
        long t0 = System.nanoTime();
        final int P = src.pathCount();
        final int maxId = src.maxNodeId();

        NodeTable nodes = new NodeTable(maxId + 1);
        for (int id = 1; id <= maxId; id++) if (src.hasNode(id)) nodes.put(id, src.sequence(id));

        final int[] bb = src.walk(backbonePath);
        final int nb = bb.length;
        if (nb == 0) throw new IllegalArgumentException("the backbone path is empty");
        final int[] bbIdx = new int[maxId + 1];
        Arrays.fill(bbIdx, -1);
        for (int k = 0; k < nb; k++) {
            int n = bb[k] >>> 1;
            if (bbIdx[n] != -1) throw new IllegalArgumentException("the backbone path visits node " + n + " twice");
            bbIdx[n] = k;
        }
        log.accept("backbone " + src.pathName(backbonePath) + ": " + nb + " nodes");

        // ---- pass 1: detours ----
        final LongSet detours = new LongSet();
        final BitSet complex = new BitSet();
        final BitSet tailStarts = new BitSet(); // anchor + 1, so that -1 fits
        final boolean[] wraps = {false};
        final int[] detached = {0};
        final int bbFirst = bb[0] >>> 1, bbLast = bb[nb - 1] >>> 1;
        src.forEachWalk((p, w, len) -> {
            int prev = -1;
            boolean detour = false, weird = false;
            for (int i = 0; i + 1 < len && !wraps[0]; i++)
                if ((w[i] >>> 1) == bbLast && (w[i + 1] >>> 1) == bbFirst) wraps[0] = true;
            for (int i = 0; i < len; i++) {
                int h = w[i];
                int node = h >>> 1;
                int k = node <= maxId ? bbIdx[node] : -1;
                if (k > prev && bb[k] == h) {
                    if (k != prev + 1 || detour) {
                        detours.add(key(prev, k));
                        if (weird) complex.set(prev + 1);
                    }
                    prev = k;
                    detour = weird = false;
                } else {
                    detour = true;
                    if (k >= 0) weird = true;
                }
            }
            if (prev < 0 && len > 0) detached[0]++;
            if (prev < nb - 1) tailStarts.set(prev + 1);      // never reaches the backbone's end: a tail
            else if (detour) detours.add(key(prev, nb));
        });
        log.accept("pass 1: " + detours.size() + " distinct detours (" + secs(t0) + ")");
        if (strict && detached[0] > 0) throw new Detached(detached[0]);

        // ---- merge into sites ----
        long[] keys = detours.sorted();
        List<int[]> merged = new ArrayList<>();
        int[] cur = null;
        for (long kk : keys) {
            int i = (int) (kk >> 32) - 1, j = (int) kk;
            if (cur != null && i < cur[1]) cur[1] = Math.max(cur[1], j);
            else {
                cur = new int[]{i, j};
                merged.add(cur);
            }
        }
        final int nS = merged.size();
        final int[] sA = new int[nS], sB = new int[nS];
        for (int s = 0; s < nS; s++) {
            sA[s] = merged.get(s)[0];
            sB[s] = merged.get(s)[1];
        }
        // tails may not start inside an ordinary site: move them back to its first anchor
        final int[] tailOf = new int[nb + 1];   // adjusted tail anchor for a last hit k (index k + 1)
        Arrays.fill(tailOf, Integer.MIN_VALUE);
        java.util.TreeSet<Integer> tailSet = new java.util.TreeSet<>();
        for (int t1 = tailStarts.nextSetBit(0); t1 >= 0; t1 = tailStarts.nextSetBit(t1 + 1)) {
            int t = t1 - 1, adj = t;
            for (int s = 0; s < nS; s++) if (sA[s] < t && t < sB[s]) { adj = sA[s]; break; }
            tailOf[t + 1] = adj;
            tailSet.add(adj);
        }
        final int nT = tailSet.size();
        final int[] tA = new int[nT];
        { int i = 0; for (int t : tailSet) tA[i++] = t; }
        log.accept(nS + " sites, " + nT + " tail sites");

        // ---- pass 2: alleles ----
        final WalkTable[] tables = new WalkTable[nS + nT];
        for (int s = 0; s < nS + nT; s++) tables[s] = new WalkTable();
        for (int t = 0; t < nT; t++) tables[nS + t].add(Arrays.copyOfRange(bb, tA[t] + 1, nb)); // allele 0: stay
        final byte[][] codes = new byte[nS + nT][P];
        final BitSet incomplete = new BitSet(P);
        final int[][] scratch = {new int[nb + 2], new int[nb + 2]};
        src.forEachWalk((p, w, len) -> {
            int[] hitK = scratch[0], hitStep = scratch[1];
            int nh = 0;
            hitK[nh] = -1;
            hitStep[nh++] = -1;
            int prev = -1;
            for (int i = 0; i < len; i++) {
                int h = w[i];
                int node = h >>> 1;
                int k = node <= maxId ? bbIdx[node] : -1;
                if (k > prev && bb[k] == h) {
                    hitK[nh] = k;
                    hitStep[nh++] = i;
                    prev = k;
                }
            }
            int dep = prev < nb - 1 ? tailOf[prev + 1] : Integer.MIN_VALUE;
            hitK[nh] = nb;
            hitStep[nh++] = len;
            int ptr = 0;
            for (int s = 0; s < nS; s++) {
                if (dep != Integer.MIN_VALUE && sA[s] >= dep) {
                    codes[s][p] = Site.SKIPPED_BYTE;
                    continue;
                }
                while (ptr < nh && hitK[ptr] < sA[s]) ptr++;
                if (ptr >= nh || hitK[ptr] != sA[s]) {
                    codes[s][p] = Site.MISSING_BYTE;
                    incomplete.set(p);
                    continue;
                }
                int q = ptr;
                while (q < nh && hitK[q] < sB[s]) q++;
                if (q >= nh || hitK[q] != sB[s]) {
                    codes[s][p] = Site.MISSING_BYTE;
                    incomplete.set(p);
                    continue;
                }
                int from = hitStep[ptr] + 1, to = hitStep[q];
                int id = tables[s].find(w, from, to);
                if (id < 0) {
                    codes[s][p] = Site.MISSING_BYTE;
                    incomplete.set(p);
                } else codes[s][p] = (byte) id;
                ptr = q;
            }
            for (int t = 0; t < nT; t++) {
                int s = nS + t;
                if (dep == Integer.MIN_VALUE || tA[t] < dep) {
                    codes[s][p] = 0;
                    tables[s].counts[0]++;
                } else if (tA[t] > dep) {
                    codes[s][p] = Site.SKIPPED_BYTE;
                } else {
                    int q = 0;
                    while (q < nh && hitK[q] != dep) q++;
                    int id = q < nh ? tables[s].find(w, hitStep[q] + 1, len) : -1;
                    if (id < 0) {
                        codes[s][p] = Site.MISSING_BYTE;
                        incomplete.set(p);
                    } else codes[s][p] = (byte) id;
                }
            }
        });
        log.accept("pass 2: alleles tabulated (" + secs(t0) + ")");

        // ---- assemble: backbone allele first, then by frequency ----
        ArrayList<Site> sites = new ArrayList<>(nS + nT);
        int overflow = 0;
        for (int s = 0; s < nS + nT; s++) {
            WalkTable t = tables[s];
            overflow += t.overflow;
            boolean isTail = s >= nS;
            int siteA = isTail ? tA[s - nS] : sA[s], siteB = isTail ? nb : sB[s];
            int[] interior = Arrays.copyOfRange(bb, siteA + 1, siteB);
            int refRaw = t.lookup(interior, 0, interior.length);
            if (refRaw < 0) refRaw = t.add(interior);
            final int fr = refRaw;
            int n = t.size();
            Integer[] ord = new Integer[n];
            for (int i = 0; i < n; i++) ord[i] = i;
            Arrays.sort(ord, (x, y) -> x == fr ? -1 : y == fr ? 1
                    : t.counts[y] != t.counts[x] ? Integer.compare(t.counts[y], t.counts[x]) : Integer.compare(x, y));
            int[] rank = new int[n];
            List<Allele> alleles = new ArrayList<>(n);
            for (int r = 0; r < n; r++) {
                rank[ord[r]] = r;
                int[] wk = t.walks.get(ord[r]);
                alleles.add(new Allele(wk, nodes.spell(wk)));
            }
            byte[] c = codes[s];
            for (int p = 0; p < P; p++) {
                int raw = c[p] & 0xff;
                if (raw < 0xfe) c[p] = (byte) rank[raw];
            }
            Site site = new Site(siteA, siteB, alleles, c, 0, isTail);
            if (!isTail) for (int k = siteA + 1; k < siteB; k++) if (complex.get(k)) site.flags |= Site.FLAG_COMPLEX;
            sites.add(site);
            tables[s] = null;
        }
        if (overflow > 0) log.accept(overflow + " path visits fell in sites with more than "
                + (Site.MAX_ALLELES - 1) + " alleles and are marked missing");

        ArrayList<Haplotype> haps = new ArrayList<>(P);
        for (int p = 0; p < P; p++) {
            Haplotype h = new Haplotype(src.pathName(p));
            h.complete = !incomplete.get(p);
            haps.add(h);
        }
        Pangenome pg = new Pangenome(nodes, bb, src.pathName(backbonePath), sites, haps);
        for (Site s : sites) pg.recount(s);
        pg.source = src.describe();
        pg.wrapEdge = wraps[0] || src.circular();
        int totalAlleles = 0;
        for (Site s : sites) totalAlleles += s.alleleCount();
        log.accept("pangenome ready: " + nS + " sites + " + nT + " tail sites, " + totalAlleles + " alleles, " + incomplete.cardinality()
                + " incomplete haplotypes (" + secs(t0) + ")");
        return pg;
    }

    private static long key(int i, int j) {
        return ((long) (i + 1) << 32) | (j & 0xffffffffL);
    }

    private static String secs(long t0) {
        return String.format("%.1fs", (System.nanoTime() - t0) / 1e9);
    }

    /** Distinct walks seen at one site, with their counts. */
    static final class WalkTable {
        final List<int[]> walks = new ArrayList<>(4);
        int[] counts = new int[4];
        int overflow;
        private HashMap<Long, List<Integer>> byHash;

        int size() { return walks.size(); }

        int lookup(int[] w, int from, int to) {
            int len = to - from;
            if (byHash == null) {
                for (int i = 0; i < walks.size(); i++) {
                    int[] x = walks.get(i);
                    if (x.length == len && Arrays.equals(x, 0, len, w, from, to)) return i;
                }
                return -1;
            }
            List<Integer> l = byHash.get(hash(w, from, to));
            if (l != null) for (int i : l) {
                int[] x = walks.get(i);
                if (x.length == len && Arrays.equals(x, 0, len, w, from, to)) return i;
            }
            return -1;
        }

        int add(int[] w) {
            int id = walks.size();
            walks.add(w);
            if (id == counts.length) counts = Arrays.copyOf(counts, id * 2);
            if (byHash == null && walks.size() > 8) {
                byHash = new HashMap<>();
                for (int i = 0; i < walks.size(); i++) {
                    int[] x = walks.get(i);
                    byHash.computeIfAbsent(hash(x, 0, x.length), z -> new ArrayList<>(1)).add(i);
                }
            } else if (byHash != null) byHash.computeIfAbsent(hash(w, 0, w.length), z -> new ArrayList<>(1)).add(id);
            return id;
        }

        /** Allele id of the walk {@code w[from, to)}, adding it if new; -1 when the site is full. */
        int find(int[] w, int from, int to) {
            int id = lookup(w, from, to);
            if (id < 0) {
                if (walks.size() >= Site.MAX_ALLELES - 1) {
                    overflow++;
                    return -1;
                }
                id = add(Arrays.copyOfRange(w, from, to));
            }
            counts[id]++;
            return id;
        }

        private static long hash(int[] a, int from, int to) {
            long h = 0xcbf29ce484222325L ^ (to - from);
            for (int i = from; i < to; i++) {
                h ^= a[i];
                h *= 0x100000001b3L;
                h ^= h >>> 29;
            }
            return h;
        }
    }

    /** Open-addressing set of longs. */
    static final class LongSet {
        private long[] table = new long[1 << 10];
        private boolean[] used = new boolean[1 << 10];
        private int size;

        int size() { return size; }

        void add(long k) {
            if (size * 2 >= table.length) grow();
            int m = table.length - 1;
            int i = (int) (mix(k) & m);
            while (used[i]) {
                if (table[i] == k) return;
                i = (i + 1) & m;
            }
            used[i] = true;
            table[i] = k;
            size++;
        }

        private void grow() {
            long[] ot = table;
            boolean[] ou = used;
            table = new long[ot.length * 2];
            used = new boolean[ot.length * 2];
            size = 0;
            for (int i = 0; i < ot.length; i++) if (ou[i]) add(ot[i]);
        }

        long[] sorted() {
            long[] out = new long[size];
            int n = 0;
            for (int i = 0; i < table.length; i++) if (used[i]) out[n++] = table[i];
            Arrays.sort(out);
            return out;
        }

        private static long mix(long x) {
            x ^= x >>> 33;
            x *= 0xff51afd7ed558ccdL;
            x ^= x >>> 33;
            return x;
        }
    }
}

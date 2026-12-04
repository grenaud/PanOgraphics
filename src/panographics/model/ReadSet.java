package panographics.model;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.HashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;

/**
 * Aligned reads placed on a {@link Pangenome}: each read gets a stretch of the backbone, the allele it takes at every
 * site it fully spans, and its own differences from the graph (bases no genome has: sequencing errors, damage or
 * new mutations). From those come the coverage, the read support of every allele, a pileup layout, and how well each
 * haplotype explains the reads.
 *
 * <p>Positions are backbone positions. On a circular genome a read that runs across the origin ends past
 * {@link Pangenome#length()}; it is drawn at both ends of the strip.
 */
public final class ReadSet {
    /** Allele code of a read that takes a way through a site that no genome takes. */
    public static final int NOVEL = 255;
    public static final byte F_REVERSE = 1, F_WRAPS = 2;
    /** Codes of a read's own differences (besides the bases A C G T N of a substitution). */
    public static final byte D_INS = 'I', D_DEL = 'D', D_CLIP_LEFT = '<', D_CLIP_RIGHT = '>';

    public final Pangenome pg;
    public final String source;
    final int n;
    final int[] start, end, readLen;
    final byte[] flags;
    final byte[] mapq;
    final float[] ident;
    final String[] names;
    /** Calls per read: {@code callSite} is {@code 2 * site + (second copy ? 1 : 0)} (the copy past the origin). */
    final int[] callOff, callSite;
    final byte[] callAllele;
    final int[] diffOff, diffPos, diffLen;
    final byte[] diffCode;
    final int[] row;
    final int rows, maxSpan;
    /** Reads covering each backbone position, and those of them that show another base there (A C G T, indel). */
    final int[] depth;
    final int[][] alt;
    final int maxDepth;
    /** Reads per allele at each site (the last slot counts {@link #NOVEL} ways). */
    final int[][] support;
    final int[] siteReads;
    public final int unmapped, elsewhere, unplaced;
    final int[] elsewhereNodes;

    private ReadSet(Builder b, int[] order) {
        pg = b.pg;
        source = b.source;
        n = order.length;
        start = new int[n];
        end = new int[n];
        readLen = new int[n];
        flags = new byte[n];
        mapq = new byte[n];
        ident = new float[n];
        names = new String[n];
        callOff = new int[n + 1];
        diffOff = new int[n + 1];
        int nc = 0, ndf = 0;
        for (int i = 0; i < n; i++) {
            int o = order[i];
            nc += b.callOff.get(o + 1) - b.callOff.get(o);
            ndf += b.diffOff.get(o + 1) - b.diffOff.get(o);
        }
        callSite = new int[nc];
        callAllele = new byte[nc];
        diffPos = new int[ndf];
        diffLen = new int[ndf];
        diffCode = new byte[ndf];
        int cc = 0, dd = 0, span = 0;
        for (int i = 0; i < n; i++) {
            int o = order[i];
            start[i] = b.start.get(o);
            end[i] = b.end.get(o);
            readLen[i] = b.readLen.get(o);
            flags[i] = b.flags.get(o);
            mapq[i] = b.mapq.get(o);
            ident[i] = b.ident.get(o);
            names[i] = b.names.get(o);
            span = Math.max(span, end[i] - start[i]);
            callOff[i] = cc;
            for (int j = b.callOff.get(o); j < b.callOff.get(o + 1); j++, cc++) {
                callSite[cc] = b.callSite.get(j);
                callAllele[cc] = b.callAllele.get(j);
            }
            diffOff[i] = dd;
            for (int j = b.diffOff.get(o); j < b.diffOff.get(o + 1); j++, dd++) {
                diffPos[dd] = b.diffPos.get(j);
                diffLen[dd] = b.diffLen.get(j);
                diffCode[dd] = b.diffCode.get(j);
            }
        }
        callOff[n] = cc;
        diffOff[n] = dd;
        maxSpan = span;
        // pileup rows
        row = new int[n];
        rows = pack();
        // coverage and allele support
        int L = (int) pg.length();
        depth = new int[L];
        alt = b.alt;
        int[] diff = new int[L + 1];
        for (int i = 0; i < n; i++) {
            int s = start[i], e = end[i];
            if (e - s >= L) { diff[0]++; diff[L]--; continue; }
            int s0 = Math.floorMod(s, L), e0 = s0 + (e - s);
            if (e0 <= L) { diff[s0]++; diff[e0]--; }
            else { diff[s0]++; diff[L]--; diff[0]++; diff[e0 - L]--; }
        }
        int run = 0, md = 0;
        for (int x = 0; x < L; x++) {
            run += diff[x];
            depth[x] = run;
            md = Math.max(md, run);
        }
        maxDepth = md;
        support = new int[pg.siteCount()][];
        siteReads = new int[pg.siteCount()];
        for (int s = 0; s < pg.siteCount(); s++) support[s] = new int[pg.site(s).alleleCount() + 1];
        for (int k = 0; k < nc; k++) {
            int s = callSite[k] >>> 1, a = callAllele[k] & 0xff;
            support[s][a == NOVEL ? support[s].length - 1 : a]++;
            siteReads[s]++;
        }
        unmapped = b.unmapped;
        elsewhere = b.elsewhere;
        unplaced = b.unplaced;
        elsewhereNodes = b.elseNodes.toArray();
    }

    /** First-fit rows, leftmost read first; reads that cross the origin keep their row free at the start too. */
    private int pack() {
        final int gap = 3;
        int L = (int) pg.length();
        java.util.PriorityQueue<long[]> busy = new java.util.PriorityQueue<>((a, b) -> Long.compare(a[0], b[0]));
        java.util.TreeSet<Integer> free = new java.util.TreeSet<>();
        int rowsUsed = 0;
        // rows reserved for reads that cross the origin: they are busy at the start until the read's wrapped end
        List<Integer> wraps = new ArrayList<>();
        for (int i = 0; i < n; i++) if (end[i] > L) wraps.add(i);
        int[] limit = new int[Math.max(16, wraps.size() + 16)];
        Arrays.fill(limit, Integer.MAX_VALUE);
        Map<Integer, Integer> wrapRow = new HashMap<>();
        for (int i : wraps) {
            int r = rowsUsed++;
            wrapRow.put(i, r);
            limit[r] = start[i];
            busy.add(new long[]{end[i] - L + gap, r});
        }
        for (int i = 0; i < n; i++) {
            while (!busy.isEmpty() && busy.peek()[0] <= start[i]) free.add((int) busy.poll()[1]);
            Integer wr = wrapRow.get(i);
            int r;
            if (wr != null) {
                r = wr;
                free.remove(r);
                busy.removeIf(x -> x[1] == wr);
            } else {
                r = -1;
                for (int cand : free) {
                    if (cand < limit.length && limit[cand] < end[i] + gap) continue;
                    r = cand;
                    break;
                }
                if (r < 0) r = rowsUsed++;
                else free.remove(r);
            }
            if (r >= limit.length) {
                int old = limit.length;
                limit = Arrays.copyOf(limit, Math.max(r + 1, old * 2));
                Arrays.fill(limit, old, limit.length, Integer.MAX_VALUE);
            }
            row[i] = r;
            busy.add(new long[]{end[i] + gap, r});
        }
        return rowsUsed;
    }

    // ------------------------------------------------------------------ access

    public int size() { return n; }

    public int start(int i) { return start[i]; }

    public int end(int i) { return end[i]; }

    public int row(int i) { return row[i]; }

    public int rows() { return rows; }

    public boolean reverse(int i) { return (flags[i] & F_REVERSE) != 0; }

    public boolean wraps(int i) { return (flags[i] & F_WRAPS) != 0; }

    /** Mapping quality, or -1 if the aligner did not say. */
    public int mapq(int i) { int q = mapq[i] & 0xff; return q == 255 ? -1 : q; }

    public float identity(int i) { return ident[i]; }

    public String name(int i) { return names[i]; }

    public int readLength(int i) { return readLen[i]; }

    public int callCount(int i) { return callOff[i + 1] - callOff[i]; }

    public int callSite(int i, int k) { return callSite[callOff[i] + k] >>> 1; }

    /** True if call {@code k} of read {@code i} is at the copy of the site past the origin. */
    public boolean callSecondCopy(int i, int k) { return (callSite[callOff[i] + k] & 1) != 0; }

    public int callAllele(int i, int k) { return callAllele[callOff[i] + k] & 0xff; }

    public int diffCount(int i) { return diffOff[i + 1] - diffOff[i]; }

    public int diffPos(int i, int k) { return diffPos[diffOff[i] + k]; }

    public int diffLen(int i, int k) { return diffLen[diffOff[i] + k]; }

    public byte diffCode(int i, int k) { return diffCode[diffOff[i] + k]; }

    public int depth(int pos) { return pos < 0 || pos >= depth.length ? 0 : depth[pos]; }

    /** Reads at {@code pos} showing base {@code b} (0..3 for A C G T) where the backbone has another, or an indel ({@code b = 4}). */
    public int alt(int b, int pos) { return pos < 0 || pos >= depth.length ? 0 : alt[b][pos]; }

    public int maxDepth() { return maxDepth; }

    public int maxSpan() { return maxSpan; }

    /** Reads taking allele {@code a} at site {@code s} ({@code NOVEL} for ways no genome takes). */
    public int support(int s, int a) {
        int[] sp = support[s];
        return a == NOVEL ? sp[sp.length - 1] : a >= 0 && a < sp.length - 1 ? sp[a] : 0;
    }

    /** Reads spanning site {@code s}. */
    public int siteReads(int s) { return siteReads[s]; }

    /** Node ids (one per read) of the reads that lie in other parts of the graph than this one. */
    public int[] elsewhereNodes() { return elsewhereNodes; }

    /** Index of the first read that may overlap {@code pos} (reads are sorted by start). */
    public int firstFrom(long pos) {
        long from = pos - maxSpan;
        int lo = 0, hi = n;
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (start[mid] < from) lo = mid + 1;
            else hi = mid;
        }
        return lo;
    }

    // ------------------------------------------------------------------ haplotypes and reads

    /**
     * How well haplotype {@code hap} explains the reads: read-site pairs that agree with it, that do not, and that fall
     * where the haplotype's allele is unknown.
     */
    public record Fit(int hap, long agree, long conflict, long unknown) {
        public double rate() { return agree + conflict == 0 ? 0 : conflict / (double) (agree + conflict); }

        /** What the ranking sorts on: disagreements, with an unknown allele counted as half of one. */
        public double penalty() { return conflict + unknown / 2.0; }
    }

    private List<Fit> fits;

    /** All haplotypes, best explaining first (fewest disagreeing read-sites, then most agreeing). Computed once. */
    public synchronized List<Fit> fits() {
        if (fits == null) fits = java.util.Collections.unmodifiableList(computeFits());
        return fits;
    }

    private List<Fit> computeFits() {
        int H = pg.hapCount();
        List<Fit> out = new ArrayList<>(H);
        int S = pg.normalSites();
        int[] used = new int[S];
        int nu = 0;
        for (int s = 0; s < S; s++) if (siteReads[s] > 0) used[nu++] = s;
        for (int h = 0; h < H; h++) {
            long ag = 0, co = 0, un = 0;
            for (int j = 0; j < nu; j++) {
                int s = used[j];
                int c = pg.site(s).code(h);
                if (c < 0) { un += siteReads[s]; continue; }
                int sup = support[s][c];
                ag += sup;
                co += siteReads[s] - sup;
            }
            out.add(new Fit(h, ag, co, un));
        }
        // a haplotype whose allele is unknown at many sites must not win just by having less to disagree with
        out.sort((a, b) -> a.penalty() != b.penalty() ? Double.compare(a.penalty(), b.penalty()) : Long.compare(b.agree, a.agree));
        return out;
    }

    /** Haplotypes that agree with read {@code i} at every site it spans (missing data counts as agreeing). */
    public BitSet compatible(int i) {
        int H = pg.hapCount();
        BitSet ok = new BitSet(H);
        ok.set(0, H);
        for (int k = callOff[i]; k < callOff[i + 1]; k++) {
            int s = callSite[k] >>> 1, a = callAllele[k] & 0xff;
            Site site = pg.site(s);
            for (int h = ok.nextSetBit(0); h >= 0; h = ok.nextSetBit(h + 1)) {
                int c = site.code(h);
                if (c >= 0 && c != a) ok.clear(h);
            }
        }
        return ok;
    }

    /** Sites where the reads are split: at least {@code minReads} reads and the second allele has at least {@code minFrac}. */
    public List<int[]> mixedSites(int minReads, double minFrac) {
        List<int[]> out = new ArrayList<>();
        for (int s = 0; s < pg.normalSites(); s++) {
            if (siteReads[s] < minReads) continue;
            int[] sp = support[s];
            int best = -1, second = -1;
            for (int a = 0; a < sp.length; a++) {
                if (best < 0 || sp[a] > sp[best]) { second = best; best = a; }
                else if (second < 0 || sp[a] > sp[second]) second = a;
            }
            if (second >= 0 && sp[second] >= Math.max(2, minFrac * siteReads[s])) out.add(new int[]{s, best, second});
        }
        return out;
    }

    /** Short description of what was loaded. */
    public String describe() {
        StringBuilder sb = new StringBuilder(String.format(Locale.ROOT, "%,d reads placed", n));
        if (elsewhere > 0) sb.append(String.format(Locale.ROOT, ", %,d on other pieces", elsewhere));
        if (unmapped > 0) sb.append(String.format(Locale.ROOT, ", %,d unmapped", unmapped));
        if (unplaced > 0) sb.append(String.format(Locale.ROOT, ", %,d could not be placed", unplaced));
        return sb.toString();
    }

    // ------------------------------------------------------------------ building

    /** Places reads one by one; {@link #finish()} sorts and lays them out. */
    public static final class Builder {
        final Pangenome pg;
        final String source;
        final int nbb, L, normal;
        final boolean circular;
        final IntIntMap bbIdx;
        /** Node id to {@code site << 8 | allele} for nodes of alleles off the backbone. */
        final IntIntMap nodeSite;
        final int[] siteA, siteB;
        final Map<String, Integer> hapByName = new HashMap<>();
        // linear references: the genome walk and its sequence, cached by haplotype
        private int linHap = -1;
        private int[] linWalk;
        private long[] linOff;
        private byte[] linSeq;

        final IntList start = new IntList(), end = new IntList(), readLen = new IntList();
        final ByteList flags = new ByteList(), mapq = new ByteList();
        final FloatList ident = new FloatList();
        final List<String> names = new ArrayList<>();
        final IntList callOff = new IntList(), callSite = new IntList();
        final ByteList callAllele = new ByteList();
        final IntList diffOff = new IntList(), diffPos = new IntList(), diffLen = new IntList();
        final ByteList diffCode = new ByteList();
        final int[][] alt;
        final IntList elseNodes = new IntList();
        int unmapped, elsewhere, unplaced;
        /** Names of linear references that are not genomes of the graph, with how many reads used them. */
        public final Map<String, Integer> unknownRefs = new HashMap<>();

        public Builder(Pangenome pg, String source) {
            this.pg = pg;
            this.source = source;
            nbb = pg.backboneNodes();
            L = (int) pg.length();
            normal = pg.normalSites();
            circular = pg.hasWrapEdge();
            bbIdx = new IntIntMap(nbb);
            for (int k = 0; k < nbb; k++) bbIdx.putIfAbsent(pg.backboneHandle(k) >>> 1, k);
            nodeSite = new IntIntMap(1024);
            for (int s = 0; s < pg.siteCount(); s++) {
                Site site = pg.site(s);
                for (int a = 0; a < site.alleleCount(); a++) for (int h : site.allele(a).walk) {
                    if (bbIdx.get(h >>> 1) < 0) nodeSite.putIfAbsent(h >>> 1, s << 8 | a);
                }
            }
            siteA = new int[normal];
            siteB = new int[normal];
            for (int s = 0; s < normal; s++) {
                siteA[s] = pg.site(s).a();
                siteB[s] = pg.site(s).b();
            }
            for (int h = pg.hapCount() - 1; h >= 0; h--) hapByName.put(pg.hap(h).name(), h);
            alt = new int[5][L];
            callOff.add(0);
            diffOff.add(0);
        }

        /** Length of a node, or -1 if this graph (or piece) does not have it. */
        public int nodeLength(int id) { return pg.nodes.has(id) ? pg.nodes.length(id) : -1; }

        public void add(ReadAln r) {
            if (r.unmapped) { unmapped++; return; }
            if (r.path == null && !toGraph(r)) return;
            place(r);
        }

        // ---------------------------------------------------------- linear alignments

        private int resolve(String ref) {
            Integer h = hapByName.get(ref);
            if (h != null) return h;
            String low = ref.toLowerCase(Locale.ROOT);
            boolean humanMt = low.equals("chrm") || low.equals("mt") || low.equals("m") || low.startsWith("nc_012920") || low.equals("rcrs")
                    || low.startsWith("gi|251831106");
            if (humanMt) {
                for (String alias : new String[]{"rCRS", "NC_012920.1", "NC_012920", "H2a2a1", "H2a2a1a"}) {
                    h = hapByName.get(alias);
                    if (h != null) return h;
                }
            }
            for (Map.Entry<String, Integer> e : hapByName.entrySet()) if (e.getKey().equalsIgnoreCase(ref)) return e.getValue();
            return -1;
        }

        /** Turns a read aligned to one genome into a walk through the graph. */
        private boolean toGraph(ReadAln r) {
            int h = resolve(r.ref);
            if (h < 0) {
                unknownRefs.merge(r.ref, 1, Integer::sum);
                unplaced++;
                return false;
            }
            if (h != linHap) {
                linHap = h;
                linWalk = pg.walk(h);
                linOff = new long[linWalk.length + 1];
                for (int i = 0; i < linWalk.length; i++) linOff[i + 1] = linOff[i] + pg.nodes.length(linWalk[i] >>> 1);
                linSeq = pg.nodes.spell(linWalk).getBytes(java.nio.charset.StandardCharsets.US_ASCII);
            }
            int G = linSeq.length;
            if (G == 0) { unplaced++; return false; }
            long pos = r.refPos;
            if (pos >= G) {
                if (!circular) { unplaced++; return false; }
                pos %= G;
            }
            int shift = (int) (pos - r.refPos);
            long refEnd;
            if (r.cigar != null) {
                r.clearDiffs();
                long rp = pos;
                int qp = 0;
                boolean aligned = false;
                for (int c : r.cigar) {
                    int op = c & 15, len = c >>> 4;
                    switch (op) {
                        case 0: case 7: case 8: // M = X
                            for (int i = 0; i < len; i++) {
                                if (r.seq != null && qp + i < r.seq.length) {
                                    byte q = up(r.seq[qp + i]), g = up(linSeq[(int) ((rp + i) % G)]);
                                    if (q != g && q != 'N' && g != 'N') r.diff(ReadAln.SUB, (int) (rp + i), 1, q);
                                }
                            }
                            rp += len;
                            qp += len;
                            aligned = true;
                            break;
                        case 1: r.diff(ReadAln.INS, (int) rp, len, (byte) 0); qp += len; break;
                        case 2: case 3: r.diff(ReadAln.DEL, (int) rp, len, (byte) 0); rp += len; aligned = true; break;
                        case 4: r.diff(ReadAln.CLIP, (int) rp, len, (byte) 0); qp += len; break;
                        default: break; // H, P
                    }
                }
                if (!aligned) { unplaced++; return false; }
                refEnd = rp;
            } else {
                refEnd = r.pathEnd + shift;
                for (int i = 0; i < r.nd; i++) r.dPos[i] += shift;
            }
            if (refEnd - pos > G || !circular && refEnd > G) { unplaced++; return false; }
            // the walk steps covering [pos, refEnd), going round once more if the genome is circular
            int W = linWalk.length;
            int i0 = Math.max(0, upper(linOff, pos) - 1);
            long base = linOff[i0];
            List<Integer> steps = new ArrayList<>();
            for (int i = i0; i < i0 + 2 * W; i++) {
                if (i >= W && !circular) break;
                int k = i % W;
                steps.add(linWalk[k]);
                if ((long) (i / W) * G + linOff[k + 1] >= refEnd) break;
            }
            r.path = steps.stream().mapToInt(Integer::intValue).toArray();
            r.pathStart = (int) (pos - base);
            r.pathEnd = (int) (refEnd - base);
            for (int i = 0; i < r.nd; i++) r.dPos[i] -= (int) base;
            return true;
        }

        private static byte up(byte b) { return b >= 'a' && b <= 'z' ? (byte) (b - 32) : b; }

        /** Index of the first element greater than {@code v}. */
        private static int upper(long[] a, long v) {
            int lo = 0, hi = a.length;
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                if (a[mid] <= v) lo = mid + 1;
                else hi = mid;
            }
            return lo;
        }

        // ---------------------------------------------------------- graph alignments

        private long posU(int ku) { return ku < nbb ? pg.backboneOffset(ku) : L + pg.backboneOffset(ku - nbb); }

        private void place(ReadAln r) {
            int m = r.path.length;
            for (int i = 0; i < m; i++) {
                int id = r.path[i] >>> 1;
                if (!pg.nodes.has(id)) {
                    elsewhere++;
                    elseNodes.add(id);
                    return;
                }
            }
            // orientation: read along the backbone
            int fwd = 0, rev = 0;
            for (int i = 0; i < m; i++) {
                int h = r.path[i], k = bbIdx.get(h >>> 1);
                if (k >= 0) { if ((h & 1) == (pg.backboneHandle(k) & 1)) fwd++; else rev++; }
                else {
                    int ns = nodeSite.get(h >>> 1);
                    if (ns >= 0) {
                        int o = orientationIn(pg.site(ns >>> 8).allele(ns & 0xff).walk, h);
                        if (o > 0) fwd++;
                        else if (o < 0) rev++;
                    }
                }
            }
            int[] len = new int[m];
            long total = 0;
            for (int i = 0; i < m; i++) total += len[i] = pg.nodes.length(r.path[i] >>> 1);
            if (rev > fwd) {
                r.flip((int) total);
                for (int i = 0; i < m; i++) len[i] = pg.nodes.length(r.path[i] >>> 1);
            }
            long[] off = new long[m + 1];
            for (int i = 0; i < m; i++) off[i + 1] = off[i] + len[i];
            // backbone steps, unwrapped across the origin
            int[] ku = new int[m];
            Arrays.fill(ku, -1);
            int prev = -1, wrapAdd = 0, nb = 0;
            for (int i = 0; i < m; i++) {
                int h = r.path[i], k = bbIdx.get(h >>> 1);
                if (k < 0 || (h & 1) != (pg.backboneHandle(k) & 1)) continue;
                if (prev >= 0 && circular && k + wrapAdd < prev - nbb / 2) wrapAdd += nbb;
                ku[i] = k + wrapAdd;
                prev = ku[i];
                nb++;
            }
            int[] prevBB = new int[m], nextBB = new int[m];
            for (int i = 0, last = -1; i < m; i++) { prevBB[i] = last; if (ku[i] >= 0) last = i; }
            for (int i = m - 1, next = -1; i >= 0; i--) { nextBB[i] = next; if (ku[i] >= 0) next = i; }
            // an anchor for reads that never touch the backbone
            long anchorPos = Long.MIN_VALUE;
            int anchorStep = -1;
            if (nb == 0) {
                for (int i = 0; i < m && anchorStep < 0; i++) {
                    int ns = nodeSite.get(r.path[i] >>> 1);
                    if (ns < 0) continue;
                    int s = ns >>> 8;
                    int[] w = pg.site(s).allele(ns & 0xff).walk;
                    long o = 0;
                    for (int x : w) { if (x >>> 1 == r.path[i] >>> 1) break; o += pg.nodes.length(x >>> 1); }
                    anchorPos = pg.siteStart(s) + o;
                    anchorStep = i;
                }
                if (anchorStep < 0) { unplaced++; return; }
            }
            final long aPos = anchorPos;
            final int aStep = anchorStep;
            java.util.function.LongUnaryOperator map = q -> {
                if (aStep >= 0) return aPos + (q - off[aStep]);
                int i = upper(off, q) - 1;
                i = Math.max(0, Math.min(m - 1, i));
                if (ku[i] >= 0) return posU(ku[i]) + (q - off[i]);
                int j0 = prevBB[i], j1 = nextBB[i];
                if (j0 >= 0) {
                    long b0 = posU(ku[j0]) + len[j0];
                    long v = b0 + (q - off[j0 + 1]);
                    if (j1 >= 0) v = Math.min(v, Math.max(b0, posU(ku[j1]) - 1));
                    return v;
                }
                return posU(ku[j1]) - (off[j1] - q);
            };
            long s0 = map.applyAsLong(r.pathStart), e0 = map.applyAsLong(Math.max(r.pathStart, r.pathEnd - 1)) + 1;
            if (e0 <= s0) e0 = s0 + 1;
            long shiftBack = 0;
            if (s0 < 0 && circular) { s0 += L; e0 += L; shiftBack = -L; }
            if (s0 >= L && circular) { shiftBack = L; s0 -= L; e0 -= L; }
            if (s0 < 0) s0 = 0;
            final long sb = shiftBack;
            // calls at the sites the read spans
            int idx = names.size();
            int cStart = callSite.size();
            List<int[]> altBases = new ArrayList<>(); // {pos, code}
            if (nb > 0) {
                int kmin = Integer.MAX_VALUE, kmax = -1;
                for (int i = 0; i < m; i++) if (ku[i] >= 0) { kmin = Math.min(kmin, ku[i]); kmax = Math.max(kmax, ku[i]); }
                for (int copy = 0; copy <= (circular ? 1 : 0); copy++) {
                    int c = copy * nbb;
                    int lo = lowerA(kmin - c);
                    for (int s = lo; s < normal && siteA[s] + c <= kmax; s++) {
                        if (siteA[s] < 0 || siteB[s] >= nbb) continue;
                        int ia = stepOf(ku, siteA[s] + c), ib = stepOf(ku, siteB[s] + c);
                        if (ia < 0 || ib < 0 || ib <= ia) continue;
                        Site site = pg.site(s);
                        int a = match(site, r.path, ia + 1, ib);
                        int sitePos = (int) (pg.siteStart(s) + c / nbb * (long) L - sb);
                        callSite.add(2 * s + (sitePos >= L ? 1 : 0));
                        callAllele.add((byte) a);
                        // bases that differ from the backbone, for the coverage colors
                        String ref = site.refAllele().seq;
                        String got = a == NOVEL ? pg.nodes.spell(Arrays.copyOfRange(r.path, ia + 1, ib)) : site.allele(a).seq;
                        if (a != site.ref() && !got.equals(ref)) {
                            if (got.length() == ref.length()) {
                                for (int x = 0; x < ref.length(); x++) if (got.charAt(x) != ref.charAt(x)) altBases.add(new int[]{sitePos + x, baseCode(got.charAt(x))});
                            } else altBases.add(new int[]{sitePos, 4});
                        }
                    }
                }
            }
            // the read's own differences
            int dStart = diffPos.size();
            for (int i = 0; i < r.nd; i++) {
                byte kind = r.dKind[i];
                int q = r.dPos[i];
                long p;
                switch (kind) {
                    case ReadAln.SUB: {
                        final int sp = (int) (map.applyAsLong(q) - sb);
                        byte bse = up(r.dBase[i]);
                        addDiff(sp, 1, bse);
                        int bb = Math.floorMod(sp, L);
                        char backbone = Character.toUpperCase(pg.backboneSeq(bb, bb + 1).charAt(0));
                        altBases.removeIf(x -> x[0] == sp);
                        if (bse != backbone && bse != 'N') altBases.add(new int[]{sp, baseCode((char) bse)});
                        break;
                    }
                    case ReadAln.INS:
                        p = (q >= r.pathEnd ? map.applyAsLong(q - 1) + 1 : map.applyAsLong(q)) - sb;
                        addDiff((int) p, r.dLen[i], D_INS);
                        altBases.add(new int[]{(int) p, 4});
                        break;
                    case ReadAln.DEL: {
                        p = map.applyAsLong(q) - sb;
                        long pe = map.applyAsLong(q + r.dLen[i] - 1) + 1 - sb;
                        addDiff((int) p, (int) Math.max(1, pe - p), D_DEL);
                        altBases.add(new int[]{(int) p, 4});
                        break;
                    }
                    default: { // CLIP
                        boolean left = q <= r.pathStart;
                        p = left ? s0 : e0;
                        addDiff((int) p, r.dLen[i], left ? D_CLIP_LEFT : D_CLIP_RIGHT);
                    }
                }
            }
            for (int[] x : altBases) {
                if (x[1] < 0) continue; // an N says nothing
                int bpos = Math.floorMod(x[0], L);
                alt[x[1]][bpos]++;
            }
            int nSub = 0, nIndel = 0, aligned = Math.max(1, r.pathEnd - r.pathStart);
            for (int i = 0; i < r.nd; i++) {
                if (r.dKind[i] == ReadAln.SUB) nSub++;
                else if (r.dKind[i] != ReadAln.CLIP) nIndel += r.dLen[i];
            }
            float id = Float.isNaN(r.identity) ? Math.max(0f, 1f - (nSub + nIndel) / (float) aligned) : r.identity;
            start.add((int) s0);
            end.add((int) e0);
            readLen.add(r.readLength);
            flags.add((byte) ((r.reverse ? F_REVERSE : 0) | (e0 > L ? F_WRAPS : 0)));
            mapq.add((byte) (r.mapq < 0 ? 255 : Math.min(254, r.mapq)));
            ident.add(id);
            names.add(r.name);
            callOff.add(callSite.size());
            diffOff.add(diffPos.size());
            assert idx + 1 == names.size() && cStart <= callSite.size() && dStart <= diffPos.size();
        }

        private void addDiff(int pos, int len, byte code) {
            diffPos.add(pos);
            diffLen.add(len);
            diffCode.add(code);
        }

        private static int baseCode(char c) {
            switch (Character.toUpperCase(c)) {
                case 'A': return 0;
                case 'C': return 1;
                case 'G': return 2;
                case 'T': return 3;
                case 'N': return -1;
                default: return 4;
            }
        }

        /** +1 if {@code h} appears in {@code walk} as it is, -1 if flipped, 0 if not at all. */
        private static int orientationIn(int[] walk, int h) {
            for (int x : walk) {
                if (x == h) return 1;
                if (x == (h ^ 1)) return -1;
            }
            return 0;
        }

        private int lowerA(int k) {
            int lo = 0, hi = normal;
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                if (siteA[mid] < k) lo = mid + 1;
                else hi = mid;
            }
            return lo;
        }

        private static int stepOf(int[] ku, int k) {
            for (int i = 0; i < ku.length; i++) if (ku[i] == k) return i;
            return -1;
        }

        /** The allele whose walk is {@code path[from..to)}, or {@link #NOVEL}. */
        private static int match(Site site, int[] path, int from, int to) {
            int n = to - from;
            for (int a = 0; a < site.alleleCount(); a++) {
                int[] w = site.allele(a).walk;
                if (w.length != n) continue;
                boolean eq = true;
                for (int i = 0; i < n && eq; i++) eq = w[i] == path[from + i];
                if (eq) return a;
            }
            return NOVEL;
        }

        public ReadSet finish() {
            int cnt = names.size();
            Integer[] order = new Integer[cnt];
            for (int i = 0; i < cnt; i++) order[i] = i;
            Arrays.sort(order, (a, b) -> Integer.compare(start.get(a), start.get(b)));
            int[] o = new int[cnt];
            for (int i = 0; i < cnt; i++) o[i] = order[i];
            return new ReadSet(this, o);
        }
    }

    // ------------------------------------------------------------------ growable arrays

    static final class IntList {
        int[] a = new int[64];
        int n;

        void add(int v) {
            if (n == a.length) a = Arrays.copyOf(a, n * 2);
            a[n++] = v;
        }

        int get(int i) { return a[i]; }

        int size() { return n; }

        int[] toArray() { return Arrays.copyOf(a, n); }
    }

    static final class ByteList {
        byte[] a = new byte[64];
        int n;

        void add(byte v) {
            if (n == a.length) a = Arrays.copyOf(a, n * 2);
            a[n++] = v;
        }

        byte get(int i) { return a[i]; }

        int size() { return n; }
    }

    static final class FloatList {
        float[] a = new float[64];
        int n;

        void add(float v) {
            if (n == a.length) a = Arrays.copyOf(a, n * 2);
            a[n++] = v;
        }

        float get(int i) { return a[i]; }
    }
}

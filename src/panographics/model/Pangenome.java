package panographics.model;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * A pangenome of mostly collinear genomes (such as a panmitogenome): a <b>backbone</b> walk, a sorted list
 * of {@link Site}s where haplotypes leave it, and per-site allele choices for every {@link Haplotype}.
 *
 * <p>A haplotype's walk is the backbone with each site's interior replaced by the haplotype's allele there.
 * Backbone positions are 0-based offsets along the backbone sequence.
 */
public final class Pangenome {
    public final NodeTable nodes;
    final int[] bb;
    /** Offset of each backbone node, plus the total length at index {@code bb.length}. */
    final long[] bbOff;
    final String backboneName;
    /** Ordinary sites sorted by anchor (indexes {@code 0..normal-1}), then tail sites sorted by anchor. */
    final ArrayList<Site> sites;
    int normal;
    final ArrayList<Haplotype> haps;
    private static final java.util.concurrent.atomic.AtomicInteger VERSIONS = new java.util.concurrent.atomic.AtomicInteger();
    /** Changes whenever the model or its numbering or tree changes, and is unique across pangenomes, so views can key caches on it. */
    int version = VERSIONS.incrementAndGet();
    /** Phylogeny of the haplotypes, or null. */
    Tree tree;
    /** Display numbering (for example rCRS), or null to number along the backbone. */
    CoordMap coords;
    String source = "";
    /** True when some path steps from the backbone's last node straight back to its first (a circular genome). */
    boolean wrapEdge;

    public boolean hasWrapEdge() { return wrapEdge; }

    Pangenome(NodeTable nodes, int[] bb, String backboneName, ArrayList<Site> sites, ArrayList<Haplotype> haps) {
        this.nodes = nodes;
        this.bb = bb;
        this.backboneName = backboneName;
        this.sites = sites;
        this.haps = haps;
        int n = 0;
        while (n < sites.size() && !sites.get(n).tail) n++;
        this.normal = n;
        bbOff = new long[bb.length + 1];
        for (int k = 0; k < bb.length; k++) bbOff[k + 1] = bbOff[k] + nodes.length(bb[k] >>> 1);
    }

    // ------------------------------------------------------------------ basics

    public int version() { return version; }

    void touch() { version = VERSIONS.incrementAndGet(); }

    public String backboneName() { return backboneName; }

    public String source() { return source; }

    public void setSource(String s) { source = s; }

    public int backboneNodes() { return bb.length; }

    public int backboneHandle(int k) { return bb[k]; }

    public long backboneOffset(int k) { return bbOff[k]; }

    public long length() { return bbOff[bb.length]; }

    public int siteCount() { return sites.size(); }

    /** Number of ordinary (non-tail) sites; they come first in the site list. */
    public int normalSites() { return normal; }

    public Site site(int i) { return sites.get(i); }

    public List<Site> sites() { return java.util.Collections.unmodifiableList(sites); }

    public int hapCount() { return haps.size(); }

    public Haplotype hap(int h) { return haps.get(h); }

    public List<Haplotype> haps() { return java.util.Collections.unmodifiableList(haps); }

    private java.util.HashMap<String, Integer> nameIdx;
    private int nameIdxVersion = -1, nameIdxSize = -1;

    /** Index of the (first) haplotype with this name, or -1. */
    public int hapIndex(String name) {
        if (nameIdx == null || nameIdxVersion != version || nameIdxSize != haps.size()) {
            nameIdx = new java.util.HashMap<>(haps.size() * 2);
            for (int h = haps.size() - 1; h >= 0; h--) nameIdx.put(haps.get(h).name, h);
            nameIdxVersion = version;
            nameIdxSize = haps.size();
        }
        Integer i = nameIdx.get(name);
        if (i != null && i < haps.size() && haps.get(i).name.equals(name)) return i;
        for (int h = 0; h < haps.size(); h++) if (haps.get(h).name.equals(name)) return h; // index went stale mid-edit
        return -1;
    }

    public Tree tree() { return tree; }

    public void setTree(Tree t) { tree = t; touch(); }

    public CoordMap coords() { return coords; }

    public void setCoords(CoordMap c) { coords = c; touch(); }

    // ------------------------------------------------------------------ geometry

    /** First backbone position inside site {@code s}. */
    public long siteStart(int s) { return bbOff[sites.get(s).a + 1]; }

    /** Backbone position just after site {@code s}. */
    public long siteEnd(int s) { return bbOff[sites.get(s).b]; }

    public boolean isTail(int s) { return sites.get(s).tail; }

    public long siteStart(Site s) { return bbOff[s.a + 1]; }

    public long siteEnd(Site s) { return bbOff[s.b]; }

    /** Index of the backbone node containing position {@code pos}. */
    public int backboneNodeAt(long pos) {
        int k = Arrays.binarySearch(bbOff, pos);
        if (k >= 0) return Math.min(k, bb.length - 1);
        return -k - 2;
    }

    /** Index of the first ordinary site with {@code siteEnd >= pos} (they are sorted, disjoint, ends ascending). */
    public int firstSiteFrom(long pos) {
        int lo = 0, hi = normal;
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (siteEnd(mid) < pos) lo = mid + 1;
            else hi = mid;
        }
        return lo;
    }

    /** Index of the ordinary site whose interior contains {@code pos}, or -1. */
    public int siteAt(long pos) {
        int i = firstSiteFrom(pos);
        while (i < normal && siteStart(i) <= pos) {
            if (pos < siteEnd(i)) return i;
            i++;
        }
        return -1;
    }

    /** Backbone sequence in {@code [from, to)}. */
    public String backboneSeq(long from, long to) {
        StringBuilder sb = new StringBuilder();
        int k = backboneNodeAt(from);
        for (; k < bb.length && bbOff[k] < to; k++) {
            StringBuilder node = new StringBuilder();
            nodes.append(bb[k], node);
            int lo = (int) Math.max(0, from - bbOff[k]), hi = (int) Math.min(node.length(), to - bbOff[k]);
            if (lo < hi) sb.append(node, lo, hi);
        }
        return sb.toString();
    }

    public String backboneSeq() { return backboneSeq(0, length()); }

    // ------------------------------------------------------------------ haplotypes

    /** The tail site where haplotype {@code h} leaves the backbone for good, or -1. */
    public int departure(int h) {
        for (int t = normal; t < sites.size(); t++) {
            int c = sites.get(t).code(h);
            if (c > 0) return t; // MISSING at a tail is not a departure (Session.departureAnchors agrees)
        }
        return -1;
    }

    /** The node walk of haplotype {@code h}; missing site alleles are left out. */
    public int[] walk(int h) {
        int dep = departure(h);
        int stop = dep < 0 ? bb.length : sites.get(dep).a + 1;
        int[] out = new int[bb.length + 64];
        int n = 0, k = 0;
        for (int i = 0; i < normal; i++) {
            Site s = sites.get(i);
            if (s.a >= stop - 1 && dep >= 0) break;
            for (; k <= s.a; k++) {
                if (n == out.length) out = Arrays.copyOf(out, n * 2);
                out[n++] = bb[k];
            }
            int c = s.code(h);
            if (c >= 0) {
                int[] w = s.alleles.get(c).walk;
                if (n + w.length > out.length) out = Arrays.copyOf(out, Math.max(n * 2, n + w.length));
                System.arraycopy(w, 0, out, n, w.length);
                n += w.length;
            }
            k = Math.max(k, s.b);
        }
        for (; k < stop; k++) {
            if (n == out.length) out = Arrays.copyOf(out, n * 2);
            out[n++] = bb[k];
        }
        if (dep >= 0) {
            Site t = sites.get(dep);
            int c = t.code(h);
            if (c > 0) {
                int[] w = t.alleles.get(c).walk;
                if (n + w.length > out.length) out = Arrays.copyOf(out, n + w.length);
                System.arraycopy(w, 0, out, n, w.length);
                n += w.length;
            }
        }
        return Arrays.copyOf(out, n);
    }

    public String sequence(int h) { return nodes.spell(walk(h)); }

    /**
     * Sites where haplotype {@code h} does not carry a backbone-spelled allele, in backbone order (missing included,
     * skipped excluded; a departure tail site comes after the ordinary sites before it).
     */
    public int[] deviations(int h) {
        int[] out = new int[16];
        int n = 0;
        for (int s = 0; s < sites.size(); s++) {
            Site site = sites.get(s);
            int c = site.code(h);
            if (c == Site.SKIPPED) continue;
            if (c != site.ref && (c < 0 || !site.alleles.get(c).seq.equals(site.refAllele().seq))) {
                if (n == out.length) out = Arrays.copyOf(out, n * 2);
                out[n++] = s;
            }
        }
        return Arrays.copyOf(out, n);
    }

    // ------------------------------------------------------------------ numbering

    /** Display label for a backbone position, e.g. {@code 3107} or {@code 315.1}. */
    public String label(long pos) {
        if (coords != null) return coords.label(pos);
        return Long.toString(pos + 1);
    }

    /** Short name of the numbering in use. */
    public String numbering() { return coords != null ? coords.name() : backboneName; }

    // ------------------------------------------------------------------ bookkeeping

    void recount(Site s) {
        for (Allele al : s.alleles) al.count = 0;
        // MISSING and SKIPPED codes are negative and not counted
        for (int h = 0; h < haps.size(); h++) {
            int c = s.code(h);
            if (c >= 0) s.alleles.get(c).count++;
        }
    }

    void ensureCapacity(Site s, int n) {
        if (s.code.length < n) s.code = Arrays.copyOf(s.code, Math.max(n, s.code.length + (s.code.length >> 1) + 16));
    }
}

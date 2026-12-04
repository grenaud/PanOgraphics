package panographics.model;

import java.io.File;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;
import java.util.Collection;
import java.util.IdentityHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/**
 * What the viewer is looking at: the pangenome (read only), the selection, and the view settings that rebuild the
 * model (another backbone, another numbering, a tree). Tells views when either changes.
 */
public final class Session {
    private Pangenome pg;
    public File file;
    /** Incremented whenever another pangenome is loaded or swapped in. */
    public int generation;
    private List<Problem> problems = new ArrayList<>();

    // selection
    private final LinkedHashSet<Haplotype> selected = new LinkedHashSet<>();
    private Haplotype focus;
    private Site selSite;
    private int selAllele = -1;
    private Tree.Node selClade;

    private final List<Runnable> modelListeners = new ArrayList<>(), selListeners = new ArrayList<>();

    // index cache
    private IdentityHashMap<Haplotype, Integer> hapIdx;
    private int hapIdxVersion = -1;

    public Session(Pangenome pg) {
        this.pg = pg;
        problems = Problems.check(pg);
    }

    public Pangenome pg() { return pg; }

    public List<Problem> problems() { return problems; }

    public long errorCount() { return problems.stream().filter(Problem::error).count(); }

    public void onModel(Runnable r) { modelListeners.add(r); }

    public void onSelection(Runnable r) { selListeners.add(r); }

    // ------------------------------------------------------------------ reads

    private ReadSet reads;
    private java.nio.file.Path readsFile;

    /** The reads placed on the current pangenome, or null (also while they are being placed on a new one). */
    public ReadSet reads() { return reads != null && reads.pg == pg ? reads : null; }

    /** The file the reads came from (kept when another piece or backbone is shown, so they can be placed again). */
    public java.nio.file.Path readsFile() { return readsFile; }

    /** Shows {@code r} (placed on the current pangenome) from {@code file}; null clears the reads. */
    public void setReads(ReadSet r, java.nio.file.Path file) {
        reads = r;
        readsFile = r == null ? null : file;
        pg.touch();
        for (Runnable l : modelListeners) l.run();
    }


    public void load(Pangenome p, File f) {
        pg = p;
        file = f;
        selected.clear();
        focus = null;
        selSite = null;
        selAllele = -1;
        selClade = null;
        generation++;
        changed();
        fireSelection();
    }


    private void changed() {
        problems = Problems.check(pg);
        fixSelection();
        for (Runnable r : modelListeners) r.run();
    }

    // ------------------------------------------------------------------ selection

    public Set<Haplotype> selected() { return java.util.Collections.unmodifiableSet(selected); }

    public Haplotype focus() { return focus; }

    public int focusIndex() { return focus == null ? -1 : indexOf(focus); }

    public Site selectedSite() { return selSite; }

    public int selectedSiteIndex() { return selSite == null ? -1 : pg.sites.indexOf(selSite); }

    public int selectedAllele() { return selAllele; }

    public Tree.Node selectedClade() { return selClade; }

    /** Indexes of the selected haplotypes, ascending. */
    public int[] selectedIndexes() {
        int[] out = new int[selected.size()];
        int n = 0;
        for (Haplotype h : selected) {
            int i = indexOf(h);
            if (i >= 0) out[n++] = i;
        }
        out = Arrays.copyOf(out, n);
        Arrays.sort(out);
        return out;
    }

    public BitSet selectedBits() {
        BitSet b = new BitSet(pg.hapCount());
        for (int i : selectedIndexes()) b.set(i);
        return b;
    }

    public int indexOf(Haplotype h) {
        if (hapIdx == null || hapIdxVersion != pg.version || hapIdx.size() != pg.haps.size()) {
            hapIdx = new IdentityHashMap<>(pg.haps.size() * 2);
            for (int i = 0; i < pg.haps.size(); i++) hapIdx.put(pg.haps.get(i), i);
            hapIdxVersion = pg.version;
        }
        Integer i = hapIdx.get(h);
        return i == null ? -1 : i;
    }

    /** Selects one haplotype (and makes it the focus). */
    public void selectHap(int h) {
        selected.clear();
        selClade = null;
        focus = h >= 0 ? pg.hap(h) : null;
        if (focus != null) selected.add(focus);
        fireSelection();
    }

    /** Selects a set of haplotypes; the focus is {@code focusHap} or the first one. */
    public void selectHaps(Collection<Integer> haps, int focusHap, Tree.Node clade) {
        selected.clear();
        for (int h : haps) selected.add(pg.hap(h));
        focus = focusHap >= 0 ? pg.hap(focusHap) : selected.isEmpty() ? null : selected.iterator().next();
        selClade = clade;
        fireSelection();
    }

    public void toggleHap(int h) {
        Haplotype x = pg.hap(h);
        if (!selected.remove(x)) {
            selected.add(x);
            focus = x;
        } else if (x == focus) focus = selected.isEmpty() ? null : selected.iterator().next();
        selClade = null;
        fireSelection();
    }

    public void selectSite(int s, int allele) {
        selSite = s >= 0 && s < pg.siteCount() ? pg.site(s) : null;
        selAllele = selSite == null ? -1 : allele;
        fireSelection();
    }

    public void clearSelection() {
        selected.clear();
        focus = null;
        selSite = null;
        selAllele = -1;
        selClade = null;
        fireSelection();
    }

    private void fireSelection() {
        for (Runnable r : selListeners) r.run();
    }

    private void fixSelection() {
        boolean changed = false;
        if (selected.removeIf(h -> indexOf(h) < 0)) changed = true;
        if (focus != null && indexOf(focus) < 0) {
            focus = selected.isEmpty() ? null : selected.iterator().next();
            changed = true;
        }
        if (selSite != null && !pg.sites.contains(selSite)) {
            selSite = null;
            selAllele = -1;
            changed = true;
        }
        if (selSite != null && selAllele >= selSite.alleleCount()) {
            selAllele = -1;
            changed = true;
        }
        if (selClade != null && (pg.tree == null || !inTree(pg.tree, selClade))) {
            selClade = null;
            changed = true;
        }
        if (changed) fireSelection();
    }

    private static boolean inTree(Tree t, Tree.Node n) {
        while (n.parent != null) n = n.parent;
        return n == t.root();
    }

    // ------------------------------------------------------------------ view settings

    /** Shows {@code t} as the phylogeny (null removes it). */
    public void setTree(Tree t) {
        pg.setTree(t);
        changed();
    }

    /** Replaces the pangenome by an equivalent one built elsewhere (e.g. around another backbone). */
    public void swapIn(Pangenome after) {
        Pangenome before = pg;
        if (after.tree == null) after.tree = before.tree;
        if (after.source.isEmpty()) after.source = before.source;
        pg = after;
        pg.touch();
        generation++;
        selSite = null;
        selAllele = -1;
        changed();
        fireSelection();
    }

    /** Recomputes reference numbering. */
    public void setCoords(CoordMap c) {
        pg.coords = c;
        pg.touch();
        changed();
    }


    /** The current pangenome as a graph source (used to rebuild it around another backbone). */
    public static final class ModelSource implements GraphSource {
        private final Pangenome p;

        public ModelSource(Pangenome p) { this.p = p; }

        @Override public int pathCount() { return p.hapCount(); }

        @Override public String pathName(int path) { return p.hap(path).name; }

        @Override public int maxNodeId() { return p.nodes.maxId(); }

        @Override public boolean hasNode(int id) { return p.nodes.has(id); }

        @Override public byte[] sequence(int id) { return p.nodes.forward(id); }

        @Override public int[] walk(int path) { return p.walk(path); }

        @Override public void forEachWalk(WalkVisitor v) {
            for (int h = 0; h < p.hapCount(); h++) {
                int[] w = p.walk(h);
                v.visit(h, w, w.length);
            }
        }

        @Override public String describe() { return p.source; }

        @Override public boolean circular() { return p.hasWrapEdge(); }
    }

    // ------------------------------------------------------------------ queries used by views

    /** For each allele of site {@code s}: how many of the haplotypes in {@code haps} carry it. */
    public int[] alleleCounts(int s, BitSet haps) {
        Site site = pg.site(s);
        int[] out = new int[site.alleleCount()];
        for (int h = haps.nextSetBit(0); h >= 0; h = haps.nextSetBit(h + 1)) {
            int c = site.code(h);
            if (c >= 0) out[c]++;
        }
        return out;
    }

    /** Map from haplotype name to index. */
    public Map<String, Integer> nameIndex() {
        Map<String, Integer> m = new java.util.HashMap<>(pg.hapCount() * 2);
        for (int h = 0; h < pg.hapCount(); h++) m.put(pg.hap(h).name, h);
        return m;
    }
}
package panographics.model;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Checks a {@link Pangenome} and explains problems in plain words. */
public final class Problems {
    private Problems() {}

    public static List<Problem> check(Pangenome pg) {
        List<Problem> out = new ArrayList<>();
        int P = pg.hapCount();
        if (P == 0) {
            out.add(new Problem(true, "There are no haplotypes. Import a genome (File → Import FASTA) or open a graph.", -1, -1));
            return out;
        }
        // names
        Map<String, Integer> seen = new HashMap<>();
        for (int h = 0; h < P; h++) {
            String n = pg.hap(h).name;
            Integer first = seen.putIfAbsent(n, h);
            if (first != null) out.add(new Problem(true, "Two haplotypes are called " + n + ". Rename one of them.", h, -1));
        }
        // missing alleles
        int[] missing = new int[P];
        int missingSites = 0;
        for (int s = 0; s < pg.siteCount(); s++) {
            Site site = pg.site(s);
            boolean any = false;
            for (int h = 0; h < P; h++) if ((site.code[h] & 0xff) == 0xff) { missing[h]++; any = true; }
            if (any) missingSites++;
        }
        int shown = 0, incomplete = 0;
        for (int h = 0; h < P; h++) {
            if (missing[h] == 0) continue;
            incomplete++;
            if (shown++ < 20) out.add(new Problem(true, pg.hap(h).name + " could not be read through " + missing[h]
                    + (missing[h] == 1 ? " site" : " sites") + " (its path there is unknown). Saving would drop that part.", h, -1));
        }
        if (shown > 20) out.add(new Problem(true, "… and " + (incomplete - 20) + " more incomplete haplotypes.", -1, -1));
        // complex sites
        int complex = 0, firstComplex = -1;
        for (int s = 0; s < pg.siteCount(); s++) if ((pg.site(s).flags & Site.FLAG_COMPLEX) != 0) {
            complex++;
            if (firstComplex < 0) firstComplex = s;
        }
        if (complex > 0) out.add(new Problem(false, complex + (complex == 1 ? " site has" : " sites have")
                + " paths that revisit backbone nodes out of order (repeats or rearrangements). They are shown as ordinary alleles.", -1, firstComplex));
        // tails
        for (int t = pg.normalSites(); t < pg.siteCount(); t++) {
            Site ts = pg.site(t);
            int leave = 0;
            for (int i = 1; i < ts.alleleCount(); i++) leave += ts.allele(i).count;
            if (leave > 0) out.add(new Problem(false, leave + (leave == 1 ? " haplotype leaves" : " haplotypes leave")
                    + " the backbone after " + pg.label(pg.siteStart(t) - 1) + " and never come back (a private end).", -1, t));
        }
        // tree
        Tree tree = pg.tree();
        if (tree != null) {
            Set<String> names = new HashSet<>(seen.keySet());
            int notInTree = 0, firstMissing = -1;
            for (int h = 0; h < P; h++) if (tree.tip(pg.hap(h).name) == null) {
                notInTree++;
                if (firstMissing < 0) firstMissing = h;
            }
            if (notInTree > 0) out.add(new Problem(false, notInTree + (notInTree == 1 ? " haplotype is" : " haplotypes are")
                    + " not in the tree" + (notInTree == 1 ? " (" + pg.hap(firstMissing).name + ")" : "") + ".", firstMissing, -1));
            int orphan = 0;
            String example = null;
            for (Tree.Node n : tree.tips()) if (n.name != null && !names.contains(n.name)) {
                orphan++;
                if (example == null) example = n.name;
            }
            if (orphan > 0) out.add(new Problem(false, orphan + (orphan == 1 ? " tree tip has" : " tree tips have")
                    + " no haplotype (e.g. " + example + ").", -1, -1));
        }
        return out;
    }
}

package panographics.model;

import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Matches tree tips to haplotypes. Phylogenetics programs such as IQ-TREE rewrite names, turning characters like
 * {@code + * '} into {@code _}; tips that match a haplotype only after that rewriting are renamed to the
 * haplotype's own name so the tree and the pangenome agree from then on.
 */
public final class TreeLink {
    private TreeLink() {}

    public record Result(int exact, int renamed, int unmatchedTips, int hapsNotInTree) {
        public String summary() {
            return (exact + renamed) + " tips matched" + (renamed > 0 ? " (" + renamed + " after undoing name sanitizing)" : "")
                    + (unmatchedTips > 0 ? ", " + unmatchedTips + " tips without a haplotype" : "")
                    + (hapsNotInTree > 0 ? ", " + hapsNotInTree + " haplotypes not in the tree" : "");
        }
    }

    static String sanitize(String s) {
        return s.replaceAll("[^A-Za-z0-9_.\\-|/]", "_");
    }

    /** Renames sanitized tips in place (call on a fresh tree before showing it). */
    public static Result link(Pangenome pg, Tree tree) {
        Map<String, Integer> bySanitized = new HashMap<>();
        java.util.Set<String> ambiguous = new java.util.HashSet<>();
        for (int h = 0; h < pg.hapCount(); h++) {
            String k = sanitize(pg.hap(h).name());
            if (bySanitized.putIfAbsent(k, h) != null) ambiguous.add(k);
        }
        int exact = 0, renamed = 0, unmatched = 0;
        List<Tree.Node> tips = tree.tips();
        java.util.Set<String> used = new java.util.HashSet<>();
        for (Tree.Node n : tips) if (n.name != null && pg.hapIndex(n.name) >= 0) used.add(n.name);
        for (Tree.Node n : tips) {
            if (n.name == null) { unmatched++; continue; }
            if (pg.hapIndex(n.name) >= 0) { exact++; continue; }
            String k = sanitize(n.name);
            Integer h = ambiguous.contains(k) ? null : bySanitized.get(k);
            if (h != null && !used.contains(pg.hap(h).name()) && tree.renameTip(n.name, pg.hap(h).name())) {
                used.add(pg.hap(h).name());
                renamed++;
            } else unmatched++;
        }
        int notIn = 0;
        for (int h = 0; h < pg.hapCount(); h++) if (!tree.hasTip(pg.hap(h).name())) notIn++;
        return new Result(exact, renamed, unmatched, notIn);
    }
}

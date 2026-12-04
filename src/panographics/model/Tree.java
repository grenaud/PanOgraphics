package panographics.model;

import java.math.BigDecimal;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;

/**
 * A Newick phylogeny of the haplotypes. Tips are looked up by name through an index that every changing method keeps
 * current; code that changes {@link Node#name} of a tip directly must use {@link #renameTip} instead.
 *
 * <p>All traversals are iterative, so very deep (caterpillar-like) trees are fine. The tree may become empty when
 * its last tip is removed; {@link #root()} is then {@code null}.
 */
public final class Tree {
    public static final class Node {
        public String name;          // may be null or empty for unlabeled internal nodes
        public double length = Double.NaN; // branch length to the parent; NaN when absent
        public Node parent;
        public final List<Node> children = new ArrayList<>();
        public boolean isTip() { return children.isEmpty(); }

        @Override public String toString() { return name == null ? "(unnamed)" : name; }
    }

    private Node root;
    private final HashMap<String, Node> tipIndex = new HashMap<>();
    /** Tip names that occur more than once (allowed when parsed; the index then points at the leftmost tip). */
    private final java.util.TreeSet<String> duplicates = new java.util.TreeSet<>();

    private Tree(Node root) {
        this.root = root;
    }

    /** A tree with a single tip. */
    public static Tree singleTip(String name) {
        Node n = new Node();
        n.name = name;
        Tree t = new Tree(n);
        t.reindex();
        return t;
    }

    /** The root, or {@code null} if every tip has been removed. */
    public Node root() { return root; }

    public int tipCount() { return tipIndex.size(); }

    public boolean hasTip(String name) { return name != null && tipIndex.containsKey(name); }

    // ------------------------------------------------------------------ parsing

    /**
     * Parses one Newick tree. Supports quoted labels ({@code 'a b'}, with {@code ''} for a quote), {@code [...]}
     * comments, internal node labels, branch lengths, arbitrary whitespace and an optional final {@code ;}.
     * Underscores in unquoted labels are kept as they are (they are not turned into blanks).
     *
     * <p>Duplicate tip names are accepted (real trees contain them); {@link #tip(String)} then returns the leftmost
     * one and {@link #duplicateTipNames()} lists them.
     *
     * @throws IllegalArgumentException with the character offset if the text is not a valid tree
     */
    public static Tree parse(String s) {
        final int n = s.length();
        Node root = new Node();
        Node cur = root;
        // Phase of the current node: 0 fresh, 1 children closed, 2 label read, 3 length read.
        int phase = 0;
        int depth = 0;
        int i = 0;
        boolean ended = false;
        boolean any = false; // saw any tree content at all
        while (i < n) {
            char c = s.charAt(i);
            if (Character.isWhitespace(c)) { i++; continue; }
            if (c == '[') { i = skipComment(s, i); continue; }
            if (ended) throw err("unexpected text after ';'", i);
            any = true;
            switch (c) {
                case '(' -> {
                    if (phase != 0) throw err("unexpected '('", i);
                    Node child = new Node();
                    child.parent = cur;
                    cur.children.add(child);
                    cur = child;
                    depth++;
                    i++;
                }
                case ',' -> {
                    if (cur.parent == null) throw err("',' outside parentheses", i);
                    Node sib = new Node();
                    sib.parent = cur.parent;
                    cur.parent.children.add(sib);
                    cur = sib;
                    phase = 0;
                    i++;
                }
                case ')' -> {
                    if (cur.parent == null) throw err("unbalanced ')'", i);
                    cur = cur.parent;
                    depth--;
                    phase = 1;
                    i++;
                }
                case ':' -> {
                    if (phase == 3) throw err("second branch length for one node", i);
                    i++;
                    while (i < n && (Character.isWhitespace(s.charAt(i)) || s.charAt(i) == '[')) {
                        i = s.charAt(i) == '[' ? skipComment(s, i) : i + 1;
                    }
                    int start = i;
                    while (i < n && !isDelimiter(s.charAt(i)) && !Character.isWhitespace(s.charAt(i))) i++;
                    if (start == i) throw err("missing branch length after ':'", start);
                    String num = s.substring(start, i);
                    try {
                        cur.length = Double.parseDouble(num);
                    } catch (NumberFormatException e) {
                        throw err("bad branch length '" + num + "'", start);
                    }
                    phase = 3;
                }
                case ';' -> {
                    if (depth != 0) throw err("missing ')' before ';' (" + depth + " unclosed)", i);
                    ended = true;
                    i++;
                }
                case ']' -> throw err("unbalanced ']'", i);
                case '\'' -> {
                    if (phase > 1) throw err("unexpected label", i);
                    StringBuilder sb = new StringBuilder();
                    int start = i;
                    i++;
                    while (true) {
                        if (i >= n) throw err("unterminated quoted label", start);
                        char q = s.charAt(i);
                        if (q == '\'') {
                            if (i + 1 < n && s.charAt(i + 1) == '\'') { sb.append('\''); i += 2; continue; }
                            i++;
                            break;
                        }
                        sb.append(q);
                        i++;
                    }
                    cur.name = sb.toString();
                    phase = 2;
                }
                default -> {
                    if (phase > 1) throw err("unexpected label text", i);
                    int start = i;
                    while (i < n && !isDelimiter(s.charAt(i)) && !Character.isWhitespace(s.charAt(i))) i++;
                    cur.name = s.substring(start, i);
                    phase = 2;
                }
            }
        }
        if (!any) throw new IllegalArgumentException("empty Newick text");
        if (depth != 0) throw err("unexpected end of text (" + depth + " unclosed '(')", n);
        Tree t = new Tree(root);
        t.reindex();
        return t;
    }

    private static boolean isDelimiter(char c) {
        return c == '(' || c == ')' || c == ',' || c == ':' || c == ';' || c == '[' || c == ']' || c == '\'';
    }

    private static int skipComment(String s, int i) {
        int end = s.indexOf(']', i + 1);
        if (end < 0) throw err("unterminated '[' comment", i);
        return end + 1;
    }

    private static IllegalArgumentException err(String msg, int offset) {
        return new IllegalArgumentException("Newick: " + msg + " at character " + offset);
    }

    // ------------------------------------------------------------------ writing

    /** Newick text of the tree, ending with {@code ";\n"}. */
    public String toNewick() {
        StringBuilder sb = new StringBuilder();
        if (root != null) {
            ArrayDeque<Node> nodes = new ArrayDeque<>();
            ArrayDeque<int[]> next = new ArrayDeque<>();
            nodes.push(root);
            next.push(new int[] {0});
            while (!nodes.isEmpty()) {
                Node nd = nodes.peek();
                int[] k = next.peek();
                if (k[0] < nd.children.size()) {
                    sb.append(k[0] == 0 ? '(' : ',');
                    nodes.push(nd.children.get(k[0]++));
                    next.push(new int[] {0});
                    continue;
                }
                if (!nd.children.isEmpty()) sb.append(')');
                appendLabel(sb, nd.name);
                if (!Double.isNaN(nd.length)) sb.append(':').append(formatLength(nd.length));
                nodes.pop();
                next.pop();
            }
        }
        return sb.append(";\n").toString();
    }

    private static void appendLabel(StringBuilder sb, String name) {
        if (name == null || name.isEmpty()) return;
        boolean quote = false;
        for (int i = 0; i < name.length() && !quote; i++) {
            char c = name.charAt(i);
            quote = isDelimiter(c) || Character.isWhitespace(c);
        }
        if (!quote) { sb.append(name); return; }
        sb.append('\'').append(name.replace("'", "''")).append('\'');
    }

    /** Shortest round-tripping decimal, without an exponent for ordinary magnitudes. */
    static String formatLength(double v) {
        String d = Double.toString(v);
        double a = Math.abs(v);
        if (Double.isInfinite(v) || (a != 0 && (a < 1e-12 || a >= 1e15)) || d.indexOf('E') < 0) return d;
        return new BigDecimal(d).toPlainString();
    }

    // ------------------------------------------------------------------ queries

    /** The tip with this name (the leftmost one if the name is duplicated), or null. */
    public Node tip(String name) { return name == null ? null : tipIndex.get(name); }

    /** All tips, left to right. */
    public List<Node> tips() { return root == null ? new ArrayList<>() : tipsUnder(root); }

    /** Tips below (or equal to) {@code n}, left to right. */
    public List<Node> tipsUnder(Node n) {
        List<Node> out = new ArrayList<>();
        if (n == null) return out;
        ArrayDeque<Node> stack = new ArrayDeque<>();
        stack.push(n);
        while (!stack.isEmpty()) {
            Node x = stack.pop();
            if (x.children.isEmpty()) out.add(x);
            else for (int k = x.children.size() - 1; k >= 0; k--) stack.push(x.children.get(k));
        }
        return out;
    }

    /** All nodes in preorder. */
    public List<Node> preorder() {
        List<Node> out = new ArrayList<>();
        if (root == null) return out;
        ArrayDeque<Node> stack = new ArrayDeque<>();
        stack.push(root);
        while (!stack.isEmpty()) {
            Node x = stack.pop();
            out.add(x);
            for (int k = x.children.size() - 1; k >= 0; k--) stack.push(x.children.get(k));
        }
        return out;
    }

    /** Deep copy. */
    public Tree copy() {
        if (root == null) return new Tree(null);
        Node r = shallow(root, null);
        ArrayDeque<Node> src = new ArrayDeque<>(), dst = new ArrayDeque<>();
        src.push(root);
        dst.push(r);
        while (!src.isEmpty()) {
            Node s = src.pop(), d = dst.pop();
            for (Node c : s.children) {
                Node dc = shallow(c, d);
                d.children.add(dc);
                src.push(c);
                dst.push(dc);
            }
        }
        Tree t = new Tree(r);
        t.reindex();
        return t;
    }

    private static Node shallow(Node s, Node parent) {
        Node d = new Node();
        d.name = s.name;
        d.length = s.length;
        d.parent = parent;
        return d;
    }

    private void reindex() {
        tipIndex.clear();
        duplicates.clear();
        for (Node x : tips()) {
            if (x.name == null || x.name.isEmpty()) continue;
            if (tipIndex.putIfAbsent(x.name, x) != null) duplicates.add(x.name);
        }
    }

    /** Re-indexes after an edit that touched {@code name}, if that name was duplicated. */
    private void afterEdit(String name) {
        if (duplicates.contains(name)) reindex();
    }

    /** Tip names that occur more than once, sorted; empty for a well-formed tree. */
    public java.util.SortedSet<String> duplicateTipNames() {
        return java.util.Collections.unmodifiableSortedSet(duplicates);
    }

    // ------------------------------------------------------------------ changes (tree surgery)

    /** Renames a tip; false if {@code oldName} is not a tip or {@code newName} is empty or already a tip. */
    public boolean renameTip(String oldName, String newName) {
        Node t = tip(oldName);
        if (t == null || newName == null || newName.isEmpty()) return false;
        if (newName.equals(oldName)) return true;
        if (tipIndex.containsKey(newName)) return false;
        tipIndex.remove(oldName);
        t.name = newName;
        tipIndex.put(newName, t);
        afterEdit(oldName);
        return true;
    }

    /**
     * Removes a tip. A parent left with one child is spliced out (branch lengths summed when both are finite);
     * internal nodes left with no children are removed too. False if there is no such tip.
     */
    public boolean removeTip(String name) {
        Node t = tip(name);
        if (t == null) return false;
        tipIndex.remove(name);
        Node p = t.parent;
        t.parent = null;
        if (p == null) { root = null; reindex(); return true; }
        p.children.remove(t);
        while (true) {
            if (p.children.isEmpty()) {
                Node g = p.parent;
                if (g == null) { root = null; break; }
                g.children.remove(p);
                p.parent = null;
                p = g;
                continue;
            }
            if (p.children.size() == 1) splice(p);
            break;
        }
        afterEdit(name);
        return true;
    }

    /** Replaces unary node {@code p} by its only child. */
    private void splice(Node p) {
        Node c = p.children.get(0);
        Node g = p.parent;
        boolean bothFinite = Double.isFinite(p.length) && Double.isFinite(c.length);
        if (g == null) {
            // The branch above the root has no meaning except to carry the root's own (rarely present) length.
            c.length = bothFinite ? p.length + c.length : p.length;
            c.parent = null;
            root = c;
        } else {
            if (bothFinite) c.length = p.length + c.length;
            else if (!Double.isFinite(c.length)) c.length = p.length;
            g.children.set(g.children.indexOf(p), c);
            c.parent = g;
        }
        p.parent = null;
        p.children.clear();
    }

    /**
     * Adds tip {@code newName} as the sister of tip {@code siblingName}: a new internal node takes the sibling's place
     * (and its branch length), with the sibling and the new tip below it at length 0. False if the sibling is not a
     * tip or the new name is empty or taken.
     */
    public boolean addSiblingTip(String newName, String siblingName) {
        Node s = tip(siblingName);
        if (s == null || newName == null || newName.isEmpty() || tipIndex.containsKey(newName)) return false;
        Node m = new Node();
        m.length = s.length;
        Node g = s.parent;
        m.parent = g;
        if (g == null) root = m;
        else g.children.set(g.children.indexOf(s), m);
        s.parent = m;
        s.length = 0.0;
        Node t = new Node();
        t.name = newName;
        t.length = 0.0;
        t.parent = m;
        m.children.add(s);
        m.children.add(t);
        tipIndex.put(newName, t);
        return true;
    }

    /**
     * Adds tip {@code newName} as a child of the root (with branch length 0); if the root is itself a tip, a new root
     * joins the two. Does nothing if the name is empty or already a tip.
     */
    public void addTipToRoot(String newName) {
        if (newName == null || newName.isEmpty() || tipIndex.containsKey(newName)) return;
        Node t = new Node();
        t.name = newName;
        t.length = 0.0;
        if (root == null) {
            t.length = Double.NaN;
            root = t;
        } else if (root.isTip()) {
            Node r = new Node();
            r.children.add(root);
            root.parent = r;
            r.children.add(t);
            t.parent = r;
            root = r;
        } else {
            root.children.add(t);
            t.parent = root;
        }
        tipIndex.put(newName, t);
    }
}

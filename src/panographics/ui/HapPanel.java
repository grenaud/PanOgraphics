package panographics.ui;

import panographics.model.*;

import javax.swing.*;
import javax.swing.border.EmptyBorder;
import javax.swing.event.DocumentEvent;
import javax.swing.event.DocumentListener;
import javax.swing.event.TreeModelListener;
import javax.swing.tree.DefaultTreeCellRenderer;
import javax.swing.tree.TreeModel;
import javax.swing.tree.TreePath;
import java.awt.*;
import java.awt.event.MouseAdapter;
import java.awt.event.MouseEvent;
import java.util.*;
import java.util.List;

/**
 * Haplotypes and their phylogeny. Click a tip to follow one haplotype, a clade to select all of it; type to search.
 */
public final class HapPanel extends JPanel {
    private final Session ed;
    private final Actions actions;
    private final JTextField search = new JTextField();
    private final JTree tree = new JTree();
    private final DefaultListModel<Object> results = new DefaultListModel<>();
    private final JList<Object> resultList = new JList<>(results);
    private final CardLayout cards = new CardLayout();
    private final JPanel center = new JPanel(cards);
    private final JLabel header = new JLabel();
    private boolean syncing;
    private Tree shownTree;
    private int shownHaps = -1, shownGeneration = -1;
    private final Map<Tree.Node, Integer> tipCounts = new IdentityHashMap<>();
    /** For unnamed or auto-named internal nodes (Node123): the shortest tip name below, usually the clade's haplogroup. */
    private final Map<Tree.Node, String> nicknames = new IdentityHashMap<>();
    private Map<String, Integer> names = Map.of();

    /** Grouping node for haplotypes that are not in the tree (or all of them when there is no tree). */
    private static final class Group {
        final String label;
        final List<Haplotype> haps;
        Group(String label, List<Haplotype> haps) { this.label = label; this.haps = haps; }
        @Override public String toString() { return label; }
    }

    private static final Object ROOT = new Object() { @Override public String toString() { return "haplotypes"; } };

    interface Actions {
        void hapMenu(Component c, int x, int y);
    }

    public HapPanel(Session ed, Actions actions) {
        super(new BorderLayout());
        this.ed = ed;
        this.actions = actions;
        setPreferredSize(new Dimension(280, 400));
        header.setBorder(new EmptyBorder(6, 10, 4, 10));
        header.setFont(header.getFont().deriveFont(Font.BOLD, 11f));
        header.setForeground(Theme.PANEL_HEAD);
        search.putClientProperty("JTextField.placeholderText", "Find a haplotype or clade…");
        search.setToolTipText("Type part of a name; Enter selects the first match");
        JPanel top = new JPanel(new BorderLayout());
        top.add(header, BorderLayout.NORTH);
        JPanel sp = new JPanel(new BorderLayout());
        sp.setBorder(new EmptyBorder(0, 8, 6, 8));
        sp.add(search);
        top.add(sp, BorderLayout.CENTER);
        add(top, BorderLayout.NORTH);

        tree.setRootVisible(false);
        tree.setShowsRootHandles(true);
        tree.setLargeModel(true);
        tree.setRowHeight(18);
        tree.putClientProperty("JTree.lineStyle", "None");
        if (tree.getUI() instanceof javax.swing.plaf.basic.BasicTreeUI ui) {
            ui.setLeftChildIndent(5);
            ui.setRightChildIndent(7);
        }
        tree.setCellRenderer(new Renderer());
        tree.addTreeSelectionListener(e -> { if (!syncing) treeSelected(); });
        tree.addMouseListener(new MouseAdapter() {
            @Override public void mousePressed(MouseEvent e) { maybeMenu(e); }
            @Override public void mouseReleased(MouseEvent e) { maybeMenu(e); }
            private void maybeMenu(MouseEvent e) {
                if (!e.isPopupTrigger()) return;
                TreePath p = tree.getPathForLocation(e.getX(), e.getY());
                if (p != null && !tree.isPathSelected(p)) tree.setSelectionPath(p);
                actions.hapMenu(tree, e.getX(), e.getY());
            }
        });
        resultList.setCellRenderer(new DefaultListCellRenderer() {
            @Override public Component getListCellRendererComponent(JList<?> l, Object v, int i, boolean sel, boolean foc) {
                super.getListCellRendererComponent(l, v, i, sel, foc);
                if (v instanceof Tree.Node n) setText("<html>" + cladeLabel(n) + "</html>");
                else if (v instanceof Haplotype h) setText(h.name());
                else setText(String.valueOf(v));
                setBorder(new EmptyBorder(1, 6, 1, 6));
                return this;
            }
        });
        resultList.addListSelectionListener(e -> { if (!e.getValueIsAdjusting() && !syncing) pick(resultList.getSelectedValue()); });
        resultList.addMouseListener(new MouseAdapter() {
            @Override public void mouseReleased(MouseEvent e) {
                if (e.isPopupTrigger()) actions.hapMenu(resultList, e.getX(), e.getY());
            }
        });
        center.add(new JScrollPane(tree), "tree");
        center.add(new JScrollPane(resultList), "results");
        add(center, BorderLayout.CENTER);

        search.getDocument().addDocumentListener(new DocumentListener() {
            @Override public void insertUpdate(DocumentEvent e) { filter(); }
            @Override public void removeUpdate(DocumentEvent e) { filter(); }
            @Override public void changedUpdate(DocumentEvent e) {}
        });
        search.addActionListener(e -> { if (!results.isEmpty()) { resultList.setSelectedIndex(0); pick(results.get(0)); } });

        ed.onModel(this::rebuildIfNeeded);
        ed.onSelection(this::syncFromSession);
        rebuildIfNeeded();
    }

    /** "J2a1 clade · 37  Node1990" — readable even when the tree's internal nodes have generated names. */
    String cladeLabel(Tree.Node n) {
        boolean generated = n.name == null || n.name.isEmpty() || n.name.matches("Node\\d+");
        String nick = nicknames.get(n);
        String main = generated ? (nick != null ? nick + " clade" : "clade") : n.name;
        return "<b>" + esc(main) + "</b> <font color='#8C86A8'>· " + tipCounts.getOrDefault(n, 0)
                + (generated && n.name != null && !n.name.isEmpty() ? " &nbsp;" + esc(n.name) : "") + "</font>";
    }

    /** Selects the clade that contains haplotype {@code h} (its parent in the tree). */
    void selectParentClade(int h) {
        Pangenome p = ed.pg();
        if (p.tree() == null || h < 0) return;
        Tree.Node t = p.tree().tip(p.hap(h).name());
        if (t != null && t.parent != null) selectClade(t.parent);
    }

    private static String esc(String s) { return s == null ? "" : s.replace("&", "&amp;").replace("<", "&lt;"); }

    private void rebuildIfNeeded() {
        Pangenome p = ed.pg();
        if (p.tree() == shownTree && p.hapCount() == shownHaps && ed.generation == shownGeneration) {
            names = ed.nameIndex();
            tree.repaint();
            return;
        }
        shownTree = p.tree();
        shownHaps = p.hapCount();
        shownGeneration = ed.generation;
        names = ed.nameIndex();
        tipCounts.clear();
        nicknames.clear();
        if (shownTree != null && shownTree.root() != null) countTips(shownTree.root());
        List<Haplotype> loose = new ArrayList<>();
        for (Haplotype h : p.haps()) if (shownTree == null || !shownTree.hasTip(h.name())) loose.add(h);
        Group group = loose.isEmpty() ? null : new Group(shownTree == null ? "All haplotypes (" + loose.size() + ")"
                : "Not in the tree (" + loose.size() + ")", loose);
        tree.setModel(new Model(shownTree, group));
        if (shownTree != null && shownTree.root() != null) {
            tree.expandPath(new TreePath(new Object[]{ROOT, shownTree.root()}));
        } else if (group != null) tree.expandPath(new TreePath(new Object[]{ROOT, group}));
        header.setText(shownTree == null ? String.format("%,d HAPLOTYPES", p.hapCount())
                : String.format("%,d HAPLOTYPES · TREE OF %,d TIPS", p.hapCount(), shownTree.tipCount()));
        filter();
    }

    private void countTips(Tree.Node root) {
        // iterative post-order
        Deque<Tree.Node> stack = new ArrayDeque<>();
        List<Tree.Node> order = new ArrayList<>();
        stack.push(root);
        while (!stack.isEmpty()) {
            Tree.Node n = stack.pop();
            order.add(n);
            for (Tree.Node c : n.children) stack.push(c);
        }
        for (int i = order.size() - 1; i >= 0; i--) {
            Tree.Node n = order.get(i);
            int c = 0;
            String nick = null;
            if (n.isTip()) {
                c = 1;
                nick = n.name;
            } else for (Tree.Node k : n.children) {
                c += tipCounts.getOrDefault(k, 0);
                String kn = nicknames.get(k);
                if (kn != null && (nick == null || kn.length() < nick.length() || kn.length() == nick.length() && kn.compareTo(nick) < 0)) nick = kn;
            }
            tipCounts.put(n, c);
            if (nick != null) nicknames.put(n, nick);
        }
    }

    private void filter() {
        String q = search.getText().trim().toLowerCase(Locale.ROOT);
        if (q.isEmpty()) {
            cards.show(center, "tree");
            return;
        }
        syncing = true;
        results.clear();
        List<Object> exact = new ArrayList<>(), starts = new ArrayList<>(), contains = new ArrayList<>();
        Pangenome p = ed.pg();
        for (Haplotype h : p.haps()) bucket(h, h.name(), q, exact, starts, contains);
        if (shownTree != null) for (Tree.Node n : shownTree.preorder()) {
            if (n.isTip()) continue;
            if (n.name != null && !n.name.matches("Node\\d+")) bucket(n, n.name, q, exact, starts, contains);
            else if (nicknames.get(n) != null && n.parent != null && nicknames.get(n.parent) != null
                    && !nicknames.get(n.parent).equals(nicknames.get(n)))
                bucket(n, nicknames.get(n), q, exact, starts, contains); // one clade per haplogroup name
        }
        int max = 400;
        for (List<Object> l : List.of(exact, starts, contains)) for (Object o : l) if (results.size() < max) results.addElement(o);
        syncing = false;
        cards.show(center, "results");
    }

    private static void bucket(Object o, String name, String q, List<Object> exact, List<Object> starts, List<Object> contains) {
        String n = name.toLowerCase(Locale.ROOT);
        if (n.equals(q)) exact.add(o);
        else if (n.startsWith(q)) starts.add(o);
        else if (n.contains(q)) contains.add(o);
    }

    private void pick(Object o) {
        if (o instanceof Haplotype h) {
            Integer i = names.get(h.name());
            if (i != null) ed.selectHap(i);
        } else if (o instanceof Tree.Node n) selectClade(n);
    }

    private void treeSelected() {
        TreePath[] paths = tree.getSelectionPaths();
        if (paths == null || paths.length == 0) return;
        LinkedHashSet<Integer> haps = new LinkedHashSet<>();
        int focus = -1;
        Tree.Node clade = null;
        for (TreePath tp : paths) {
            Object o = tp.getLastPathComponent();
            if (o instanceof Haplotype h) {
                Integer i = names.get(h.name());
                if (i != null) { haps.add(i); if (focus < 0) focus = i; }
            } else if (o instanceof Tree.Node n) {
                if (n.isTip()) {
                    Integer i = names.get(n.name);
                    if (i != null) { haps.add(i); if (focus < 0) focus = i; }
                } else {
                    clade = n;
                    for (Tree.Node t : shownTree.tipsUnder(n)) {
                        Integer i = names.get(t.name);
                        if (i != null) haps.add(i);
                    }
                }
            } else if (o instanceof Group g) {
                for (Haplotype h : g.haps) { Integer i = names.get(h.name()); if (i != null) haps.add(i); }
            }
        }
        if (haps.size() == 1 && clade == null) ed.selectHap(haps.iterator().next());
        else ed.selectHaps(haps, paths.length == 1 && clade != null ? -1 : focus, paths.length == 1 ? clade : null);
    }

    private void selectClade(Tree.Node n) {
        if (n.isTip()) {
            Integer i = names.get(n.name);
            if (i != null) ed.selectHap(i);
            return;
        }
        LinkedHashSet<Integer> haps = new LinkedHashSet<>();
        for (Tree.Node t : shownTree.tipsUnder(n)) {
            Integer i = names.get(t.name);
            if (i != null) haps.add(i);
        }
        ed.selectHaps(haps, -1, n);
    }

    /** Reveals the focus haplotype (or the selected clade) in the tree. */
    private void syncFromSession() {
        if (syncing) return;
        Object target = null;
        Haplotype f = ed.focus();
        if (ed.selectedClade() != null) {
            Tree.Node c = ed.selectedClade();
            while (c != null && !shown(c)) c = c.parent;
            target = c;
        }
        else if (f != null && shownTree != null && shownTree.tip(f.name()) != null) target = shownTree.tip(f.name());
        else if (f != null) target = f;
        TreePath cur = tree.getSelectionPath();
        if (target == null) {
            if (ed.selected().isEmpty() && cur != null) { syncing = true; tree.clearSelection(); syncing = false; }
            tree.repaint();
            return;
        }
        if (cur != null && cur.getLastPathComponent() == target) { tree.repaint(); return; }
        if (tree.getSelectionCount() > 1 && ed.selectedClade() == null) { tree.repaint(); return; }
        TreePath path = pathTo(target);
        if (path == null) { tree.repaint(); return; }
        syncing = true;
        tree.setSelectionPath(path);
        tree.scrollPathToVisible(path);
        syncing = false;
    }

    private TreePath pathTo(Object target) {
        List<Object> chain = new ArrayList<>();
        if (target instanceof Tree.Node n) {
            for (Tree.Node x = n; x != null; x = x.parent) if (shown(x)) chain.add(0, x);
        } else if (target instanceof Haplotype h) {
            TreeModel m = tree.getModel();
            Object g = m.getChild(ROOT, m.getChildCount(ROOT) - 1);
            if (!(g instanceof Group grp) || !grp.haps.contains(h)) return null;
            chain.add(g);
            chain.add(h);
        }
        chain.add(0, ROOT);
        return new TreePath(chain.toArray());
    }

    void focusSearch() { search.requestFocusInWindow(); search.selectAll(); }

    /** A node is shown unless it is internal and named after the same haplogroup as its parent (it is folded in). */
    private boolean shown(Tree.Node n) {
        if (n.isTip() || n.parent == null) return true;
        String a = nicknames.get(n), b = nicknames.get(n.parent);
        return a == null || !a.equals(b);
    }

    private final Map<Tree.Node, List<Tree.Node>> folded = new IdentityHashMap<>();

    /** Children as displayed: folded-in descendants are replaced by their own displayed children. */
    private List<Tree.Node> kids(Tree.Node n) {
        List<Tree.Node> out = folded.get(n);
        if (out != null) return out;
        out = new ArrayList<>();
        Deque<Tree.Node> stack = new ArrayDeque<>();
        for (int i = n.children.size() - 1; i >= 0; i--) stack.push(n.children.get(i));
        while (!stack.isEmpty()) {
            Tree.Node c = stack.pop();
            if (shown(c)) out.add(c);
            else for (int i = c.children.size() - 1; i >= 0; i--) stack.push(c.children.get(i));
        }
        // the clade's own haplogroup first, then tips, then subclades
        String nick = nicknames.get(n);
        out.sort(Comparator.comparingInt((Tree.Node c) -> c.isTip() && c.name != null && c.name.equals(nick) ? 0 : c.isTip() ? 1 : 2));
        folded.put(n, out);
        return out;
    }

    private final class Model implements TreeModel {
        final Tree t;
        final Group group;

        Model(Tree t, Group group) { this.t = t; this.group = group; folded.clear(); }

        @Override public Object getRoot() { return ROOT; }

        @Override public Object getChild(Object parent, int index) {
            if (parent == ROOT) {
                if (t != null && t.root() != null) return index == 0 ? t.root() : group;
                return group;
            }
            if (parent instanceof Tree.Node n) return kids(n).get(index);
            if (parent instanceof Group g) return g.haps.get(index);
            return null;
        }

        @Override public int getChildCount(Object parent) {
            if (parent == ROOT) return (t != null && t.root() != null ? 1 : 0) + (group != null ? 1 : 0);
            if (parent instanceof Tree.Node n) return kids(n).size();
            if (parent instanceof Group g) return g.haps.size();
            return 0;
        }

        @Override public boolean isLeaf(Object node) {
            if (node instanceof Tree.Node n) return n.isTip();
            return node instanceof Haplotype;
        }

        @Override public void valueForPathChanged(TreePath path, Object newValue) {}

        @Override public int getIndexOfChild(Object parent, Object child) {
            if (parent == ROOT) return child == group ? getChildCount(ROOT) - 1 : 0;
            if (parent instanceof Tree.Node n) return kids(n).indexOf(child);
            if (parent instanceof Group g) return g.haps.indexOf(child);
            return -1;
        }

        @Override public void addTreeModelListener(TreeModelListener l) {}

        @Override public void removeTreeModelListener(TreeModelListener l) {}
    }

    private final class Renderer extends DefaultTreeCellRenderer {
        @Override
        public Component getTreeCellRendererComponent(JTree t, Object value, boolean sel, boolean exp, boolean leaf, int row, boolean focus) {
            super.getTreeCellRendererComponent(t, value, sel, exp, leaf, row, focus);
            setIcon(null);
            Haplotype f = ed.focus();
            if (value instanceof Tree.Node n) {
                if (n.isTip()) {
                    boolean known = names.containsKey(n.name);
                    boolean isFocus = f != null && f.name().equals(n.name);
                    setText((isFocus ? "● " : "") + n.name + (known ? "" : "  (no haplotype)"));
                    if (!sel) setForeground(!known ? Theme.MUTED : isFocus ? new Color(0xB07A00) : Color.DARK_GRAY);
                } else setText("<html>" + cladeLabel(n) + "</html>");
            } else if (value instanceof Haplotype h) {
                boolean isFocus = h == f;
                setText((isFocus ? "● " : "") + h.name());
                if (!sel) setForeground(isFocus ? new Color(0xB07A00) : Color.DARK_GRAY);
            } else if (value instanceof Group g) {
                setText("<html><i>" + esc(g.label) + "</i></html>");
            }
            return this;
        }
    }
}

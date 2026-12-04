package panographics.ui;

import panographics.export.PdfExport;
import panographics.export.PngExport;
import panographics.io.Fasta;
import panographics.model.*;

import javax.swing.*;
import javax.swing.border.EmptyBorder;
import javax.swing.filechooser.FileNameExtensionFilter;
import java.awt.*;
import java.awt.datatransfer.DataFlavor;
import java.awt.event.*;
import java.io.File;
import java.io.IOException;
import java.io.Writer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

public final class MainFrame extends JFrame {
    private Session ed;
    private GooTrack track;
    private WheelView wheel;
    private final CardLayout centerCards = new CardLayout();
    private JPanel centerDeck;
    private boolean wheelOn;
    /** Set when a graph (or piece) is opened: its main view is then chosen from its shape. */
    private boolean chooseView = true;
    private final JToggleButton wheelButton = new JToggleButton("◎ Wheel");
    private final JCheckBoxMenuItem wheelItem = new JCheckBoxMenuItem("Wheel view");
    /** For a graph of separate pieces (e.g. one per taxon): which piece is shown. */
    private Loader.Pieces pieces;
    private final JComboBox<String> pieceBox = new JComboBox<>();
    private final JLabel pieceLabel = new JLabel("Piece ");
    private boolean fillingPieces;
    private HapPanel haps;
    private JTabbedPane tabs;
    private final JLabel hint = new JLabel(" "), validity = new JLabel(" ");
    private final CardLayout cards = new CardLayout();
    private final JPanel deck = new JPanel(cards);
    private final Welcome welcome = new Welcome();
    private final List<JComponent> needsModel = new ArrayList<>();
    private File lastDir = new File(System.getProperty("user.dir"));
    private boolean busy;
    private String referenceName = "rCRS";
    private String referenceSeq;

    public MainFrame() {
        super("PanOgraphics");
        setDefaultCloseOperation(DO_NOTHING_ON_CLOSE);
        addWindowListener(new WindowAdapter() { @Override public void windowClosing(WindowEvent e) { quit(); } });
        deck.add(welcome, "welcome");
        JPanel root = new JPanel(new BorderLayout());
        root.add(deck, BorderLayout.CENTER);
        root.add(statusBar(), BorderLayout.SOUTH);
        setContentPane(root);
        setJMenuBar(menus());
        setSize(1440, 900);
        setLocationRelativeTo(null);
        installDrop(root);
        enableModelItems(false);
    }

    // ------------------------------------------------------------------ workspace

    private void buildWorkspace(Pangenome pg) {
        ed = new Session(pg);
        track = new GooTrack(ed);
        track.setHintListener(this::hint);
        RingView ring = new RingView(ed, track);
        haps = new HapPanel(ed, (c, x, y) -> hapMenu().show(c, x, y));
        JSplitPane left = new JSplitPane(JSplitPane.VERTICAL_SPLIT, ring, haps);
        left.setResizeWeight(0);
        left.setBorder(null);
        left.setPreferredSize(new Dimension(290, 600));

        Inspector inspector = new Inspector(ed, track, this);
        MutationsPane muts = new MutationsPane(ed);
        tabs = new JTabbedPane();
        tabs.addTab("Inspect", inspector);
        tabs.addTab("Mutations", muts);
        tabs.addTab("Reads", new ReadsPane(ed, track, this));
        ProblemList problems = new ProblemList(ed, track);
        problems.setPreferredSize(new Dimension(300, 130));
        JSplitPane right = new JSplitPane(JSplitPane.VERTICAL_SPLIT, tabs, problems);
        right.setResizeWeight(1);
        right.setBorder(null);
        right.setPreferredSize(new Dimension(370, 600));

        wheel = new WheelView(ed, track);
        centerDeck = new JPanel(centerCards);
        centerDeck.add(track, "strands");
        centerDeck.add(wheel, "wheel");
        JPanel centerPane = new JPanel(new BorderLayout());
        centerPane.add(toolbar(), BorderLayout.NORTH);
        centerPane.add(centerDeck, BorderLayout.CENTER);
        JSplitPane mid = new JSplitPane(JSplitPane.HORIZONTAL_SPLIT, centerPane, right);
        mid.setResizeWeight(1);
        mid.setBorder(null);
        mid.setContinuousLayout(true);
        JSplitPane all = new JSplitPane(JSplitPane.HORIZONTAL_SPLIT, left, mid);
        all.setBorder(null);
        all.setContinuousLayout(true);
        deck.add(all, "work");
        cards.show(deck, "work");

        ed.onModel(this::updateTitle);
        ed.onModel(this::updateValidity);
        ed.onModel(this::updateCircular);
        updateCircular();
        ed.onSelection(() -> { if (ed.focus() != null && ed.selected().size() == 1) hint(ed.focus().name() + " — gold thread; N / P jump between its differences"); });
        updateTitle();
        updateValidity();
        enableModelItems(true);
        SwingUtilities.invokeLater(() -> {
            left.setDividerLocation(290);
            track.fitView();
        });
    }

    private JToolBar toolbar() {
        JToolBar tb = new JToolBar();
        tb.setFloatable(false);
        tb.setBorder(new EmptyBorder(4, 8, 4, 8));
        tb.add(button("Open…", "Open a GBZ or GFA pangenome", this::open));
        tb.add(button("Export view…", "Save what the main view shows as PNG (any DPI) or PDF", this::exportView));
        tb.add(button("Reads…", "Show reads aligned to this graph (GAM, GAF, BAM, SAM) and see which genomes fit them (Ctrl+R)", this::loadReads));
        tb.addSeparator();
        pieceBox.setMaximumSize(new Dimension(260, 28));
        pieceBox.setToolTipText("This graph holds separate pieces (for example one per taxon); pick the one to show");
        pieceBox.addActionListener(e -> { if (!fillingPieces) openPiece(pieceBox.getSelectedIndex()); });
        tb.add(pieceLabel);
        tb.add(pieceBox);
        tb.addSeparator();
        JLabel go = new JLabel("Go to ");
        tb.add(go);
        JTextField where = new JTextField(16);
        where.setMaximumSize(new Dimension(220, 28));
        where.setToolTipText("A position (263, 315.1), a range (16024-16569), a gene (ND5, 12S in human mtDNA), a haplotype or a clade name");
        where.addActionListener(e -> goTo(where.getText()));
        tb.add(where);
        tb.addSeparator();
        tb.add(button("Fit", "Show the whole genome (F)", () -> track.fitView()));
        tb.add(button("◂ Diff", "Previous difference of the selected haplotype (P)", () -> track.jumpDeviation(-1)));
        tb.add(button("Diff ▸", "Next difference of the selected haplotype (N)", () -> track.jumpDeviation(1)));
        tb.addSeparator();
        wheelButton.setFocusable(false);
        wheelButton.addActionListener(e -> setWheel(wheelButton.isSelected()));
        tb.add(wheelButton);
        updatePieces();
        return tb;
    }

    private JPanel statusBar() {
        JPanel p = new JPanel(new BorderLayout());
        p.setBorder(new EmptyBorder(3, 10, 3, 10));
        hint.setForeground(Theme.PANEL_HEAD);
        p.add(hint, BorderLayout.CENTER);
        p.add(validity, BorderLayout.EAST);
        return p;
    }

    /** True when the graph itself is circular (it closes from its end back to its start). */
    private boolean circular() { return ed.pg().hasWrapEdge(); }

    /**
     * The main view follows the graph: a circular graph opens as the wheel, a linear one as the strip of strands.
     * A circular genome can still be unrolled into the strip (and back).
     */
    private void updateCircular() {
        boolean c = circular();
        wheelButton.setEnabled(c);
        wheelItem.setEnabled(c);
        wheelButton.setToolTipText(c ? "Circular graph: show it as a wheel, or unroll it into a strip (Ctrl+W)"
                : "The graph is linear, so it is shown as a strip");
        if (chooseView) { // a newly opened graph; another backbone keeps the view the user picked
            chooseView = false;
            setWheel(c);
        } else if (!c && wheelOn) setWheel(false);
    }

    private void updatePieces() {
        boolean on = pieces != null;
        pieceLabel.setVisible(on);
        pieceBox.setVisible(on);
    }

    private void setWheel(boolean on) {
        if (on && !circular()) on = false;
        wheelOn = on;
        wheelButton.setSelected(on);
        wheelItem.setSelected(on);
        centerCards.show(centerDeck, on ? "wheel" : "strands");
        (on ? wheel : track).requestFocusInWindow();
        if (on && isShowing()) hint("Wheel: drag to turn it, scroll to zoom what is under the needle, double-click to bring a spot to the top");
    }

    void hint(String s) {
        hint.setText(s);
        hint.setForeground(s.startsWith("✗") ? Theme.BAD : Theme.PANEL_HEAD);
    }

    private void updateValidity() {
        long e = ed.errorCount();
        validity.setText(e == 0 ? "● valid pangenome" : "● " + e + (e == 1 ? " problem" : " problems"));
        validity.setForeground(e == 0 ? Theme.OK : Theme.BAD);
    }

    private void updateTitle() {
        String name = ed.file != null ? ed.file.getName() : "untitled";
        if (pieces != null && pieceBox.getSelectedIndex() >= 0) name += " · " + pieces.name(pieceBox.getSelectedIndex());
        setTitle(name + " — PanOgraphics");
    }

    private static JButton button(String text, String tip, Runnable r) {
        JButton b = new JButton(text);
        b.setToolTipText(tip);
        b.setFocusable(false);
        b.addActionListener(e -> r.run());
        return b;
    }

    // ------------------------------------------------------------------ menus

    private JMenuBar menus() {
        int mod = Toolkit.getDefaultToolkit().getMenuShortcutKeyMaskEx();
        JMenuBar mb = new JMenuBar();
        JMenu file = new JMenu("File");
        file.add(item("Open…", KeyStroke.getKeyStroke(KeyEvent.VK_O, mod), this::open, false));
        file.add(item("Load tree (Newick)…", null, this::loadTree, true));
        file.add(item("Load track (bedGraph)…", null, this::loadTrack, true));
        file.add(item("Load reads (GAM, GAF, BAM, SAM)…", KeyStroke.getKeyStroke(KeyEvent.VK_R, mod), this::loadReads, true));
        file.add(item("Clear reads", null, () -> ed.setReads(null, null), true));
        file.addSeparator();
        JMenu export = new JMenu("Export");
        export.add(item("View as PNG…", KeyStroke.getKeyStroke(KeyEvent.VK_E, mod), () -> exportView(false), true));
        export.add(item("View as PDF…", KeyStroke.getKeyStroke(KeyEvent.VK_E, mod | InputEvent.SHIFT_DOWN_MASK), () -> exportView(true), true));
        export.addSeparator();
        export.add(item("Selected haplotypes as FASTA…", null, () -> exportFasta(ed.selectedIndexes()), true));
        export.add(item("All haplotypes as FASTA…", null, () -> exportFasta(all()), true));
        export.add(item("Selected haplotypes as HSD (HaploGrep)…", null, () -> exportHsd(ed.selectedIndexes()), true));
        export.add(item("All haplotypes as HSD (HaploGrep)…", null, () -> exportHsd(all()), true));
        export.add(item("Tree as Newick…", null, this::exportTree, true));
        needsModel.add(export);
        file.add(export);
        file.addSeparator();
        file.add(item("Quit", KeyStroke.getKeyStroke(KeyEvent.VK_Q, mod), this::quit, false));

        JMenu select = new JMenu("Select");
        select.add(item("Find haplotype…", KeyStroke.getKeyStroke(KeyEvent.VK_F, mod), () -> haps.focusSearch(), true));
        select.add(item("Select nothing", KeyStroke.getKeyStroke(KeyEvent.VK_ESCAPE, 0), () -> ed.clearSelection(), true));

        JMenu view = new JMenu("View");
        view.add(item("Whole genome", null, () -> track.fitView(), true));
        wheelItem.setAccelerator(KeyStroke.getKeyStroke(KeyEvent.VK_W, mod));
        wheelItem.addActionListener(e -> setWheel(wheelItem.isSelected()));
        needsModel.add(wheelItem);
        view.add(wheelItem);
        view.addSeparator();
        view.add(item("Next difference", null, () -> track.jumpDeviation(1), true));
        view.add(item("Previous difference", null, () -> track.jumpDeviation(-1), true));
        view.add(item("Use selected haplotype as backbone", null, () -> useAsBackbone(ed.focusIndex()), true));
        view.add(item("Use another backbone…", null, this::chooseBackbone, true));
        view.add(item("Numbering (reference)…", null, this::chooseReference, true));
        JMenu genes = new JMenu("Go to gene");
        for (String g : new String[]{"D-loop", "12S rRNA", "16S rRNA", "ND1", "ND2", "COX1", "COX2", "ATP8", "ATP6", "COX3", "ND3", "ND4L", "ND4", "ND5", "ND6", "CYTB"})
            genes.add(item(g, null, () -> goTo(g), true));
        needsModel.add(genes);
        view.add(genes);

        JMenu help = new JMenu("Help");
        help.add(item("How to use", KeyStroke.getKeyStroke(KeyEvent.VK_F1, 0), this::showHelp, false));
        help.add(item("About", null, () -> JOptionPane.showMessageDialog(this,
                "<html><b>PanOgraphics</b><br>A gooey viewer for pangenome graphs.<br>"
                        + "Reads GBZ and GFA graphs, and reads aligned to them (GAM, GAF, BAM, SAM);<br>exports the view as PNG or PDF, and genomes as FASTA, HaploGrep HSD and Newick.<br>"
                        + "Sister project of DemeOgraphics.</html>", "About", JOptionPane.INFORMATION_MESSAGE), false));
        mb.add(file);
        mb.add(select);
        mb.add(view);
        mb.add(help);
        return mb;
    }

    private JMenuItem item(String text, KeyStroke ks, Runnable r, boolean model) {
        JMenuItem it = new JMenuItem(text);
        if (ks != null) it.setAccelerator(ks);
        it.addActionListener(e -> r.run());
        if (model) needsModel.add(it);
        return it;
    }

    private void enableModelItems(boolean on) {
        for (JComponent c : needsModel) c.setEnabled(on);
    }

    private JPopupMenu hapMenu() {
        JPopupMenu m = new JPopupMenu();
        int h = ed.focusIndex();
        int[] sel = ed.selectedIndexes();
        JMenuItem head = new JMenuItem(sel.length > 1 ? sel.length + " haplotypes" : h >= 0 ? ed.pg().hap(h).name() : "nothing selected");
        head.setEnabled(false);
        m.add(head);
        m.addSeparator();
        JMenuItem clade = new JMenuItem("Select its clade");
        clade.setEnabled(h >= 0 && ed.pg().tree() != null && ed.pg().tree().tip(ed.pg().hap(h).name()) != null);
        clade.addActionListener(e -> haps.selectParentClade(h));
        m.add(clade);
        JMenuItem bb = new JMenuItem("Use as backbone");
        bb.setEnabled(h >= 0 && sel.length == 1);
        bb.addActionListener(e -> useAsBackbone(h));
        m.add(bb);
        JMenuItem copy = new JMenuItem("Copy mutations");
        copy.setEnabled(h >= 0);
        copy.addActionListener(e -> {
            String t = Notation.join(Notation.describe(ed.pg(), h));
            Toolkit.getDefaultToolkit().getSystemClipboard().setContents(new java.awt.datatransfer.StringSelection(t), null);
            hint("Copied the mutations of " + ed.pg().hap(h).name());
        });
        m.add(copy);
        JMenuItem fa = new JMenuItem("Export FASTA…");
        fa.setEnabled(sel.length > 0);
        fa.addActionListener(e -> exportFasta(sel));
        m.add(fa);
        return m;
    }

    // ------------------------------------------------------------------ actions

    private int[] all() {
        int[] a = new int[ed.pg().hapCount()];
        for (int i = 0; i < a.length; i++) a[i] = i;
        return a;
    }

    void showMutations() { tabs.setSelectedIndex(1); }

    /** For tests and scripting. */
    Session session() { return ed; }

    GooTrack track() { return track; }

    WheelView wheel() { return wheel; }

    void showWheel(boolean on) { setWheel(on); }

    private void goTo(String q) {
        q = q.trim();
        if (q.isEmpty()) return;
        Pangenome p = ed.pg();
        java.util.regex.Matcher range = java.util.regex.Pattern.compile("([\\d.,]+)\\s*[-–:]\\s*([\\d.,]+)").matcher(q);
        if (range.matches()) {
            long a = Loader.parseLabel(p, range.group(1)), b = Loader.parseLabel(p, range.group(2));
            if (a >= 0 && b >= 0) {
                if (b >= a) track.showRange(a, b + 1);
                else hint("✗ " + q + " runs backwards (the genome is circular; split it in two)");
                return;
            }
        }
        long pos = Loader.parseLabel(p, q);
        if (pos >= 0) {
            track.showRange(pos - 25, pos + 26);
            hint(p.label(pos) + (Genes.at(Genes.place(p), pos) != null ? " · " + Genes.at(Genes.place(p), pos) : ""));
            return;
        }
        for (Genes.Placed g : Genes.place(p)) {
            String n = g.f().name().toLowerCase();
            String qq = q.toLowerCase().replace("trna-", "");
            if (n.equals(qq) || (qq.equals("12s") && n.startsWith("12s")) || (qq.equals("16s") && n.startsWith("16s"))
                    || (qq.equals("dloop") && n.equals("d-loop"))) {
                track.showRange(g.from(), g.to());
                return;
            }
        }
        int h = p.hapIndex(q);
        if (h >= 0) {
            ed.selectHap(h);
            return;
        }
        if (p.tree() != null) for (Tree.Node n : p.tree().preorder()) {
            if (!n.isTip() && q.equals(n.name)) {
                List<Integer> hs = new ArrayList<>();
                for (Tree.Node t : p.tree().tipsUnder(n)) { int i = p.hapIndex(t.name); if (i >= 0) hs.add(i); }
                ed.selectHaps(hs, -1, n);
                return;
            }
        }
        hint("✗ Nothing called " + q + ". Try a position like 16519, a range like 16024-16383, a gene like ND5, or a haplotype name.");
    }

    void useAsBackbone(int h) {
        if (h < 0) { hint("✗ Select a haplotype first"); return; }
        String name = ed.pg().hap(h).name();
        Pangenome before = ed.pg();
        int beforeVersion = before.version();
        String ref = referenceSeq != null ? referenceSeq : Loader.rcrs();
        String refName = referenceName;
        runBusy("Rebuilding around " + name + "…", () -> {
            Pangenome after = SiteBuilder.build(new Session.ModelSource(before), h, s -> {});
            after.setSource(before.source());
            if (ref != null && after.length() > ref.length() * 0.9 && after.length() < ref.length() * 1.1)
                after.setCoords(CoordMap.align(after.backboneSeq(), ref, refName));
            return after;
        }, r -> {
            if (ed.pg() != before || before.version() != beforeVersion) { hint("✗ The pangenome changed while rebuilding; try again"); return; }
            ed.swapIn((Pangenome) r);
            track.fitView();
            hint(name + " is now the backbone; mutations are read relative to it");
            placeReadsAgain();
        });
    }

    void chooseBackbone() {
        String name = JOptionPane.showInputDialog(this, "<html>Name of the haplotype to use as the backbone.<br>"
                + "Sites and mutations are read relative to it. (H2a2a1 is rCRS in PhyloTree; mt-MRCA is the root.)</html>", ed.pg().backboneName());
        if (name == null) return;
        int h = ed.pg().hapIndex(name.trim());
        if (h < 0) hint("✗ There is no haplotype called " + name);
        else useAsBackbone(h);
    }

    void chooseReference() {
        Object[] options = {"rCRS (built in)", "Load FASTA…", "Backbone positions"};
        int c = JOptionPane.showOptionDialog(this, "<html>Which numbering should positions and mutations use?<br>"
                        + "The backbone is aligned to the reference; inserted bases get labels like 315.1.</html>", "Numbering",
                JOptionPane.DEFAULT_OPTION, JOptionPane.QUESTION_MESSAGE, null, options, options[0]);
        if (c == 0) {
            referenceName = "rCRS";
            referenceSeq = Loader.rcrs();
        } else if (c == 1) {
            File f = chooseFile("Reference FASTA", false, "FASTA", "fa", "fasta", "fna", "gz");
            if (f == null) return;
            try {
                Fasta.Record r = Fasta.read(f.toPath()).get(0);
                referenceName = r.name();
                referenceSeq = r.seq();
            } catch (IOException | RuntimeException e) {
                hint("✗ " + e.getMessage());
                return;
            }
        } else if (c == 2) {
            ed.setCoords(null);
            hint("Positions now count along the backbone " + ed.pg().backboneName());
            return;
        } else return;
        CoordMap m = CoordMap.align(ed.pg().backboneSeq(), referenceSeq, referenceName);
        if (m == null) hint("✗ The backbone is too different from " + referenceName + " to borrow its numbering");
        else {
            ed.setCoords(m);
            hint(String.format("Positions now use %s numbering (%.2f%% identical)", referenceName, m.identity() * 100));
        }
    }

    // ------------------------------------------------------------------ files

    private File chooseFile(String title, boolean save, String desc, String... exts) {
        JFileChooser fc = new JFileChooser(lastDir);
        fc.setDialogTitle(title);
        if (exts.length > 0) fc.setFileFilter(new FileNameExtensionFilter(desc, exts));
        int r = save ? fc.showSaveDialog(this) : fc.showOpenDialog(this);
        if (r != JFileChooser.APPROVE_OPTION) return null;
        lastDir = fc.getSelectedFile().getParentFile();
        return fc.getSelectedFile();
    }

    private void open() {
        File f = chooseFile("Open pangenome", false, "Pangenome graphs (GBZ, GFA)", "gbz", "gfa", "gz");
        if (f != null) load(f);
    }

    public void load(File f) {
        runBusy("Opening " + f.getName() + "…", () -> Loader.load(f.toPath(), null, this::progress), r -> {
            Loader.Result res = (Loader.Result) r;
            pieces = res.pieces();
            fillingPieces = true;
            pieceBox.removeAllItems();
            if (pieces != null) {
                for (int i = 0; i < pieces.size(); i++) pieceBox.addItem(pieces.name(i) + "  (" + pieces.genomes(i) + ")");
                pieceBox.setSelectedIndex(res.piece());
            }
            fillingPieces = false;
            if (ed != null) ed.setReads(null, null); // reads belong to the graph they were aligned to
            show(res, f);
            lastDir = f.getAbsoluteFile().getParentFile();
        });
    }

    /** Shows another piece of a graph made of separate pieces. */
    private void openPiece(int i) {
        if (pieces == null || i < 0 || ed == null) return;
        Loader.Pieces ps = pieces;
        File f = ed.file;
        runBusy("Opening " + ps.name(i) + "…", () -> Loader.openPiece(ps, i, null, this::progress), r -> show((Loader.Result) r, f));
    }

    private void show(Loader.Result res, File f) {
        referenceName = "rCRS";
        referenceSeq = null;
        chooseView = true;
        if (ed == null) buildWorkspace(res.pg());
        else ed.load(res.pg(), f);
        ed.file = f;
        track.setTracks(res.tracks());
        track.fitView();
        updatePieces();
        updateTitle();
        hint("Opened " + f.getName() + (res.notes().isEmpty() ? "" : " · " + String.join(" · ", res.notes())));
        placeReadsAgain();
    }

    // ------------------------------------------------------------------ reads

    void loadReads() {
        if (ed == null) { hint("✗ Open a graph first, then the reads aligned to it"); return; }
        File f = chooseFile("Load reads", false, "Aligned reads (GAM, GAF, BAM, SAM)", "gam", "gaf", "bam", "sam", "gz");
        if (f != null) loadReads(f);
    }

    void loadReads(File f) {
        Pangenome p = ed.pg();
        runBusy("Placing the reads of " + f.getName() + "…", () -> Loader.loadReads(p, f.toPath(), this::progress), r -> {
            if (ed.pg() != p) { hint("✗ The graph changed while the reads were placed; load them again"); return; }
            ReadSet rs = (ReadSet) r;
            ed.setReads(rs, f.toPath());
            tabs.setSelectedIndex(2);
            List<ReadSet.Fit> fits = rs.fits();
            String best = fits.isEmpty() || rs.size() == 0 ? "" : " · best fit: " + p.hap(fits.get(0).hap()).name();
            hint(rs.describe() + best);
            if (rs.size() == 0 && pieces != null) {
                int[] per = readsByPiece(rs);
                int top = 0;
                for (int i = 1; i < per.length; i++) if (per[i] > per[top]) top = i;
                if (per[top] > 0) {
                    hint(String.format("None of these reads lie on this piece; most (%,d) lie on %s, so it is opened", per[top], pieces.name(top)));
                    selectPiece(top);
                }
            }
        });
    }

    /** After another piece or backbone is shown, the reads are placed on it again (in the background). */
    private void placeReadsAgain() {
        java.nio.file.Path file = ed.readsFile();
        if (file == null || ed.reads() != null) return;
        Pangenome p = ed.pg();
        SwingUtilities.invokeLater(() -> runBusy("Placing the reads again…", () -> Loader.loadReads(p, file, s -> {}), r -> {
            if (ed.pg() == p) {
                ReadSet rs = (ReadSet) r;
                ed.setReads(rs, file);
                hint(rs.describe());
            }
        }));
    }

    /** Reads per piece for reads that lie on other pieces, or null when the graph is one piece or all reads are here. */
    int[] readsByPiece(ReadSet rs) {
        if (pieces == null || rs.elsewhere == 0) return null;
        return pieces.countByPiece(rs.elsewhereNodes());
    }

    String pieceName(int i) { return pieces == null ? "" : pieces.name(i); }

    /** Shows piece {@code i} (through the piece box, which opens it). */
    void selectPiece(int i) {
        if (pieces == null || i < 0 || i >= pieces.size()) return;
        if (pieceBox.getSelectedIndex() == i) return;
        pieceBox.setSelectedIndex(i);
    }

    private static boolean isReadsFile(File f) {
        return f.getName().toLowerCase().matches(".*\\.(gam|gaf|bam|sam)(\\.gz)?$");
    }

    private void progress(String s) { SwingUtilities.invokeLater(() -> welcome.status(s)); }

    interface Work { Object run() throws Exception; }

    /** Runs slow work off the event thread, with the goo loading screen when nothing is open yet. */
    private void runBusy(String what, Work work, java.util.function.Consumer<Object> done) {
        if (busy) { hint("✗ Still busy: " + welcome.status); return; }
        busy = true;
        pieceBox.setEnabled(false);
        if (ed == null) { cards.show(deck, "welcome"); welcome.loading(true); }
        welcome.status(what);
        hint(what);
        setCursor(Cursor.getPredefinedCursor(Cursor.WAIT_CURSOR));
        new SwingWorker<Object, Void>() {
            @Override protected Object doInBackground() throws Exception { return work.run(); }

            @Override protected void done() {
                busy = false;
                pieceBox.setEnabled(true);
                setCursor(Cursor.getDefaultCursor());
                welcome.loading(false);
                try {
                    done.accept(get());
                } catch (Exception e) {
                    Throwable c = e.getCause() != null ? e.getCause() : e;
                    String msg = c.getMessage() != null ? c.getMessage() : c.toString();
                    hint("✗ " + msg);
                    welcome.status("✗ " + msg);
                    if (ed == null) JOptionPane.showMessageDialog(MainFrame.this, msg, "Could not open", JOptionPane.ERROR_MESSAGE);
                }
            }
        }.execute();
    }

    private void loadTree() {
        File f = chooseFile("Load tree", false, "Newick", "nwk", "newick", "treefile", "tree", "tre");
        if (f == null) return;
        try {
            Tree t = Tree.parse(Files.readString(f.toPath(), StandardCharsets.UTF_8));
            TreeLink.Result r = TreeLink.link(ed.pg(), t);
            ed.setTree(t);
            hint("Tree loaded: " + r.summary());
        } catch (IOException | IllegalArgumentException e) {
            hint("✗ " + e.getMessage());
        }
    }

    private void loadTrack() {
        File f = chooseFile("Load track", false, "bedGraph", "bedgraph", "bg", "tsv", "txt", "bed");
        if (f == null) return;
        try {
            List<Track> ts = new ArrayList<>(track.tracks);
            ts.add(Track.read(f.toPath()));
            track.setTracks(ts);
            hint("Track loaded");
        } catch (IOException e) {
            hint("✗ " + e.getMessage());
        }
    }

    void exportFasta(int[] hs) {
        if (hs.length == 0) { hint("✗ Select haplotypes first"); return; }
        File f = chooseFile("Export FASTA", true, "FASTA", "fa", "fasta");
        if (f == null) return;
        Pangenome p = ed.pg();
        runBusy("Writing " + f.getName() + "…", () -> {
            try (Writer w = Files.newBufferedWriter(f.toPath(), StandardCharsets.UTF_8)) {
                for (int h : hs) Fasta.write(w, p.hap(h).name(), p.sequence(h));
            }
            return null;
        }, r -> hint("Wrote " + hs.length + " genomes to " + f.getName()));
    }

    void exportHsd(int[] hs) {
        if (hs.length == 0) { hint("✗ Select haplotypes first"); return; }
        if (ed.pg().coords() == null || !"rCRS".equals(ed.pg().coords().name()))
            hint("Note: positions are not in rCRS numbering, so HaploGrep may misread this file");
        File f = chooseFile("Export HSD", true, "HaploGrep HSD", "hsd", "txt");
        if (f == null) return;
        Pangenome p = ed.pg();
        runBusy("Writing " + f.getName() + "…", () -> {
            Files.writeString(f.toPath(), Hsd.write(p, hs), StandardCharsets.UTF_8);
            return null;
        }, r -> hint("Wrote " + hs.length + " profiles to " + f.getName() + " (N placeholders left out)"));
    }

    private void exportTree() {
        if (ed.pg().tree() == null) { hint("✗ No tree is loaded"); return; }
        File f = chooseFile("Export tree", true, "Newick", "nwk", "newick");
        if (f == null) return;
        try {
            Files.writeString(f.toPath(), ed.pg().tree().toNewick(), StandardCharsets.UTF_8);
            hint("Wrote " + f.getName());
        } catch (IOException e) {
            hint("✗ " + e.getMessage());
        }
    }

    private void exportView() {
        Object[] options = {"PNG…", "PDF…", "Cancel"};
        int c = JOptionPane.showOptionDialog(this, "<html>Save what the main view shows.<br>PNG is a picture at the resolution you choose;"
                        + " PDF keeps lines and text sharp at any size.</html>", "Export view",
                JOptionPane.DEFAULT_OPTION, JOptionPane.QUESTION_MESSAGE, null, options, options[0]);
        if (c == 0) exportView(false);
        else if (c == 1) exportView(true);
    }

    private int exportDpi = 300;

    /** Saves the main view (the strip or the wheel, as on screen, without the hover label) as PDF or PNG. */
    private void exportView(boolean pdf) {
        JComponent view = wheelOn ? wheel : track;
        int w = view.getWidth(), h = view.getHeight();
        if (w <= 0 || h <= 0) { hint("✗ The view has no size yet"); return; }
        int dpi = exportDpi;
        if (!pdf) {
            JSpinner sp = new JSpinner(new SpinnerNumberModel(exportDpi, 36, 2400, 50));
            JLabel size = new JLabel();
            Runnable upd = () -> {
                int d = (Integer) sp.getValue();
                size.setText(String.format("<html>%d × %d pixels, %.1f × %.1f in (%.0f × %.0f mm) at %d DPI</html>",
                        Math.round(w * d / 96.0), Math.round(h * d / 96.0), w / 96.0, h / 96.0, w / 96.0 * 25.4, h / 96.0 * 25.4, d));
            };
            sp.addChangeListener(e -> upd.run());
            upd.run();
            JPanel p = new JPanel(new BorderLayout(6, 6));
            JPanel row = new JPanel(new FlowLayout(FlowLayout.LEFT, 4, 0));
            row.add(new JLabel("Resolution (DPI):"));
            row.add(sp);
            p.add(row, BorderLayout.NORTH);
            p.add(size, BorderLayout.CENTER);
            p.add(new JLabel("<html><small>The picture has the view's size on screen; a higher DPI makes it sharper, not larger.</small></html>"), BorderLayout.SOUTH);
            if (JOptionPane.showConfirmDialog(this, p, "Export view as PNG", JOptionPane.OK_CANCEL_OPTION, JOptionPane.PLAIN_MESSAGE) != JOptionPane.OK_OPTION) return;
            dpi = exportDpi = (Integer) sp.getValue();
        }
        String ext = pdf ? "pdf" : "png";
        File f = chooseFile("Export view as " + ext.toUpperCase(), true, pdf ? "PDF document" : "PNG image", ext);
        if (f == null) return;
        if (!f.getName().toLowerCase().endsWith("." + ext)) f = new File(f.getPath() + "." + ext);
        if (f.exists() && JOptionPane.showConfirmDialog(this, f.getName() + " exists. Replace it?", "Export",
                JOptionPane.OK_CANCEL_OPTION) != JOptionPane.OK_OPTION) return;
        java.util.function.Consumer<Graphics2D> painter = g -> {
            if (view == wheel) wheel.paintView(g);
            else track.paintView(g);
        };
        try {
            // painted here, on the event thread, because the views are not thread-safe; it takes a second at most
            setCursor(Cursor.getPredefinedCursor(Cursor.WAIT_CURSOR));
            if (pdf) PdfExport.write(f.toPath(), w, h, painter);
            else PngExport.write(PngExport.render(w, h, dpi, painter), f.toPath(), dpi);
            hint("Wrote " + f.getName() + (pdf ? "" : " (" + dpi + " DPI)"));
        } catch (IOException | RuntimeException e) {
            hint("✗ " + e.getMessage());
        } catch (OutOfMemoryError e) {
            hint("✗ Not enough memory for that picture; choose a lower DPI");
        } finally {
            setCursor(Cursor.getDefaultCursor());
        }
    }

    private void quit() {
        dispose();
        System.exit(0);
    }

    private void installDrop(JComponent c) {
        c.setTransferHandler(new TransferHandler() {
            @Override public boolean canImport(TransferSupport s) { return s.isDataFlavorSupported(DataFlavor.javaFileListFlavor); }

            @SuppressWarnings("unchecked")
            @Override public boolean importData(TransferSupport s) {
                try {
                    List<File> files = (List<File>) s.getTransferable().getTransferData(DataFlavor.javaFileListFlavor);
                    if (!files.isEmpty()) {
                        if (ed != null && isReadsFile(files.get(0))) loadReads(files.get(0));
                        else load(files.get(0));
                    }
                    return true;
                } catch (Exception e) {
                    return false;
                }
            }
        });
    }

    private void showHelp() {
        JEditorPane p = new JEditorPane("text/html", Help.HTML);
        p.setEditable(false);
        p.setCaretPosition(0);
        JScrollPane sp = new JScrollPane(p);
        sp.setPreferredSize(new Dimension(620, 560));
        JOptionPane.showMessageDialog(this, sp, "How to use PanOgraphics", JOptionPane.PLAIN_MESSAGE);
    }

    // ------------------------------------------------------------------ welcome

    /** Shown before anything is open, and while a file loads: goo drops falling into a ring. */
    private final class Welcome extends JComponent {
        String status = "Open a pangenome graph (GBZ or GFA) — or drop one here";
        private boolean loading;
        private double clock;
        private final javax.swing.Timer t = new javax.swing.Timer(30, e -> { clock += 0.03; repaint(); });

        Welcome() {
            setLayout(null);
            JButton open = new JButton("Open…");
            open.addActionListener(e -> open());
            open.setBounds(0, 0, 120, 32);
            add(open);
            addComponentListener(new ComponentAdapter() {
                @Override public void componentResized(ComponentEvent e) { open.setLocation(getWidth() / 2 - 60, getHeight() / 2 + 150); }
            });
            t.start();
        }

        void status(String s) { status = s; repaint(); }

        void loading(boolean on) {
            loading = on;
            for (Component c : getComponents()) c.setVisible(!on);
            if (on) t.start();
        }

        @Override protected void paintComponent(Graphics g0) {
            Graphics2D g = (Graphics2D) g0.create();
            Theme.hints(g);
            int w = getWidth(), h = getHeight();
            g.setPaint(new LinearGradientPaint(0, 0, 0, h, new float[]{0f, 1f}, new Color[]{Theme.SKY_TOP, Theme.SKY_LOW}));
            g.fillRect(0, 0, w, h);
            double cx = w / 2.0, cy = h / 2.0 - 30, r = 90;
            g.setStroke(new BasicStroke(16f));
            g.setColor(new Color(0, 0, 0, 80));
            g.draw(new java.awt.geom.Ellipse2D.Double(cx - r, cy - r + 3, 2 * r, 2 * r));
            g.setStroke(new BasicStroke(13f));
            for (int i = 0; i < 12; i++) {
                double a0 = i * 30 + (loading ? clock * 120 : 0);
                g.setColor(Theme.PALETTE[i % Theme.PALETTE.length]);
                g.draw(new java.awt.geom.Arc2D.Double(cx - r, cy - r, 2 * r, 2 * r, a0, 31, java.awt.geom.Arc2D.OPEN));
            }
            double wob = Math.sin(clock * 3) * 3;
            g.setColor(new Color(0xEDE7FF));
            g.setFont(getFont().deriveFont(Font.BOLD, 30f));
            FontMetrics fm = g.getFontMetrics();
            String title = "PanOgraphics";
            g.drawString(title, (float) (cx - fm.stringWidth(title) / 2.0), (float) (cy + 10 + wob * 0.3));
            g.setFont(getFont().deriveFont(13f));
            fm = g.getFontMetrics();
            g.setColor(Theme.MUTED);
            String sub = "a gooey viewer for pangenomes";
            g.drawString(sub, (float) (cx - fm.stringWidth(sub) / 2.0), (float) cy + 34);
            g.setColor(new Color(0xD9D3F2));
            g.drawString(status, (float) (cx - fm.stringWidth(status) / 2.0), (float) (cy + r + 60));
            g.dispose();
        }
    }
}

package panographics.ui;

import panographics.model.*;

import javax.swing.*;
import javax.swing.border.EmptyBorder;
import javax.swing.table.AbstractTableModel;
import javax.swing.table.DefaultTableCellRenderer;
import java.awt.*;
import java.util.*;
import java.util.List;

/** Exact values for whatever is selected: a site and its alleles, a haplotype, a clade, or the whole pangenome. */
public final class Inspector extends JPanel {
    private final Session ed;
    private final GooTrack track;
    private final MainFrame frame;
    private final JPanel body = new JPanel();
    private final javax.swing.Timer refresh;

    public Inspector(Session ed, GooTrack track, MainFrame frame) {
        super(new BorderLayout());
        this.ed = ed;
        this.track = track;
        this.frame = frame;
        body.setLayout(new BoxLayout(body, BoxLayout.Y_AXIS));
        body.setBorder(new EmptyBorder(10, 12, 12, 12));
        JScrollPane sp = new JScrollPane(new Scrollable(body));
        sp.setBorder(null);
        sp.getVerticalScrollBar().setUnitIncrement(16);
        add(sp, BorderLayout.CENTER);
        refresh = new javax.swing.Timer(80, e -> rebuild());
        refresh.setRepeats(false);
        ed.onModel(refresh::restart);
        ed.onSelection(refresh::restart);
        rebuild();
    }

    /** A panel that tracks the viewport width so text wraps. */
    private static final class Scrollable extends JPanel implements javax.swing.Scrollable {
        Scrollable(JComponent c) { super(new BorderLayout()); add(c, BorderLayout.NORTH); }
        @Override public Dimension getPreferredScrollableViewportSize() { return getPreferredSize(); }
        @Override public int getScrollableUnitIncrement(Rectangle r, int o, int d) { return 16; }
        @Override public int getScrollableBlockIncrement(Rectangle r, int o, int d) { return 120; }
        @Override public boolean getScrollableTracksViewportWidth() { return true; }
        @Override public boolean getScrollableTracksViewportHeight() { return false; }
    }

    private Pangenome pg() { return ed.pg(); }

    private void rebuild() {
        body.removeAll();
        int s = ed.selectedSiteIndex();
        if (s >= 0) siteSection(s);
        if (ed.selected().size() > 1) cladeSection();
        else if (ed.focus() != null) hapSection(ed.focusIndex());
        if (s < 0 && ed.selected().isEmpty()) modelSection();
        body.add(Box.createVerticalGlue());
        body.revalidate();
        body.repaint();
    }

    // ------------------------------------------------------------------ sections

    private void modelSection() {
        Pangenome p = pg();
        title("Pangenome");
        text("Click a strand, a drip or a haplotype to inspect it here.", 12f, Theme.PANEL_TEXT);
        gap(8);
        head("SOURCE");
        text(p.source(), 12f, Theme.PANEL_TEXT);
        gap(6);
        head("BACKBONE");
        text(p.backboneName() + " · " + String.format("%,d", p.length()) + " bp · positions in " + p.numbering() + " numbering"
                + (p.coords() != null ? String.format(" (%.2f%% identical)", p.coords().identity() * 100) : ""), 12f, Theme.PANEL_TEXT);
        row(button("Use another backbone…", frame::chooseBackbone), button("Numbering…", frame::chooseReference));
        gap(6);
        head("AT A GLANCE");
        int alleles = 0;
        for (Site site : p.sites()) alleles += site.alleleCount();
        int dev = 0;
        if (p.hapCount() > 0) {
            long sum = 0;
            int n = Math.min(p.hapCount(), 400);
            for (int i = 0; i < n; i++) sum += track.deviations(i * p.hapCount() / n).length;
            dev = (int) Math.round(sum / (double) n);
        }
        text(String.format("%,d haplotypes · %,d variable sites · %,d alleles", p.hapCount(), p.normalSites(), alleles)
                + (p.siteCount() > p.normalSites() ? " · " + (p.siteCount() - p.normalSites()) + " places where private ends leave" : "")
                + String.format(" · a typical haplotype differs from the backbone at about %d sites", dev)
                + (p.tree() != null ? String.format(" · tree with %,d tips", p.tree().tipCount()) : " · no tree loaded"), 12f, Theme.PANEL_TEXT);
        gap(10);
        head("HOW TO USE");
        text("<b>Click</b> a haplotype or clade on the left: it lights up as a gold thread (or cyan for a clade) and appears as a row at the bottom.<br>"
                + "<b>Scroll</b> to zoom, <b>drag</b> to pan, click the <b>ring</b> to jump. Type a position, gene or name in <b>Go to</b>.<br>"
                + "A circular graph opens as a <b>wheel</b>: drag to turn it; the spot under the needle is magnified as you zoom.<br>"
                + "<b>Click</b> a strand or drip to inspect it; <b>right-click</b> to select its carriers. The <b>Mutations</b> tab lists the gold haplotype's differences.<br>"
                + "<b>N</b> / <b>P</b> jump between the focus haplotype's differences. <b>Export view</b> saves the main view as PNG or PDF.<br>"
                + "<b>Reads…</b> shows reads aligned to the graph (GAM, GAF, BAM, SAM) under the goo; the <b>Reads</b> tab says which genomes fit them.", 12f, Theme.PANEL_TEXT);
    }

    private void siteSection(int s) {
        Pangenome p = pg();
        Site site = p.site(s);
        long st = p.siteStart(s), en = p.siteEnd(s);
        String where = site.tail() ? "after " + p.label(st - 1) : en - st <= 1 ? p.label(st) : en == st ? "between " + p.label(st - 1) + " and " + p.label(st)
                : p.label(st) + "–" + p.label(en - 1);
        title(site.tail() ? "Private ends " + where : "Site " + where);
        String gene = Genes.at(Genes.place(p), st);
        int other = 0;
        for (int a = 0; a < site.alleleCount(); a++) if (a != site.ref()) other += site.allele(a).count();
        text((gene != null ? gene + " · " : "") + site.alleleCount() + " alleles · " + String.format("%,d", other) + " of "
                + String.format("%,d", p.hapCount()) + " haplotypes differ from the backbone"
                + ((site.flags() & Site.FLAG_COMPLEX) != 0 ? " · complex (paths revisit backbone nodes here)" : ""), 12f, Theme.PANEL_TEXT);
        panographics.model.ReadSet rs = ed.reads();
        if (rs != null && !site.tail()) {
            int novel = rs.support(s, panographics.model.ReadSet.NOVEL);
            text(rs.siteReads(s) == 0 ? "No read spans this site." : String.format("<b>%,d reads</b> span this site (column Reads)", rs.siteReads(s))
                    + (novel > 0 ? String.format("; <b>%,d</b> take a way no genome takes", novel) : ""), 12f, new Color(0x1E7F76));
        }
        gap(6);
        BitSet sel = ed.selectedBits();
        int[] selCounts = sel.isEmpty() ? null : ed.alleleCounts(s, sel);
        AlleleTable model = new AlleleTable(s, selCounts);
        JTable table = new JTable(model);
        table.setRowHeight(22);
        table.setFillsViewportHeight(false);
        table.getColumnModel().getColumn(0).setMaxWidth(26);
        table.getColumnModel().getColumn(0).setCellRenderer(new DefaultTableCellRenderer() {
            @Override public Component getTableCellRendererComponent(JTable t, Object v, boolean sel, boolean foc, int r, int c) {
                super.getTableCellRendererComponent(t, "", sel, foc, r, c);
                setBackground(rowColor(s, r));
                return this;
            }
        });
        table.getColumnModel().getColumn(2).setPreferredWidth(70);
        table.getColumnModel().getColumn(3).setPreferredWidth(50);
        table.getSelectionModel().setSelectionMode(ListSelectionModel.SINGLE_SELECTION);
        if (ed.selectedAllele() >= 0 && ed.selectedAllele() < site.alleleCount()) table.setRowSelectionInterval(ed.selectedAllele(), ed.selectedAllele());
        table.getSelectionModel().addListSelectionListener(e -> {
            if (e.getValueIsAdjusting()) return;
            int r = table.getSelectedRow();
            if (r >= 0 && r != ed.selectedAllele()) SwingUtilities.invokeLater(() -> ed.selectSite(s, r));
        });
        JScrollPane sp = new JScrollPane(table);
        sp.setAlignmentX(LEFT_ALIGNMENT);
        int h = Math.min(260, 26 + 22 * site.alleleCount());
        sp.setPreferredSize(new Dimension(300, h));
        sp.setMaximumSize(new Dimension(Integer.MAX_VALUE, h));
        body.add(sp);
        gap(6);
        int a = ed.selectedAllele();
        JButton carriers = button("Select carriers", () -> {
            if (a >= 0) ed.selectHaps(site.carriers(a, p.hapCount()), -1, null);
        });
        carriers.setEnabled(a >= 0 && site.allele(a).count() > 0);
        row(carriers);
        if (a >= 0) {
            gap(6);
            head("SEQUENCE OF THE SELECTED ALLELE");
            JTextArea seq = new JTextArea(site.allele(a).seq.isEmpty() ? "(empty: the bases are deleted)" : site.allele(a).seq);
            seq.setLineWrap(true);
            seq.setEditable(false);
            seq.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 12));
            seq.setRows(Math.min(6, 1 + site.allele(a).seq.length() / 40));
            JScrollPane ss = new JScrollPane(seq);
            ss.setAlignmentX(LEFT_ALIGNMENT);
            ss.setMaximumSize(new Dimension(Integer.MAX_VALUE, 120));
            body.add(ss);
        }
        gap(14);
    }

    private Color rowColor(int s, int a) {
        return track.alleleColor(s, a);
    }

    private final class AlleleTable extends AbstractTableModel {
        final int s;
        final int[] sel;

        AlleleTable(int s, int[] sel) { this.s = s; this.sel = sel; }

        @Override public int getRowCount() { return pg().site(s).alleleCount(); }

        private boolean reads() { return ed.reads() != null; }

        @Override public int getColumnCount() { return (sel == null ? 4 : 5) + (reads() ? 1 : 0); }

        @Override public String getColumnName(int c) {
            if (reads() && c == getColumnCount() - 1) return "Reads";
            return new String[]{"", "Allele", "Bases", "Haplotypes", "Selected"}[c];
        }

        @Override public Object getValueAt(int r, int c) {
            Site site = pg().site(s);
            Allele al = site.allele(r);
            if (reads() && c == getColumnCount() - 1) return ed.reads().support(s, r);
            switch (c) {
                case 1: return r == site.ref() ? "backbone" : track.alleleToken(s, r);
                case 2: return al.seq.isEmpty() ? "–" : abbreviate(al.seq, 16);
                case 3: return al.count();
                case 4: return sel[r];
                default: return "";
            }
        }
    }

    private void hapSection(int h) {
        if (h < 0) return;
        Pangenome p = pg();
        Haplotype hap = p.hap(h);
        title(hap.name());
        String parent = null;
        if (p.tree() != null && p.tree().tip(hap.name()) != null) {
            Tree.Node par = p.tree().tip(hap.name()).parent;
            if (par != null) parent = par.name;
        }
        int[] dev = track.deviations(h);
        int dep = p.departure(h);
        text((p.tree() == null ? "" : parent != null ? "In the tree under " + parent + " · " : p.tree().tip(hap.name()) == null ? "Not in the tree · " : "")
                + dev.length + " sites differ from the backbone (" + p.backboneName() + ")"
                + (dep >= 0 ? " · leaves the backbone for good after " + p.label(p.siteStart(dep) - 1) : "")
                + (hap.complete() ? "" : " · incomplete"), 12f, Theme.PANEL_TEXT);
        panographics.model.ReadSet rs = ed.reads();
        if (rs != null && rs.size() > 0) {
            java.util.List<panographics.model.ReadSet.Fit> fits = rs.fits();
            for (int i = 0; i < fits.size(); i++) if (fits.get(i).hap() == h) {
                panographics.model.ReadSet.Fit f = fits.get(i);
                text(String.format("<b>Fits the reads:</b> #%,d of %,d · %,d read-sites agree, %,d disagree", i + 1, fits.size(), f.agree(), f.conflict()),
                        12f, new Color(0x1E7F76));
                break;
            }
        }
        gap(6);
        head("DIFFERENCES (" + p.numbering() + " numbering)");
        DefaultListModel<String> lm = new DefaultListModel<>();
        List<Integer> sitesOf = new ArrayList<>();
        for (int s : dev) {
            int c = p.site(s).code(h);
            lm.addElement(c >= 0 ? track.alleleToken(s, c) : p.label(p.siteStart(s)) + " unknown");
            sitesOf.add(s);
        }
        JList<String> list = new JList<>(lm);
        list.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 12));
        list.setVisibleRowCount(Math.min(12, Math.max(3, lm.size())));
        list.addListSelectionListener(e -> {
            if (e.getValueIsAdjusting()) return;
            int i = list.getSelectedIndex();
            if (i < 0) return;
            int s = sitesOf.get(i);
            ed.selectSite(s, p.site(s).code(h));
            if (!p.site(s).tail()) track.showRange(p.siteStart(s) - 30, p.siteEnd(s) + 30);
        });
        JScrollPane sp = new JScrollPane(list);
        sp.setAlignmentX(LEFT_ALIGNMENT);
        sp.setMaximumSize(new Dimension(Integer.MAX_VALUE, 260));
        body.add(sp);
        gap(6);
        row(button("Mutation list", frame::showMutations), button("Use as backbone", () -> frame.useAsBackbone(h)));
        row(button("Export FASTA…", () -> frame.exportFasta(new int[]{h})));
    }

    private void cladeSection() {
        Pangenome p = pg();
        int[] haps = ed.selectedIndexes();
        Tree.Node clade = ed.selectedClade();
        title(clade == null ? "Selection" : cladeName(clade));
        text(String.format("%,d haplotypes selected", haps.length) + (ed.focus() != null ? " · following " + ed.focus().name() : ""), 12f, Theme.PANEL_TEXT);
        gap(6);
        BitSet sel = ed.selectedBits();
        List<String> shared = new ArrayList<>(), common = new ArrayList<>();
        for (int s = 0; s < p.siteCount(); s++) {
            Site site = p.site(s);
            int[] c = ed.alleleCounts(s, sel);
            for (int a = 0; a < c.length; a++) {
                if (a == site.ref() || c[a] == 0) continue;
                String t = p.label(p.siteStart(s)) + ": " + track.alleleToken(s, a);
                if (c[a] == haps.length) shared.add(track.alleleToken(s, a));
                else if (c[a] * 2 >= haps.length) common.add(t + " (" + Math.round(100.0 * c[a] / haps.length) + "%)");
            }
        }
        head("SHARED BY ALL (" + shared.size() + ")");
        text(shared.isEmpty() ? "nothing beyond the backbone" : String.join("  ", shared), 12f, new Color(0x1E6E8C));
        gap(6);
        if (!common.isEmpty()) {
            head("IN MOST (" + common.size() + ")");
            text(String.join("<br>", common.subList(0, Math.min(40, common.size()))) + (common.size() > 40 ? "<br>…" : ""), 11.5f, Theme.PANEL_TEXT);
            gap(6);
        }
        row(button("Export FASTA…", () -> frame.exportFasta(haps)), button("Export HSD…", () -> frame.exportHsd(haps)));
    }

    /** A clade's own name, or for generated names (Node123) its shortest tip name, usually its haplogroup. */
    private String cladeName(Tree.Node n) {
        if (n.name != null && !n.name.isEmpty() && !n.name.matches("Node\\d+")) return n.name;
        String best = null;
        if (pg().tree() != null) for (Tree.Node t : pg().tree().tipsUnder(n))
            if (t.name != null && (best == null || t.name.length() < best.length() || t.name.length() == best.length() && t.name.compareTo(best) < 0)) best = t.name;
        return best == null ? "Clade" : best + " clade";
    }

    // ------------------------------------------------------------------ widgets

    static String abbreviate(String s, int n) {
        return s.length() <= n ? s : s.substring(0, n - 1) + "…";
    }

    private void title(String t) {
        JLabel l = new JLabel(t);
        l.setFont(l.getFont().deriveFont(Font.BOLD, 18f));
        l.setAlignmentX(LEFT_ALIGNMENT);
        body.add(l);
        gap(4);
    }

    private void head(String t) {
        JLabel l = new JLabel(t);
        l.setFont(l.getFont().deriveFont(Font.BOLD, 11f));
        l.setForeground(Theme.PANEL_HEAD);
        l.setAlignmentX(LEFT_ALIGNMENT);
        l.setBorder(new EmptyBorder(4, 0, 3, 0));
        body.add(l);
    }

    private void text(String html, float size, Color c) {
        JLabel l = new JLabel("<html><div style='width:280px'>" + html + "</div></html>");
        l.setFont(l.getFont().deriveFont(Font.PLAIN, size));
        l.setForeground(c);
        l.setAlignmentX(LEFT_ALIGNMENT);
        body.add(l);
    }

    private void gap(int h) { body.add(Box.createVerticalStrut(h)); }

    private static JButton button(String t, Runnable r) {
        JButton b = new JButton(t);
        b.setFocusable(false);
        b.addActionListener(e -> r.run());
        return b;
    }

    private void row(JComponent... cs) {
        JPanel p = new JPanel(new FlowLayout(FlowLayout.LEFT, 0, 2));
        p.setAlignmentX(LEFT_ALIGNMENT);
        for (int i = 0; i < cs.length; i++) {
            if (i > 0) p.add(Box.createHorizontalStrut(6));
            p.add(cs[i]);
        }
        p.setMaximumSize(new Dimension(Integer.MAX_VALUE, p.getPreferredSize().height));
        body.add(p);
    }
}

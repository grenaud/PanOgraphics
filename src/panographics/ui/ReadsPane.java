package panographics.ui;

import panographics.model.Pangenome;
import panographics.model.ReadSet;
import panographics.model.Session;
import panographics.model.Site;

import javax.swing.*;
import javax.swing.border.EmptyBorder;
import java.awt.*;
import java.awt.event.MouseAdapter;
import java.awt.event.MouseEvent;
import java.awt.geom.Ellipse2D;
import java.awt.geom.RoundRectangle2D;
import java.util.ArrayList;
import java.util.List;
import java.util.function.IntConsumer;

/**
 * The Reads tab: what the loaded reads say. A leaderboard of the genomes that explain them best, the sites where the
 * reads disagree among themselves (a mixture, heteroplasmy or contamination), and the other pieces some reads land on.
 */
final class ReadsPane extends JPanel {
    private final Session ed;
    private final GooTrack track;
    private final MainFrame frame;
    private final JPanel body = new JPanel();
    private final javax.swing.Timer refresh;
    private ReadSet shown;

    ReadsPane(Session ed, GooTrack track, MainFrame frame) {
        super(new BorderLayout());
        this.ed = ed;
        this.track = track;
        this.frame = frame;
        body.setLayout(new BoxLayout(body, BoxLayout.Y_AXIS));
        body.setBorder(new EmptyBorder(10, 12, 12, 12));
        JPanel holder = new JPanel(new BorderLayout());
        holder.add(body, BorderLayout.NORTH);
        JScrollPane sp = new JScrollPane(holder, ScrollPaneConstants.VERTICAL_SCROLLBAR_AS_NEEDED, ScrollPaneConstants.HORIZONTAL_SCROLLBAR_NEVER);
        sp.setBorder(null);
        sp.getVerticalScrollBar().setUnitIncrement(16);
        add(sp, BorderLayout.CENTER);
        refresh = new javax.swing.Timer(80, e -> rebuild(false));
        refresh.setRepeats(false);
        ed.onModel(refresh::restart);
        rebuild(true);
    }

    private void rebuild(boolean force) {
        ReadSet rs = ed.reads();
        if (!force && rs == shown && rs != null) return;
        shown = rs;
        body.removeAll();
        if (rs == null) empty();
        else filled(rs);
        body.revalidate();
        body.repaint();
    }

    private void empty() {
        title("Reads");
        text(ed.readsFile() != null ? "Placing the reads on this graph…"
                : "Load reads aligned to this graph to see them under the goo, like in a genome browser, and to find out which genomes fit them best.", 12f, Theme.PANEL_TEXT);
        gap(8);
        row(button("Load reads…", frame::loadReads));
        gap(10);
        head("WHICH FILES");
        text("<b>GAM</b> or <b>GAF</b> from <code>vg giraffe</code> (or any aligner to the graph), and <b>BAM</b> or <b>SAM</b> aligned to one of the "
                + "genomes in the graph (rCRS, chrM and MT count as rCRS when the graph has it).", 12f, Theme.PANEL_TEXT);
        gap(8);
        head("WHAT YOU SEE");
        text("A <b>coverage hill</b> under the goo, colored where many reads show another base; a <b>pileup</b> of read capsules pointing the way "
                + "they were read; small counters on the strands telling how many reads take each one; and here, a <b>leaderboard</b> of "
                + "the genomes that explain the reads best.", 12f, Theme.PANEL_TEXT);
    }

    private void filled(ReadSet rs) {
        Pangenome p = ed.pg();
        title("Reads");
        text(rs.source + " · " + rs.describe() + String.format(" · coverage up to %,d", rs.maxDepth()), 12f, Theme.PANEL_TEXT);
        row(button("Load other reads…", frame::loadReads), button("Clear", () -> ed.setReads(null, null)));
        gap(10);
        List<ReadSet.Fit> fits = rs.fits();
        head("WHO FITS BEST?");
        text("Genomes ranked by how many times a read takes another way than they do at a site (the number; the bar compares them). "
                + "Fewer is better. Click one to follow it.", 11.5f, Theme.PANEL_TEXT);
        gap(4);
        int n = Math.min(12, fits.size());
        Board board = new Board(p, fits.subList(0, n), h -> {
            ed.selectHap(h);
            track.repaint();
        });
        body.add(board);
        gap(4);
        int best = fits.isEmpty() ? -1 : fits.get(0).hap();
        double bestConf = fits.isEmpty() ? 0 : fits.get(0).penalty();
        List<Integer> tied = new ArrayList<>();
        for (ReadSet.Fit f : fits) if (f.penalty() == bestConf) tied.add(f.hap());
        JButton selTop = button(tied.size() > 1 ? String.format("Select the %d best", tied.size()) : "Select the best 10", () -> {
            List<Integer> sel = new ArrayList<>();
            if (tied.size() > 1) sel.addAll(tied);
            else for (int i = 0; i < Math.min(10, fits.size()); i++) sel.add(fits.get(i).hap());
            ed.selectHaps(sel, best, null);
        });
        JButton asBackbone = button("Use the best fit as backbone", () -> frame.useAsBackbone(best));
        asBackbone.setToolTipText("Rebuild the view around the genome that fits the reads best: the reads then show only their own differences");
        asBackbone.setEnabled(best >= 0 && !p.hap(best).name().equals(p.backboneName()));
        row(selTop, asBackbone);
        gap(10);
        List<int[]> mixed = rs.mixedSites(5, 0.15);
        head("WHERE THE READS DISAGREE (" + mixed.size() + ")");
        if (mixed.isEmpty()) text("Nowhere: at every site with 5 or more reads, at least 85% of them take the same way. "
                + "That looks like a single genome.", 11.5f, Theme.PANEL_TEXT);
        else {
            text("Sites where at least 15% of the reads take another way than the rest: a hint of a mixture, heteroplasmy, "
                    + "contamination or damage. Click to go there.", 11.5f, Theme.PANEL_TEXT);
            DefaultListModel<String> lm = new DefaultListModel<>();
            for (int[] m : mixed) {
                Site s = p.site(m[0]);
                lm.addElement(String.format("%-8s %3d reads: %s %d · %s %d", p.label(p.siteStart(m[0])), rs.siteReads(m[0]),
                        way(m[0], m[1]), support(rs, s, m[0], m[1]), way(m[0], m[2]), support(rs, s, m[0], m[2])));
            }
            JList<String> list = new JList<>(lm);
            list.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 11));
            list.setVisibleRowCount(Math.min(10, Math.max(3, lm.size())));
            list.addListSelectionListener(e -> {
                if (e.getValueIsAdjusting() || list.getSelectedIndex() < 0) return;
                int[] m = mixed.get(list.getSelectedIndex());
                ed.selectSite(m[0], m[1] == p.site(m[0]).alleleCount() ? -1 : m[1]);
                track.showRange(p.siteStart(m[0]) - 40, p.siteEnd(m[0]) + 40);
            });
            JScrollPane sp = new JScrollPane(list);
            sp.setAlignmentX(LEFT_ALIGNMENT);
            sp.setMaximumSize(new Dimension(Integer.MAX_VALUE, 200));
            body.add(sp);
        }
        int[] other = frame.readsByPiece(rs);
        if (other != null) {
            gap(10);
            head(String.format("ON OTHER PIECES (%,d reads)", rs.elsewhere));
            text("These reads lie in other pieces of the graph (other taxa). Click one to open it; the reads come along.", 11.5f, Theme.PANEL_TEXT);
            DefaultListModel<String> lm = new DefaultListModel<>();
            List<Integer> idx = new ArrayList<>();
            Integer[] order = new Integer[other.length];
            for (int i = 0; i < other.length; i++) order[i] = i;
            java.util.Arrays.sort(order, (a, b) -> Integer.compare(other[b], other[a]));
            for (int i : order) if (other[i] > 0) { lm.addElement(String.format("%,6d  %s", other[i], frame.pieceName(i))); idx.add(i); }
            JList<String> list = new JList<>(lm);
            list.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 11));
            list.setVisibleRowCount(Math.min(8, Math.max(2, lm.size())));
            list.addListSelectionListener(e -> {
                if (!e.getValueIsAdjusting() && list.getSelectedIndex() >= 0) frame.selectPiece(idx.get(list.getSelectedIndex()));
            });
            JScrollPane sp = new JScrollPane(list);
            sp.setAlignmentX(LEFT_ALIGNMENT);
            sp.setMaximumSize(new Dimension(Integer.MAX_VALUE, 170));
            body.add(sp);
        }
        gap(10);
        head("READING THE PILEUP");
        text("Each capsule is a read; its point shows the strand. A <b>block in a strand's color</b>: the read takes that strand of the goo above. "
                + "A <b>letter</b> (A C G T): a base no genome in the graph has, so a sequencing error, damage or a new mutation. "
                + "A gap is a deletion, a violet tick an insertion, a faint tail an unaligned end; pale reads have mapping quality 0. "
                + "<b>Click</b> a read to select the genomes it fits; <b>double-click</b> to zoom to it; <b>scroll</b> over the pileup to see more rows.",
                11.5f, Theme.PANEL_TEXT);
    }

    private String way(int s, int a) {
        Site site = ed.pg().site(s);
        if (a == site.alleleCount()) return "new way";
        return a == site.ref() ? "backbone" : track.alleleToken(s, a);
    }

    private static int support(ReadSet rs, Site site, int s, int a) {
        return rs.support(s, a == site.alleleCount() ? ReadSet.NOVEL : a);
    }

    // ------------------------------------------------------------------ the leaderboard

    /** Ranked genomes with a bar: green for agreeing read-sites, red for disagreeing ones. */
    private static final class Board extends JComponent {
        static final int ROW = 22;
        final Pangenome p;
        final List<ReadSet.Fit> fits;
        final IntConsumer pick;
        int hover = -1;

        Board(Pangenome p, List<ReadSet.Fit> fits, IntConsumer pick) {
            this.p = p;
            this.fits = fits;
            this.pick = pick;
            setAlignmentX(LEFT_ALIGNMENT);
            setPreferredSize(new Dimension(300, fits.size() * ROW + 4));
            setMaximumSize(new Dimension(Integer.MAX_VALUE, fits.size() * ROW + 4));
            setCursor(Cursor.getPredefinedCursor(Cursor.HAND_CURSOR));
            setToolTipText("");
            MouseAdapter m = new MouseAdapter() {
                @Override public void mouseMoved(MouseEvent e) { int r = e.getY() / ROW; if (r != hover) { hover = r; repaint(); } }
                @Override public void mouseExited(MouseEvent e) { hover = -1; repaint(); }
                @Override public void mouseClicked(MouseEvent e) {
                    int r = e.getY() / ROW;
                    if (r >= 0 && r < fits.size()) pick.accept(fits.get(r).hap());
                }
            };
            addMouseListener(m);
            addMouseMotionListener(m);
        }

        @Override protected void paintComponent(Graphics g0) {
            Graphics2D g = (Graphics2D) g0.create();
            Theme.hints(g);
            int w = getWidth();
            long maxConf = 0, minConf = Long.MAX_VALUE;
            for (ReadSet.Fit f : fits) { maxConf = Math.max(maxConf, f.conflict()); minConf = Math.min(minConf, f.conflict()); }
            // bars run from the best on the board to the worst, so that close calls stay visible
            long lo = minConf > 0 && maxConf > minConf ? Math.max(0, minConf - (maxConf - minConf) / 8) : 0;
            Color[] medal = {new Color(0xFFD166), new Color(0xCFD6E6), new Color(0xE0A068)};
            g.setFont(getFont().deriveFont(11f));
            FontMetrics fm = g.getFontMetrics();
            for (int i = 0; i < fits.size(); i++) {
                ReadSet.Fit f = fits.get(i);
                int y = i * ROW;
                if (i == hover) {
                    g.setColor(new Color(0x6B6488 & 0xffffff | 0x22000000, true));
                    g.fillRoundRect(0, y, w, ROW, 8, 8);
                }
                // rank badge
                Color c = i < 3 ? medal[i] : new Color(0xE4E0F2);
                g.setColor(c);
                g.fillOval(2, y + 3, 16, 16);
                g.setColor(Theme.INK);
                String rk = Integer.toString(i + 1);
                g.drawString(rk, 10 - fm.stringWidth(rk) / 2f, y + 15);
                // name
                String nm = p.hap(f.hap()).name();
                int nameW = Math.min(150, Math.max(90, w / 2 - 20));
                while (fm.stringWidth(nm) > nameW && nm.length() > 4) nm = nm.substring(0, nm.length() - 2);
                if (!nm.equals(p.hap(f.hap()).name())) nm += "…";
                g.setColor(Theme.INK);
                g.drawString(nm, 24, y + 15);
                // bar: disagreeing read-sites, against the worst on the board
                int bx = 24 + nameW + 8, bw = Math.max(30, w - bx - 50);
                g.setColor(new Color(0xE4E0F2));
                g.fill(new RoundRectangle2D.Double(bx, y + 7, bw, 9, 9, 9));
                double len = maxConf == lo ? bw : 9 + (bw - 9) * (f.conflict() - lo) / (double) (maxConf - lo);
                if (f.conflict() == 0) {
                    g.setColor(new Color(0x2EC4B6));
                    g.fill(new Ellipse2D.Double(bx, y + 7, 9, 9));
                } else {
                    g.setColor(Theme.mix(new Color(0xFFB347), new Color(0xFF4D5E), maxConf == lo ? 1 : (f.conflict() - lo) / (double) (maxConf - lo)));
                    g.fill(new RoundRectangle2D.Double(bx, y + 7, Math.max(9, Math.min(bw, len)), 9, 9, 9));
                }
                String conf = f.conflict() == 0 ? "0 ✓" : String.format("%,d", f.conflict());
                g.setColor(f.conflict() == 0 ? Theme.OK : Theme.BAD);
                g.drawString(conf, w - 4 - fm.stringWidth(conf), y + 15);
            }
            g.dispose();
        }

        @Override public String getToolTipText(MouseEvent e) {
            int r = e.getY() / ROW;
            if (r < 0 || r >= fits.size()) return null;
            ReadSet.Fit f = fits.get(r);
            return String.format("%s: %,d read-sites agree, %,d disagree", p.hap(f.hap()).name(), f.agree(), f.conflict());
        }
    }

    // ------------------------------------------------------------------ widgets (as in the Inspector)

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

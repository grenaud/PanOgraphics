package panographics.ui;

import panographics.model.*;

import javax.swing.*;
import java.awt.*;
import java.awt.event.*;
import java.awt.geom.*;
import java.util.BitSet;
import java.util.List;

/**
 * The whole genome as a ring of goo: genes around the outside, bumps where haplotypes vary, the selection's
 * differences inside, and a lens showing the part of the genome open in the strand view. Click or drag to move it.
 */
public final class RingView extends JComponent {
    private static final int BINS = 720;
    private final Session ed;
    private final GooTrack track;
    private double[] varBins, selBins;
    private int binsVersion = -1, binsSel = -1, selVersion;
    private boolean dragging;
    private double hoverAngle = Double.NaN;

    public RingView(Session ed, GooTrack track) {
        this.ed = ed;
        this.track = track;
        setPreferredSize(new Dimension(280, 280));
        setMinimumSize(new Dimension(160, 160));
        setFont(new Font(Font.SANS_SERIF, Font.PLAIN, 10));
        ed.onModel(this::repaint);
        ed.onSelection(() -> { selVersion++; repaint(); });
        track.onView(this::repaint);
        MouseAdapter m = new MouseAdapter() {
            @Override public void mousePressed(MouseEvent e) {
                if (!onRing(e.getX(), e.getY())) return;
                dragging = true;
                jump(e.getX(), e.getY(), false);
            }

            @Override public void mouseDragged(MouseEvent e) { if (dragging) jump(e.getX(), e.getY(), true); }

            @Override public void mouseReleased(MouseEvent e) { dragging = false; }

            @Override public void mouseMoved(MouseEvent e) {
                hoverAngle = onRing(e.getX(), e.getY()) ? angle(e.getX(), e.getY()) : Double.NaN;
                setCursor(Cursor.getPredefinedCursor(Double.isNaN(hoverAngle) ? Cursor.DEFAULT_CURSOR : Cursor.HAND_CURSOR));
                repaint();
            }

            @Override public void mouseExited(MouseEvent e) { hoverAngle = Double.NaN; repaint(); }

            @Override public void mouseWheelMoved(MouseWheelEvent e) {
                track.zoom(Math.pow(1.25, e.getPreciseWheelRotation()), track.getWidth() / 2.0);
            }
        };
        addMouseListener(m);
        addMouseMotionListener(m);
        addMouseWheelListener(m);
    }

    private Pangenome pg() { return ed.pg(); }

    private double cx() { return getWidth() / 2.0; }

    private double cy() { return getHeight() / 2.0; }

    private double radius() { return Math.max(40, Math.min(getWidth(), getHeight()) / 2.0 - 54); }

    /** Angle in radians of backbone position {@code pos}: 0 at the top, clockwise. */
    private double theta(double pos) { return 2 * Math.PI * pos / Math.max(1, pg().length()); }

    private double angle(double x, double y) {
        double a = Math.atan2(x - cx(), -(y - cy()));
        return a < 0 ? a + 2 * Math.PI : a;
    }

    private boolean onRing(double x, double y) {
        double d = Math.hypot(x - cx(), y - cy());
        return d > radius() - 40 && d < radius() + 40;
    }

    private void jump(double x, double y, boolean drag) {
        double pos = angle(x, y) / (2 * Math.PI) * pg().length();
        double span = Math.min(track.getWidth() * track.bpp, pg().length());
        if (!drag && span > pg().length() * 0.9) span = Math.min(pg().length() / 8.0, 2000);
        double nbpp = span / Math.max(200, track.getWidth());
        if (drag) {
            track.x0 = pos - span / 2;
            track.bpp = nbpp;
            track.animateTo(pos - span / 2, nbpp);
        } else track.animateTo(pos - span / 2, nbpp);
    }

    private Point2D at(double pos, double r) {
        double t = theta(pos);
        return new Point2D.Double(cx() + r * Math.sin(t), cy() - r * Math.cos(t));
    }

    private void bins() {
        Pangenome p = pg();
        if (varBins != null && binsVersion == p.version() && binsSel == selVersion) return;
        varBins = new double[BINS];
        selBins = new double[BINS];
        int P = Math.max(1, p.hapCount());
        BitSet sel = ed.selectedBits();
        int nSel = sel.cardinality();
        for (int s = 0; s < p.normalSites(); s++) {
            Site site = p.site(s);
            int b = (int) Math.min(BINS - 1, (p.siteStart(s) + p.siteEnd(s)) / 2.0 / p.length() * BINS);
            int other = 0;
            for (int a = 0; a < site.alleleCount(); a++) if (a != site.ref()) other += site.allele(a).count();
            varBins[b] = Math.max(varBins[b], Math.log1p(other) / Math.log1p(P));
            if (nSel > 0) {
                int[] c = ed.alleleCounts(s, sel);
                int o = 0;
                for (int a = 0; a < c.length; a++) if (a != site.ref()) o += c[a];
                selBins[b] = Math.max(selBins[b], o / (double) nSel);
            }
        }
        binsVersion = p.version();
        binsSel = selVersion;
    }

    private void paintBase(Graphics2D g) {
        Pangenome p = pg();
        double R = radius(), cx = cx(), cy = cy();
        bins();

        // genes on an outer band
        for (Genes.Placed pl : genes) {
            boolean trna = pl.f().kind() == Genes.Kind.TRNA;
            double r = R + (trna ? 24 : 26), th = trna ? 4 : 9;
            Arc2D arc = new Arc2D.Double(cx - r, cy - r, 2 * r, 2 * r, 90 - Math.toDegrees(theta(pl.from())),
                    -Math.toDegrees(theta(pl.to()) - theta(pl.from())), Arc2D.OPEN);
            g.setStroke(new BasicStroke((float) th, BasicStroke.CAP_BUTT, BasicStroke.JOIN_ROUND));
            g.setColor(Theme.alpha(Genes.color(pl.f()), trna ? 150 : 220));
            g.draw(arc);
        }
        g.setFont(getFont().deriveFont(Font.BOLD, 9f));
        FontMetrics fm = g.getFontMetrics();
        java.util.Set<String> labeled = new java.util.HashSet<>();
        for (Genes.Placed pl : genes) {
            if (pl.f().kind() == Genes.Kind.TRNA || pl.to() - pl.from() < p.length() / 40 || !labeled.add(pl.f().name())) continue;
            Point2D q = at((pl.from() + pl.to()) / 2.0, R + 42);
            g.setColor(new Color(0xD9D3F2));
            g.drawString(pl.f().name(), (float) (q.getX() - fm.stringWidth(pl.f().name()) / 2.0), (float) (q.getY() + 4));
        }

        // variability bumps (outward) and selection (inward)
        for (int b = 0; b < BINS; b++) {
            double pos = (b + 0.5) / BINS * p.length();
            double t = theta(pos);
            double sx = Math.sin(t), sy = -Math.cos(t);
            if (varBins[b] > 0) {
                double len = 2 + varBins[b] * 14;
                g.setStroke(new BasicStroke(2f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
                g.setColor(Theme.alpha(Theme.mix(Theme.BACKBONE, Theme.PALETTE[2], varBins[b]), 200));
                g.draw(new Line2D.Double(cx + (R + 7) * sx, cy + (R + 7) * sy, cx + (R + 7 + len) * sx, cy + (R + 7 + len) * sy));
            }
            if (selBins[b] > 0) {
                double len = 3 + selBins[b] * 20;
                g.setStroke(new BasicStroke(2f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
                g.setColor(Theme.alpha(Theme.CLADE, 220));
                g.draw(new Line2D.Double(cx + (R - 8) * sx, cy + (R - 8) * sy, cx + (R - 8 - len) * sx, cy + (R - 8 - len) * sy));
            }
        }

        // the ring itself
        Ellipse2D ring = new Ellipse2D.Double(cx - R, cy - R, 2 * R, 2 * R);
        g.setStroke(new BasicStroke(15f));
        g.setColor(new Color(0, 0, 0, 90));
        g.draw(ring);
        g.setStroke(new BasicStroke(12f));
        g.setColor(Theme.BACKBONE);
        g.draw(ring);
        g.setStroke(new BasicStroke(2.5f));
        g.setColor(new Color(255, 255, 255, 90));
        g.draw(new Ellipse2D.Double(cx - R + 3, cy - R + 3, 2 * R - 6, 2 * R - 6));

        // private ends
        for (int t = p.normalSites(); t < p.siteCount(); t++) {
            int leave = 0;
            for (int a = 1; a < p.site(t).alleleCount(); a++) leave += p.site(t).allele(a).count();
            if (leave == 0) continue;
            Point2D a = at(p.siteStart(t), R), b = at(p.siteStart(t) + p.length() * 0.03, R - 26);
            g.setStroke(new BasicStroke(2f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 1, new float[]{4, 3}, 0));
            g.setColor(Theme.alpha(Theme.PALETTE[7], 200));
            g.draw(new QuadCurve2D.Double(a.getX(), a.getY(), at(p.siteStart(t) + p.length() * 0.005, R - 22).getX(),
                    at(p.siteStart(t) + p.length() * 0.005, R - 22).getY(), b.getX(), b.getY()));
        }

        // focus beads
        int fh = ed.focusIndex();
        if (fh >= 0) {
            for (int s : p.deviations(fh)) {
                Point2D q = at((p.siteStart(s) + p.siteEnd(s)) / 2.0, R);
                g.setColor(Theme.darker(Theme.FOCUS, 0.4));
                g.fill(new Ellipse2D.Double(q.getX() - 3.5, q.getY() - 3.5, 7, 7));
                g.setColor(Theme.FOCUS);
                g.fill(new Ellipse2D.Double(q.getX() - 2.5, q.getY() - 2.5, 5, 5));
            }
        }

    }

    // the ring without the lens and labels, drawn once per model, selection and size (it is the costly part)
    private java.awt.image.BufferedImage base;
    private int baseVersion = -1, baseSel = -1, baseW, baseH;
    private double baseScale;
    private List<Genes.Placed> genes = List.of();

    @Override
    protected void paintComponent(Graphics g0) {
        Graphics2D g = (Graphics2D) g0.create();
        Theme.hints(g);
        int w = getWidth(), h = getHeight();
        Pangenome p = pg();
        if (p.length() == 0 || w <= 0 || h <= 0) {
            g.setColor(Theme.SKY_TOP);
            g.fillRect(0, 0, w, h);
            g.dispose();
            return;
        }
        AffineTransform dt = g.getDeviceConfiguration() != null ? g.getDeviceConfiguration().getDefaultTransform() : null;
        double scale = Math.max(1, Math.min(4, dt != null ? dt.getScaleX() : 1));
        if (base == null || baseVersion != p.version() || baseSel != selVersion || baseW != w || baseH != h || baseScale != scale) {
            base = new java.awt.image.BufferedImage((int) Math.ceil(w * scale), (int) Math.ceil(h * scale), java.awt.image.BufferedImage.TYPE_INT_RGB);
            Graphics2D b = base.createGraphics();
            b.scale(scale, scale);
            Theme.hints(b);
            b.setPaint(new RadialGradientPaint((float) cx(), (float) cy(), (float) Math.max(w, h) * 0.7f, new float[]{0f, 1f},
                    new Color[]{Theme.SKY_MID, Theme.SKY_TOP}));
            b.fillRect(0, 0, w, h);
            genes = Genes.place(p);
            paintBase(b);
            b.dispose();
            baseVersion = p.version();
            baseSel = selVersion;
            baseW = w;
            baseH = h;
            baseScale = scale;
        }
        g.drawImage(base, AffineTransform.getScaleInstance(1 / scale, 1 / scale), null);
        double R = radius(), cx = cx(), cy = cy();
        int fh = ed.focusIndex();
        FontMetrics fm;
        // lens on the strand view's window
        double from = track.viewFrom(), to = track.viewTo();
        double ext = Math.max(Math.toDegrees(theta(to) - theta(from)), 1.5);
        Arc2D lens = new Arc2D.Double(cx - R, cy - R, 2 * R, 2 * R, 90 - Math.toDegrees(theta(from)), -ext, Arc2D.OPEN);
        g.setStroke(new BasicStroke(24f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        g.setColor(new Color(255, 243, 168, 60));
        g.draw(lens);
        g.setStroke(new BasicStroke(1.5f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        g.setColor(Theme.HILITE);
        g.draw(new BasicStroke(24f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND).createStrokedShape(lens));

        // origin
        Point2D o1 = at(0, R - 10), o2 = at(0, R + 12);
        g.setColor(new Color(255, 255, 255, 140));
        g.setStroke(new BasicStroke(1.2f));
        g.draw(new Line2D.Double(o1, o2));

        // center text
        float big = (float) Math.max(9, Math.min(13, R * 0.12)), small = (float) Math.max(8, Math.min(10, R * 0.095));
        g.setFont(getFont().deriveFont(Font.BOLD, big));
        fm = g.getFontMetrics();
        String title = String.format("%,d", p.hapCount()) + " genomes";
        g.setColor(new Color(0xEDE7FF));
        g.drawString(title, (float) (cx - fm.stringWidth(title) / 2.0), (float) cy - 6);
        g.setFont(getFont().deriveFont(small));
        fm = g.getFontMetrics();
        String sub = String.format("%,d", p.normalSites()) + " sites · " + String.format("%,d", p.length()) + " bp";
        g.setColor(Theme.MUTED);
        g.drawString(sub, (float) (cx - fm.stringWidth(sub) / 2.0), (float) cy + 9);
        if (fh >= 0) {
            String f = p.hap(fh).name();
            g.setColor(Theme.FOCUS);
            g.drawString(f, (float) (cx - fm.stringWidth(f) / 2.0), (float) cy + 24);
        }
        if (!Double.isNaN(hoverAngle)) {
            long pos = (long) (hoverAngle / (2 * Math.PI) * p.length());
            String lab = p.label(Math.min(pos, p.length() - 1));
            String gene = Genes.at(genes, pos);
            String t = lab + (gene != null ? " · " + gene : "");
            g.setFont(getFont().deriveFont(10.5f));
            Theme.pill(g, t, cx, cy + 44, new Color(0x2B2547), Theme.HILITE);
        }
        g.dispose();
    }
}

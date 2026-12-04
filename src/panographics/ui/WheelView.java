package panographics.ui;

import panographics.model.*;

import javax.swing.*;
import java.awt.*;
import java.awt.event.*;
import java.awt.geom.*;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

/**
 * A circular genome as a turning wheel of goo. The position under the needle at the top is the same one the strand
 * view is centered on. The top of the wheel is magnified like a fisheye, by as much as the strand view is zoomed in,
 * so turning the wheel brings any region under the needle where its sites open into bubbles and then bases.
 *
 * <p>Drag to spin (it keeps turning a little after you let go), scroll to zoom the top, click a strand or drip to
 * inspect it, double-click to bring a spot to the top, right-click for the same menus as the strand view.
 *
 * <p>Like a globe viewer, the wheel is drawn into an image once and only redrawn when it has to be. While it spins
 * and the top is not magnified, the image is simply rotated; it is drawn again, sharp, when the wheel comes to rest.
 * The needle, the readout in the middle and the hover label are drawn on top every frame.
 */
public final class WheelView extends JComponent {
    private static final double TUBE = 14, LANE = 7.5, MIN_BUBBLE = 12;

    private final Session ed;
    private final GooTrack track;
    private double spin;                 // inertia in bp per frame
    private double target = Double.NaN;  // position being brought to the top
    private boolean dragging, dragged;
    private double grabPos, lastPos, pressX, pressY;
    private long lastDragNanos;
    private double mx = -1, my = -1;
    private final List<Hot> hots = new ArrayList<>();
    private Hot hover;
    /** Runs only while the wheel turns by itself (coasting, or turning a spot to the top). */
    private final javax.swing.Timer timer;
    // the cached wheel (see the class comment)
    private java.awt.image.BufferedImage scene;
    private double sceneTop = Double.NaN, sceneBpp, sceneScale;
    private int sceneW, sceneH, sceneContent = -1, content;
    /** Rotation (radians) of the cached image as last drawn; hit tests undo it. */
    private double sceneTurn;

    /** Something clickable drawn this frame. {@code allele} is -1 for a drip (the whole site). */
    private record Hot(int site, int allele, Shape shape) {}

    public WheelView(Session ed, GooTrack track) {
        this.ed = ed;
        this.track = track;
        setFocusable(true);
        setFont(new Font(Font.SANS_SERIF, Font.PLAIN, 11));
        ed.onModel(() -> { content++; repaint(); });
        ed.onSelection(() -> { content++; repaint(); });
        track.onView(this::repaint);
        timer = new javax.swing.Timer(16, e -> step());
        Mouse m = new Mouse();
        addMouseListener(m);
        addMouseMotionListener(m);
        addMouseWheelListener(m);
        InputMap im = getInputMap(WHEN_FOCUSED);
        ActionMap am = getActionMap();
        key(im, am, "LEFT", () -> nudge(-1));
        key(im, am, "RIGHT", () -> nudge(1));
        key(im, am, "N", () -> track.jumpDeviation(1));
        key(im, am, "P", () -> track.jumpDeviation(-1));
        key(im, am, "EQUALS", () -> zoom(0.7));
        key(im, am, "MINUS", () -> zoom(1 / 0.7));
        key(im, am, "ESCAPE", ed::clearSelection);
        addHierarchyListener(e -> { if (!isShowing()) timer.stop(); });
    }

    private static void key(InputMap im, ActionMap am, String k, Runnable r) {
        im.put(KeyStroke.getKeyStroke(k), k);
        am.put(k, new AbstractAction() { @Override public void actionPerformed(ActionEvent e) { r.run(); } });
    }

    private Pangenome pg() { return ed.pg(); }

    // ------------------------------------------------------------------ geometry

    private double cx() { return getWidth() / 2.0; }

    private double cy() { return getHeight() / 2.0 + 14; }

    private double radius() { return Math.max(60, Math.min(getWidth(), getHeight() - 28) / 2.0 - 96 - (ed.reads() != null ? 30 : 0)); }

    private double L() { return Math.max(1, pg().length()); }

    /** Position under the needle. */
    private double top() {
        double c = track.center() % L();
        return c < 0 ? c + L() : c;
    }

    /** Fisheye strength: the top is magnified (1 + k) times, matching the strand view's zoom there. */
    private double k() {
        double uniform = L() / (2 * Math.PI * radius());
        return Math.max(0, Math.min(20000, uniform / track.bpp - 1));
    }

    private static double wrapHalf(double d) {
        d = d - Math.floor(d + 0.5);
        return d; // in [-0.5, 0.5)
    }

    /** Screen angle (0 = 3 o'clock, clockwise, top = -pi/2) of backbone position {@code pos}. */
    double theta(double pos) {
        double x = 2 * wrapHalf(pos / L() - top() / L()); // [-1, 1)
        double k = k();
        double y = Math.signum(x) * (1 + k) * Math.abs(x) / (1 + k * Math.abs(x));
        return -Math.PI / 2 + Math.PI * y;
    }

    /** Backbone position at screen angle {@code th}. */
    double posAt(double th) {
        double y = (th + Math.PI / 2) / Math.PI;
        y = y - 2 * Math.floor((y + 1) / 2); // [-1, 1)
        double k = k();
        double ay = Math.abs(y);
        double x = Math.signum(y) * ay / ((1 + k) - k * ay);
        double p = top() + x / 2 * L();
        p %= L();
        return p < 0 ? p + L() : p;
    }

    private Point2D pt(double r, double th) { return new Point2D.Double(cx() + r * Math.cos(th), cy() + r * Math.sin(th)); }

    private double angleOf(double x, double y) { return Math.atan2(y - cy(), x - cx()); }

    /** Clockwise arc between two screen angles ({@code t1 < t2}). */
    private Arc2D arc(double r, double t1, double t2) {
        return new Arc2D.Double(cx() - r, cy() - r, 2 * r, 2 * r, -Math.toDegrees(t1), -Math.toDegrees(t2 - t1), Arc2D.OPEN);
    }

    /** Angular interval of [from, to), unwrapped so that t2 >= t1 (it never crosses the bottom seam). */
    private double[] span(double from, double to) {
        double t1 = theta(from), t2 = theta(to);
        if (to - from >= L() - 0.5) return new double[]{-1.5 * Math.PI + 1e-6, Math.PI / 2 - 1e-6};
        if (t2 < t1) t2 = t1; // straddles the seam at the bottom: drawn in two parts by callers that care
        return new double[]{t1, t2};
    }

    private boolean crossesSeam(double from, double to) {
        double a = wrapHalf(from / L() - top() / L()), b = wrapHalf(to / L() - top() / L());
        return b < a;
    }

    // ------------------------------------------------------------------ motion

    private void nudge(int dir) {
        spin = 0;
        target = Double.NaN;
        double step = 2 * Math.PI * radius() / 16 * track.bpp;
        track.setCenter(wrap(top() + dir * step));
    }

    private double wrap(double p) {
        p %= L();
        return p < 0 ? p + L() : p;
    }

    private void zoom(double f) { track.setBpp(track.bpp * f); repaint(); }

    /** Turns the wheel (the short way round) until {@code pos} is under the needle. */
    void bringToTop(double pos) {
        target = wrap(pos);
        spin = 0;
        timer.start();
    }

    private void step() {
        if (!Double.isNaN(target)) {
            double d = wrapHalf((target - top()) / L()) * L();
            if (Math.abs(d) < 0.5) {
                track.setCenter(target);
                target = Double.NaN;
            } else track.setCenter(wrap(top() + d * 0.16));
        } else if (!dragging && Math.abs(spin) > 0.02) {
            track.setCenter(wrap(top() + spin));
            spin *= 0.95;
        } else {
            spin = 0;
            timer.stop(); // at rest: nothing is drawn until something changes
        }
        repaint();
    }

    /** True while the wheel is moving (then a rotated copy of the last drawing is good enough). */
    private boolean moving() { return dragging || timer.isRunning(); }

    // ------------------------------------------------------------------ painting

    @Override
    protected void paintComponent(Graphics g0) {
        Graphics2D g = (Graphics2D) g0.create();
        Theme.hints(g);
        int w = getWidth(), h = getHeight();
        paintBackground(g, w, h);
        Pangenome p = pg();
        if (p.length() == 0 || w <= 0 || h <= 0) { g.dispose(); return; }
        double scale = deviceScale(g);
        boolean same = scene != null && sceneContent == content && sceneW == w && sceneH == h && sceneScale == scale && sceneBpp == track.bpp;
        if (!(same && (sceneTop == top() || moving() && k() == 0))) renderScene(w, h, scale);
        // the cached wheel, turned by however far the wheel has moved since it was drawn
        sceneTurn = -2 * Math.PI * wrapHalf((top() - sceneTop) / L());
        AffineTransform at = AffineTransform.getRotateInstance(sceneTurn, cx(), cy());
        at.scale(1 / sceneScale, 1 / sceneScale);
        Graphics2D gs = (Graphics2D) g.create();
        gs.setRenderingHint(RenderingHints.KEY_INTERPOLATION, sceneTurn == 0
                ? RenderingHints.VALUE_INTERPOLATION_NEAREST_NEIGHBOR : RenderingHints.VALUE_INTERPOLATION_BILINEAR);
        gs.drawImage(scene, at, null);
        gs.dispose();
        double R = radius();
        paintHoverStrand(g);
        paintNeedle(g, R);
        paintCenter(g, R);
        paintHover(g);
        g.dispose();
    }

    private static double deviceScale(Graphics2D g) {
        AffineTransform t = g.getDeviceConfiguration() != null ? g.getDeviceConfiguration().getDefaultTransform() : null;
        double s = t != null ? t.getScaleX() : g.getTransform().getScaleX();
        return Math.max(1, Math.min(4, s));
    }

    private void paintBackground(Graphics2D g, int w, int h) {
        g.setPaint(new RadialGradientPaint((float) cx(), (float) cy(), (float) Math.max(w, h) * 0.75f, new float[]{0f, 0.6f, 1f},
                new Color[]{Theme.SKY_LOW, Theme.SKY_MID, Theme.SKY_TOP}));
        g.fillRect(0, 0, w, h);
    }

    /** Draws the wheel itself (everything that turns) into the cached image, on a transparent background. */
    private void renderScene(int w, int h, double scale) {
        int iw = (int) Math.ceil(w * scale), ih = (int) Math.ceil(h * scale);
        if (scene == null || scene.getWidth() != iw || scene.getHeight() != ih) {
            scene = null;
            scene = new java.awt.image.BufferedImage(iw, ih, java.awt.image.BufferedImage.TYPE_INT_ARGB_PRE);
        }
        Graphics2D g = scene.createGraphics();
        g.setComposite(AlphaComposite.Clear);
        g.fillRect(0, 0, iw, ih);
        g.setComposite(AlphaComposite.SrcOver);
        g.scale(scale, scale);
        Theme.hints(g);
        paintWheel(g);
        g.dispose();
        sceneTop = top();
        sceneBpp = track.bpp;
        sceneScale = scale;
        sceneW = w;
        sceneH = h;
        sceneContent = content;
    }

    private void paintWheel(Graphics2D g) {
        hots.clear();
        double R = radius();
        paintGenes(g, R);
        paintTicks(g, R);
        paintCoverage(g, R);
        paintTube(g, R);
        paintSites(g, R);
        paintBases(g, R);
        paintTails(g, R);
        paintFocus(g, R);
    }

    /** Draws the whole wheel as on screen, without the hover label, into {@code g} (for export). */
    public void paintView(Graphics2D g) {
        int w = getWidth(), h = getHeight();
        Graphics2D c = (Graphics2D) g.create();
        c.clipRect(0, 0, w, h);
        Theme.hints(c);
        paintBackground(c, w, h);
        paintWheel(c);
        double R = radius();
        paintNeedle(c, R);
        paintCenter(c, R);
        c.dispose();
        content++; // the hit shapes now describe the export
        repaint();
    }

    /** The hovered strand, brightened, over the cached wheel. */
    private void paintHoverStrand(Graphics2D g) {
        if (hover == null || hover.allele() < 0) return;
        Graphics2D c = (Graphics2D) g.create();
        c.rotate(sceneTurn, cx(), cy());
        c.setStroke(new BasicStroke(3f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        c.setColor(new Color(255, 255, 255, 90));
        c.draw(hover.shape());
        c.dispose();
    }

    private void paintGenes(Graphics2D g, double R) {
        List<Genes.Placed> genes = track.genes();
        if (genes.isEmpty()) return;
        g.setFont(getFont().deriveFont(Font.BOLD, 10f));
        FontMetrics fm = g.getFontMetrics();
        java.util.Set<String> labeled = new java.util.HashSet<>();
        for (Genes.Placed gp : genes) {
            boolean trna = gp.f().kind() == Genes.Kind.TRNA;
            double r = R + 40, th = trna ? 5 : 11;
            g.setStroke(new BasicStroke((float) th, BasicStroke.CAP_BUTT, BasicStroke.JOIN_ROUND));
            g.setColor(Theme.alpha(Genes.color(gp.f()), trna ? 150 : 215));
            for (double[] part : parts(gp.from(), gp.to())) {
                double[] sp = span(part[0], part[1]);
                if (sp[1] - sp[0] < 0.0005) continue;
                g.draw(arc(r, sp[0], sp[1]));
                if (!trna && (sp[1] - sp[0]) * (R + 58) > fm.stringWidth(gp.f().name()) + 6 && labeled.add(gp.f().name() + (sp[0] > 0 ? "b" : "a"))) {
                    Point2D q = pt(R + 60, (sp[0] + sp[1]) / 2);
                    g.setColor(new Color(0xD9D3F2));
                    String nm = gp.f().name();
                    g.drawString(nm, (float) (q.getX() - fm.stringWidth(nm) / 2.0), (float) (q.getY() + 4));
                    g.setColor(Theme.alpha(Genes.color(gp.f()), trna ? 150 : 215));
                }
            }
        }
    }

    /** The reads' coverage as a hill around the outside of the wheel, striped where many reads show another base. */
    private void paintCoverage(Graphics2D g, double R) {
        panographics.model.ReadSet rs = ed.reads();
        if (rs == null || rs.maxDepth() == 0) return;
        int L = (int) pg().length();
        double r0 = R + 88, H = 26, scale = H / rs.maxDepth();
        int n = (int) Math.ceil(2 * Math.PI * r0);
        Path2D.Double hill = new Path2D.Double();
        double[] ths = new double[n + 1];
        double[] rs2 = new double[n + 1];
        for (int i = 0; i <= n; i++) {
            double th = -Math.PI / 2 + Math.PI + 2 * Math.PI * i / n; // start at the bottom seam, go round once
            double th2 = th + 2 * Math.PI / n;
            double p0 = posAt(th), p1 = posAt(th2);
            if (p1 < p0) p1 += L;
            int d = 0;
            for (long q = (long) Math.floor(p0); q <= (long) Math.floor(p1) && q < (long) Math.floor(p0) + L; q++) d = Math.max(d, rs.depth((int) Math.floorMod(q, (long) L)));
            ths[i] = th;
            rs2[i] = r0 + d * scale;
        }
        for (int i = 0; i <= n; i++) {
            Point2D q = pt(rs2[i], ths[i]);
            if (i == 0) hill.moveTo(q.getX(), q.getY());
            else hill.lineTo(q.getX(), q.getY());
        }
        for (int i = n; i >= 0; i--) {
            Point2D q = pt(r0, ths[i]);
            hill.lineTo(q.getX(), q.getY());
        }
        hill.closePath();
        g.setColor(new Color(0, 0, 0, 50));
        g.draw(new Ellipse2D.Double(cx() - r0, cy() - r0, 2 * r0, 2 * r0));
        g.setColor(Theme.alpha(ReadsLane.COVER, 170));
        g.fill(hill);
        g.setColor(Theme.alpha(Theme.brighter(ReadsLane.COVER, 0.4), 200));
        g.setStroke(new BasicStroke(0.8f));
        g.draw(hill);
        // stripes where at least a fifth of the reads show another base
        g.setStroke(new BasicStroke(1.6f, BasicStroke.CAP_BUTT, BasicStroke.JOIN_ROUND));
        for (int q = 0; q < L; q++) {
            int d = rs.depth(q);
            if (d < 3) continue;
            int alt = 0, top = -1;
            for (int b = 0; b < 5; b++) { int c = rs.alt(b, q); alt += c; if (top < 0 || c > rs.alt(top, q)) top = b; }
            if (alt * 5 < d) continue;
            double th = theta(q + 0.5);
            g.setColor(top < 4 ? Theme.base("ACGT".charAt(top)) : ReadsLane.INS);
            g.draw(new Line2D.Double(pt(r0, th), pt(r0 + alt * scale, th)));
        }
    }

    /** [from, to) split at the bottom seam when needed. */
    private List<double[]> parts(double from, double to) {
        List<double[]> out = new ArrayList<>();
        if (!crossesSeam(from, to)) out.add(new double[]{from, to});
        else {
            // The seam's first position after `from`. It can lie at `to` or beyond the genome's end (for an
            // interval that ends at the last base while the seam sits at 0), so it is not simply wrap(top + L/2).
            double seam = top() + L() / 2;
            seam = Math.min(to, from + (((seam - from) % L()) + L()) % L());
            out.add(new double[]{from, Math.max(from, seam - 1e-6)});
            out.add(new double[]{Math.min(seam + 1e-6, to), to});
        }
        return out;
    }

    private void paintTicks(Graphics2D g, double R) {
        Pangenome p = pg();
        g.setFont(getFont().deriveFont(9.5f));
        FontMetrics fm = g.getFontMetrics();
        double[] nice = {1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000};
        double lastAngle = Double.NaN;
        // walk round the wheel in small angular steps, labeling round numbers where the local scale allows
        long lastLabeled = -1;
        int n = 240;
        for (int i = 0; i < n; i++) {
            double th = -Math.PI / 2 + 2 * Math.PI * i / n;
            double pos = posAt(th);
            double bpPerPx = Math.abs(posAt(th + 0.002) - pos) / (0.002 * (R + 76));
            if (bpPerPx > L()) continue;
            double step = nice[nice.length - 1];
            for (double s : nice) if (s / Math.max(bpPerPx, 1e-9) >= 70) { step = s; break; }
            long q = (long) (Math.round(pos / step) * step);
            if (q >= p.length() || q == lastLabeled) continue;
            double tq = theta(q);
            if (!Double.isNaN(lastAngle) && Math.abs(wrapHalf((tq - lastAngle) / (2 * Math.PI))) * 2 * Math.PI * (R + 76) < 60) continue;
            lastAngle = tq;
            lastLabeled = q;
            Point2D a = pt(R + 50, tq), b = pt(R + 55, tq), t = pt(R + 76, tq);
            g.setColor(new Color(255, 255, 255, 70));
            g.draw(new Line2D.Double(a, b));
            String lab = p.label(q);
            g.setColor(new Color(0xB8B2D6));
            g.drawString(lab, (float) (t.getX() - fm.stringWidth(lab) / 2.0), (float) (t.getY() + 4));
        }
    }

    private void paintTube(Graphics2D g, double R) {
        Ellipse2D ring = new Ellipse2D.Double(cx() - R, cy() - R, 2 * R, 2 * R);
        double b = 0;
        g.setStroke(new BasicStroke((float) (TUBE + 3)));
        g.setColor(new Color(0, 0, 0, 90));
        g.draw(ring);
        g.setStroke(new BasicStroke((float) (TUBE + b * 0.6)));
        g.setPaint(new RadialGradientPaint((float) cx(), (float) cy(), (float) (R + TUBE), new float[]{0f, (float) ((R - TUBE / 2) / (R + TUBE)), (float) (R / (R + TUBE)), 1f},
                new Color[]{Theme.BACKBONE, Theme.darker(Theme.BACKBONE, 0.3), Theme.brighter(Theme.BACKBONE, 0.25), Theme.darker(Theme.BACKBONE, 0.4)}));
        g.draw(ring);
        // seam marker: where a linear graph cuts the genome (position 1); a circular graph has no cut
        if (pg().hasWrapEdge()) return;
        Point2D a = pt(R - 12, theta(0)), c = pt(R + 12, theta(0));
        g.setColor(new Color(255, 255, 255, 120));
        g.setStroke(new BasicStroke(1.3f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 1, new float[]{3, 3}, 0));
        g.draw(new Line2D.Double(a, c));
    }

    private void paintSites(Graphics2D g, double R) {
        Pangenome p = pg();
        int P = Math.max(1, p.hapCount());
        int[][] sc = track.selectionCounts();
        int nSel = ed.selected().size();
        Site selSite = ed.selectedSite();
        int bins = (int) Math.ceil(2 * Math.PI * R);
        double[] drip = new double[bins], dripSel = new double[bins];
        int[] dripSite = new int[bins];
        Arrays.fill(dripSite, -1);
        List<int[]> bubbles = new ArrayList<>();
        for (int s = 0; s < p.normalSites(); s++) {
            double st = p.siteStart(s), en = p.siteEnd(s);
            double t1 = theta(st), t2 = theta(en);
            if (t2 < t1) t2 = t1;
            if ((t2 - t1) * R >= MIN_BUBBLE && p.site(s).alleleCount() > 1) { bubbles.add(new int[]{s}); continue; }
            Site site = p.site(s);
            int other = 0;
            for (int a = 0; a < site.alleleCount(); a++) if (a != site.ref()) other += site.allele(a).count();
            int bin = (int) Math.floorMod((long) Math.round(((t1 + t2) / 2 + Math.PI / 2) * R), (long) bins);
            double f = Math.log1p(other) / Math.log1p(P);
            if (f > drip[bin]) { drip[bin] = f; dripSite[bin] = s; }
            if (nSel > 0 && sc[s] != null) {
                int o = 0;
                for (int a = 0; a < sc[s].length; a++) if (a != site.ref()) o += sc[s][a];
                dripSel[bin] = Math.max(dripSel[bin], o / (double) nSel);
            }
        }
        // drips: outward for everyone, inward (cyan) for the selection
        for (int b = 0; b < bins; b++) {
            double th = b / R - Math.PI / 2;
            if (drip[b] > 0) {
                double len = 3 + drip[b] * 26;
                Point2D a = pt(R + TUBE / 2, th), c = pt(R + TUBE / 2 + len, th);
                g.setStroke(new BasicStroke(2f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
                g.setColor(Theme.alpha(Theme.mix(Theme.BACKBONE, Theme.PALETTE[2], drip[b]), 200));
                g.draw(new Line2D.Double(a, c));
                hots.add(new Hot(dripSite[b], -1, new Line2D.Double(a, c)));
            }
            if (dripSel[b] > 0) {
                double len = 3 + dripSel[b] * 22;
                g.setColor(Theme.alpha(Theme.CLADE, 220));
                g.draw(new Line2D.Double(pt(R - TUBE / 2, th), pt(R - TUBE / 2 - len, th)));
            }
        }
        // bubbles near the needle
        for (int[] bx : bubbles) {
            int s = bx[0];
            Site site = p.site(s);
            double t1 = theta(p.siteStart(s)), t2 = theta(p.siteEnd(s));
            int[] lane = track.lanes(site);
            for (int a = 0; a < site.alleleCount(); a++) {
                Allele al = site.allele(a);
                if (a == site.ref() || al.count() == 0 && site != selSite) continue;
                double r = R + lane[a] * LANE * (lane[a] > 0 ? 1 : 1);
                Shape sh = bubbleStrand(R, r, t1, t2);
                double th = Math.max(1.2, track.thickness(al.count()) * 0.8);
                boolean chosen = site == selSite && ed.selectedAllele() == a;
                g.setStroke(new BasicStroke((float) th + 2f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
                g.setColor(new Color(0, 0, 0, 90));
                g.draw(sh);
                Color c = GooTrack.laneColor(lane[a]);
                g.setStroke(new BasicStroke((float) th, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
                g.setColor(chosen ? Theme.brighter(c, 0.45) : c);
                g.draw(sh);
                if (nSel > 0 && sc[s] != null && sc[s][a] > 0) {
                    g.setColor(Theme.alpha(Theme.CLADE, 230));
                    g.setStroke(new BasicStroke((float) Math.max(1.4, Math.min(th, track.thickness(sc[s][a]) * 0.8)), BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
                    g.draw(sh);
                }
                if (chosen) {
                    g.setColor(Theme.HILITE);
                    g.setStroke(new BasicStroke(1.2f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 1, new float[]{3, 3}, 0));
                    g.draw(new BasicStroke((float) th + 6).createStrokedShape(sh));
                }
                hots.add(new Hot(s, a, sh));
            }
            if (site == selSite && ed.selectedAllele() == site.ref()) {
                g.setColor(Theme.HILITE);
                g.setStroke(new BasicStroke(2f));
                g.draw(arc(R + TUBE / 2 + 3, t1, Math.max(t2, t1 + 0.004)));
            }
            hots.add(new Hot(s, site.ref(), arc(R, t1, Math.max(t2, t1 + MIN_BUBBLE / R))));
        }
    }

    /** A strand leaving the tube at angle t1, running at radius r, and rejoining at t2. */
    private Shape bubbleStrand(double R, double r, double t1, double t2) {
        double neck = Math.min(9 / R, (t2 - t1) / 3);
        Path2D.Double path = new Path2D.Double();
        Point2D a = pt(R, t1 - 1.5 / R);
        path.moveTo(a.getX(), a.getY());
        Point2D c1 = pt(R, t1 + neck * 0.6), c2 = pt(r, t1 + neck * 0.4), b = pt(r, t1 + neck);
        path.curveTo(c1.getX(), c1.getY(), c2.getX(), c2.getY(), b.getX(), b.getY());
        int n = Math.max(2, (int) ((t2 - t1) * r / 6));
        for (int i = 1; i <= n; i++) {
            Point2D q = pt(r, t1 + neck + (t2 - t1 - 2 * neck) * i / n);
            path.lineTo(q.getX(), q.getY());
        }
        Point2D d1 = pt(r, t2 - neck * 0.4), d2 = pt(R, t2 - neck * 0.6), e = pt(R, t2 + 1.5 / R);
        path.curveTo(d1.getX(), d1.getY(), d2.getX(), d2.getY(), e.getX(), e.getY());
        return path;
    }

    /** Bases written on the tube where each one gets enough room (near the needle when zoomed in). */
    private void paintBases(Graphics2D g, double R) {
        double perBase = (theta(top() + 0.5) - theta(top() - 0.5)) * R;
        if (perBase < 7) return;
        Pangenome p = pg();
        Font f = new Font(Font.MONOSPACED, Font.BOLD, (int) Math.max(9, Math.min(14, perBase * 0.8)));
        g.setFont(f);
        FontMetrics fm = g.getFontMetrics();
        long center = (long) Math.floor(top());
        for (int dir = -1; dir <= 1; dir += 2) {
            for (long i = dir < 0 ? 0 : 1, n = 0; n < 600; i++, n++) {
                long q = Math.floorMod(center + dir * i, (long) p.length());
                double t1 = theta(q), t2 = theta(q + 1);
                if (t2 < t1 || (t2 - t1) * R < 7) break;
                char c = p.backboneSeq(q, q + 1).charAt(0);
                double th = (t1 + t2) / 2;
                Point2D at = pt(R, th);
                AffineTransform old = g.getTransform();
                g.translate(at.getX(), at.getY());
                g.rotate(th + Math.PI / 2);
                boolean inSite = p.siteAt(q) >= 0;
                if (inSite) {
                    g.setColor(new Color(21, 23, 46, 200));
                    g.fill(new RoundRectangle2D.Double(-fm.charWidth(c) / 2.0 - 2, -fm.getAscent() / 2.0 - 2, fm.charWidth(c) + 4, fm.getAscent() + 3, 5, 5));
                    g.setColor(Theme.brighter(Theme.base(c), 0.25));
                } else g.setColor(Theme.darker(Theme.base(c), 0.55));
                g.drawString(String.valueOf(c), (float) (-fm.charWidth(c) / 2.0), (float) (fm.getAscent() / 2.0 - 1));
                g.setTransform(old);
            }
        }
    }

    private void paintTails(Graphics2D g, double R) {
        Pangenome p = pg();
        for (int t = p.normalSites(); t < p.siteCount(); t++) {
            Site ts = p.site(t);
            int total = 0;
            for (int a = 1; a < ts.alleleCount(); a++) total += ts.allele(a).count();
            if (total == 0) continue;
            double th = theta(p.siteStart(t));
            Path2D.Double path = new Path2D.Double();
            Point2D a = pt(R - TUBE / 2, th), c1 = pt(R - 30, th), c2 = pt(R - 40, th + 0.12), b = pt(R - 58, th + 0.2);
            path.moveTo(a.getX(), a.getY());
            path.curveTo(c1.getX(), c1.getY(), c2.getX(), c2.getY(), b.getX(), b.getY());
            g.setStroke(new BasicStroke((float) Math.max(1.6, track.thickness(total)), BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 1, new float[]{5, 4}, 0));
            g.setColor(Theme.alpha(Theme.PALETTE[7], 210));
            g.draw(path);
            g.fill(new Ellipse2D.Double(b.getX() - 3, b.getY() - 3, 6, 6));
            hots.add(new Hot(t, -1, path));
        }
    }

    private void paintFocus(Graphics2D g, double R) {
        int fh = ed.focusIndex();
        if (fh < 0) return;
        Pangenome p = pg();
        g.setFont(getFont().deriveFont(Font.BOLD, 10f));
        FontMetrics fm = g.getFontMetrics();
        List<Rectangle2D> placed = new ArrayList<>();
        int dep = p.departure(fh);
        for (int s : track.deviations(fh)) {
            Site site = p.site(s);
            int c = site.code(fh);
            double t1 = theta(p.siteStart(s)), t2 = theta(site.tail() ? p.siteStart(s) : p.siteEnd(s));
            if (t2 < t1) t2 = t1;
            double th = (t1 + t2) / 2;
            boolean bubble = !site.tail() && (t2 - t1) * R >= MIN_BUBBLE && site.alleleCount() > 1;
            double r = R;
            if (bubble && c >= 0) {
                int[] lane = track.lanes(site);
                r = R + lane[c] * LANE;
                Shape sh = bubbleStrand(R, r, t1, t2);
                g.setStroke(new BasicStroke(2f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
                g.setColor(Theme.FOCUS);
                g.draw(sh);
            }
            Point2D q = pt(r, th);
            Color col = c >= 0 ? Theme.FOCUS : Theme.ERROR;
            g.setColor(Theme.darker(col, 0.5));
            g.fill(new Ellipse2D.Double(q.getX() - 4.5, q.getY() - 4.5, 9, 9));
            g.setColor(col);
            g.fill(new Ellipse2D.Double(q.getX() - 3.5, q.getY() - 3.5, 7, 7));
            // label inside the wheel, on the first free ring
            String t = site.tail() ? "private end" : c >= 0 ? track.alleleToken(s, c) : "?";
            if (t.length() > 14) t = t.substring(0, 13) + "…";
            int tw = fm.stringWidth(t) + 12;
            int th2 = fm.getHeight() + 2;
            for (int ring = 0; ring < 5; ring++) {
                double lr = R - 34 - ring * 19;
                Point2D l = pt(lr, th);
                Rectangle2D box = new Rectangle2D.Double(l.getX() - tw / 2.0 - 2, l.getY() - th2 / 2.0 - 1, tw + 4, th2 + 2);
                boolean free = true;
                for (Rectangle2D other : placed) if (other.intersects(box)) { free = false; break; }
                if (!free) continue;
                placed.add(box);
                g.setColor(new Color(255, 255, 255, 45));
                g.setStroke(new BasicStroke(1f));
                g.draw(new Line2D.Double(pt(R - TUBE / 2 - 2, th), pt(lr + 8, th)));
                Theme.pill(g, t, l.getX(), l.getY(), new Color(0x2B2547), Theme.FOCUS);
                break;
            }
        }
        if (dep >= 0) {
            // the thread stops where the haplotype leaves for good
            g.setColor(Theme.FOCUS);
            Point2D q = pt(R, theta(p.siteStart(dep)));
            g.fill(new Ellipse2D.Double(q.getX() - 5, q.getY() - 5, 10, 10));
        }
    }

    private void paintNeedle(Graphics2D g, double R) {
        double x = cx(), y = cy() - R - 30;
        Path2D.Double drop = new Path2D.Double();
        double wob = Math.max(-4, Math.min(4, spin * 0.02)); // the needle leans while the wheel coasts
        drop.moveTo(x, y + 22);
        drop.curveTo(x - 9 + wob, y + 6, x - 9 + wob, y - 8, x + wob, y - 9);
        drop.curveTo(x + 9 + wob, y - 8, x + 9 + wob, y + 6, x, y + 22);
        g.setColor(new Color(0, 0, 0, 90));
        g.fill(AffineTransform.getTranslateInstance(1, 2).createTransformedShape(drop));
        g.setColor(Theme.HILITE);
        g.fill(drop);
        g.setColor(new Color(255, 255, 255, 160));
        g.fill(new Ellipse2D.Double(x - 4 + wob, y - 5, 4, 4));
        g.setColor(new Color(255, 243, 168, 70));
        g.setStroke(new BasicStroke(1f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 1, new float[]{2, 3}, 0));
        g.draw(new Line2D.Double(x, y + 22, x, cy() - R + TUBE));
    }

    private void paintCenter(Graphics2D g, double R) {
        Pangenome p = pg();
        double x = cx(), y = cy();
        long pos = (long) Math.floor(top());
        String gene = Genes.at(track.genes(), pos);
        g.setFont(getFont().deriveFont(Font.BOLD, (float) Math.max(12, Math.min(22, R * 0.09))));
        FontMetrics fm = g.getFontMetrics();
        String head = p.label(Math.min(pos, p.length() - 1)) + (gene != null ? " · " + gene : "");
        g.setColor(Theme.HILITE);
        g.drawString(head, (float) (x - fm.stringWidth(head) / 2.0), (float) (y - R * 0.18));
        g.setFont(getFont().deriveFont((float) Math.max(10, Math.min(12.5, R * 0.05))));
        fm = g.getFontMetrics();
        List<String> lines = new ArrayList<>();
        int s = p.siteAt(pos);
        if (s < 0) {
            int i = p.firstSiteFrom(pos);
            if (i < p.normalSites() && p.siteStart(i) - pos < 3) s = i;
        }
        if (s >= 0) {
            Site site = p.site(s);
            Integer[] ord = new Integer[site.alleleCount()];
            for (int a = 0; a < ord.length; a++) ord[a] = a;
            Arrays.sort(ord, (a, b) -> Integer.compare(site.allele(b).count(), site.allele(a).count()));
            int P = Math.max(1, p.hapCount());
            for (int k = 0; k < Math.min(4, ord.length); k++) {
                int a = ord[k];
                String tok = a == site.ref() ? "backbone" : track.alleleToken(s, a);
                if (tok.length() > 30) tok = tok.substring(0, 29) + "…";
                lines.add(tok + "  " + Math.round(1000.0 * site.allele(a).count() / P) / 10.0 + "%");
            }
            if (ord.length > 4) lines.add("+ " + (ord.length - 4) + " rarer alleles");
        } else lines.add("no variation under the needle");
        int fh = ed.focusIndex();
        double ly = y - R * 0.18 + 22;
        for (String l : lines) {
            g.setColor(new Color(0xD9D3F2));
            g.drawString(l, (float) (x - fm.stringWidth(l) / 2.0), (float) ly);
            ly += fm.getHeight();
        }
        ly += 6;
        if (fh >= 0) {
            String f = p.hap(fh).name() + (ed.selected().size() > 1 ? "  +" + (ed.selected().size() - 1) + " selected" : "");
            g.setColor(Theme.FOCUS);
            g.drawString(f, (float) (x - fm.stringWidth(f) / 2.0), (float) ly);
            ly += fm.getHeight();
        }
        g.setFont(getFont().deriveFont(10f));
        fm = g.getFontMetrics();
        String hint = "drag to turn · scroll to zoom the top · double-click to bring a spot up";
        g.setColor(Theme.MUTED);
        g.drawString(hint, (float) (x - fm.stringWidth(hint) / 2.0), (float) (getHeight() - 10));
        String circ = p.hasWrapEdge() ? "circular graph" : "linear graph drawn as a wheel (its ends meet at " + p.label(0) + ", dashed)";
        g.drawString(circ, 10, 16);
        panographics.model.ReadSet rs = ed.reads();
        if (rs != null) {
            g.setColor(new Color(0xBFF5EF));
            g.drawString(String.format("outer ring: coverage of %,d reads (%s), up to %,d deep; stripes where a fifth of them show another base",
                    rs.size(), rs.source, rs.maxDepth()), 10, 30);
        }
    }

    private void paintHover(Graphics2D g) {
        if (hover == null || hover.site() < 0 || dragging) return;
        Pangenome p = pg();
        Site site = p.site(hover.site());
        String where = p.label(p.siteStart(hover.site()));
        String t;
        if (site.tail()) {
            int total = 0;
            for (int a = 1; a < site.alleleCount(); a++) total += site.allele(a).count();
            t = total + " private ends leave after " + p.label(p.siteStart(hover.site()) - 1);
        } else if (hover.allele() < 0) {
            int other = 0;
            for (int a = 0; a < site.alleleCount(); a++) if (a != site.ref()) other += site.allele(a).count();
            t = where + " · " + site.alleleCount() + " alleles · " + other + " differ";
        } else t = where + " · " + (hover.allele() == site.ref() ? "backbone" : track.alleleToken(hover.site(), hover.allele()))
                + " · " + site.allele(hover.allele()).count() + " haplotypes";
        g.setFont(getFont().deriveFont(10.5f));
        Theme.pill(g, t, Math.max(120, Math.min(mx, getWidth() - 120)), my - 18, new Color(0x2B2547), new Color(0xEDE7FF));
    }

    // ------------------------------------------------------------------ interaction

    private Hot hit(double x, double y) {
        if (sceneTurn != 0) { // the shapes were recorded before the cached image was turned
            Point2D q = AffineTransform.getRotateInstance(-sceneTurn, cx(), cy()).transform(new Point2D.Double(x, y), null);
            x = q.getX();
            y = q.getY();
        }
        Hot best = null;
        for (int i = hots.size() - 1; i >= 0; i--) {
            Hot h = hots.get(i);
            Shape s = new BasicStroke(h.allele() < 0 ? 6f : 8f).createStrokedShape(h.shape());
            if (s.contains(x, y)) {
                if (best == null || best.allele() < 0 && h.allele() >= 0) best = h;
                if (best.allele() >= 0) break;
            }
        }
        return best;
    }

    private boolean onWheel(double x, double y) {
        double d = Math.hypot(x - cx(), y - cy()), R = radius();
        return d > R - 70 && d < R + 70;
    }

    private final class Mouse extends MouseAdapter {
        @Override public void mousePressed(MouseEvent e) {
            requestFocusInWindow();
            pressX = mx = e.getX();
            pressY = my = e.getY();
            dragged = false;
            target = Double.NaN;
            spin = 0;
            if (e.isPopupTrigger()) { popup(e); return; }
            if (SwingUtilities.isLeftMouseButton(e)) {
                dragging = true;
                grabPos = posAt(angleOf(mx, my));
                lastPos = top();
                lastDragNanos = System.nanoTime();
                timer.stop();
            }
        }

        @Override public void mouseDragged(MouseEvent e) {
            mx = e.getX();
            my = e.getY();
            if (!dragging) return;
            if (Math.hypot(mx - pressX, my - pressY) > 3) dragged = true;
            if (!dragged) return;
            // keep the grabbed base under the pointer: solve for the top position that puts it there
            double th = angleOf(mx, my);
            double y = (th + Math.PI / 2) / Math.PI;
            y = y - 2 * Math.floor((y + 1) / 2);
            double k = k(), ay = Math.abs(y);
            double xx = Math.signum(y) * ay / ((1 + k) - k * ay);
            double newTop = wrap(grabPos - xx / 2 * L());
            long now = System.nanoTime();
            double dt = Math.max(1, (now - lastDragNanos) / 16e6);
            spin = wrapHalf((newTop - top()) / L()) * L() / dt;
            lastDragNanos = now;
            track.setCenter(newTop);
        }

        @Override public void mouseReleased(MouseEvent e) {
            if (e.isPopupTrigger()) { popup(e); dragging = false; return; }
            boolean wasDrag = dragged;
            dragging = false;
            repaint(); // at rest: draw it sharp
            if (wasDrag) {
                if (System.nanoTime() - lastDragNanos > 80_000_000) spin = 0; // let go after stopping: no fling
                timer.start();
                return;
            }
            spin = 0;
            if (!SwingUtilities.isLeftMouseButton(e)) return;
            Hot h = hit(e.getX(), e.getY());
            if (e.getClickCount() == 2) {
                if (onWheel(e.getX(), e.getY())) bringToTop(h != null && h.site() >= 0
                        ? (pg().siteStart(h.site()) + pg().siteEnd(h.site())) / 2.0 : posAt(angleOf(e.getX(), e.getY())));
                return;
            }
            if (h != null && h.site() >= 0) ed.selectSite(h.site(), h.allele());
        }

        @Override public void mouseMoved(MouseEvent e) {
            mx = e.getX();
            my = e.getY();
            Hot h = hit(mx, my);
            if (h != hover) {
                hover = h;
                setCursor(Cursor.getPredefinedCursor(h != null ? Cursor.HAND_CURSOR : onWheel(mx, my) ? Cursor.MOVE_CURSOR : Cursor.DEFAULT_CURSOR));
            }
            repaint();
        }

        @Override public void mouseExited(MouseEvent e) { hover = null; repaint(); }

        @Override public void mouseWheelMoved(MouseWheelEvent e) { zoom(Math.pow(1.2, e.getPreciseWheelRotation())); }

        private void popup(MouseEvent e) {
            Hot h = hit(e.getX(), e.getY());
            if (h != null && h.site() >= 0) track.strandMenu(WheelView.this, h.site(), h.allele(), e.getX(), e.getY());
            else if (onWheel(e.getX(), e.getY())) {
                long q = (long) Math.floor(posAt(angleOf(e.getX(), e.getY())));
                track.baseMenu(WheelView.this, q, e.getX(), e.getY());
            }
        }
    }

    /** Renders the wheel into an image (--render --wheel). */
    public java.awt.image.BufferedImage render(int w, int h) {
        setSize(w, h);
        java.awt.image.BufferedImage img = new java.awt.image.BufferedImage(w, h, java.awt.image.BufferedImage.TYPE_INT_RGB);
        Graphics2D g = img.createGraphics();
        paintView(g);
        g.dispose();
        return img;
    }
}

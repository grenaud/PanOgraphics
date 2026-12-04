package panographics.ui;

import panographics.model.*;

import javax.swing.*;
import java.awt.*;
import java.awt.event.*;
import java.awt.geom.*;
import java.util.*;
import java.util.List;

/**
 * The goo strand view: the backbone is a tube of goo running left to right; at every variable site it splits into
 * one strand per allele, as thick as the number of haplotypes carrying it. The selected haplotype runs through it
 * as a bright thread.
 *
 * <p>Detail follows zoom: far out, sites are drips hanging from the tube (longer = more haplotypes differ); closer,
 * bubbles with strands; closest, individual bases.
 *
 * <p>Drawing is done the way map viewers do it. Everything that moves with the genome is drawn once into a
 * <b>scene</b> image three screens wide (the view plus one screen on either side), at the screen's pixel density.
 * Panning slides that image; hovering draws only a small overlay; zooming and animated moves stretch the image until
 * the motion stops, and then the scene is drawn again, sharp. Labels that stay put (names, legends) are drawn on top
 * every frame. Nothing is drawn while nothing changes.
 */
public final class GooTrack extends JComponent {

    // ------------------------------------------------------------------ layout

    static final int RULER_H = 26, GENE_Y = 30, GENE_H = 18, GOO_TOP = 54, ROW_H = 15, NAME_W = 150;
    static final double TUBE = 15;          // tube thickness (all haplotypes)
    static final double DRIP_BPP = 2.2;     // above this many bp per pixel, sites are drawn as drips
    static final double BASE_BPP = 0.11;    // below this, bases are written out
    static final int MAX_LANES = 9;

    final Session ed;
    double x0 = 0, bpp = 10;                // view: backbone position at the left edge; bp per pixel
    private double tx0 = Double.NaN, tbpp;  // view tween target
    final List<Track> tracks = new ArrayList<>();
    /** The reads lane (empty until reads are loaded). */
    final ReadsLane reads = new ReadsLane(this);
    /** The read last clicked (outlined in gold), or -1. */
    private int chosenRead = -1;
    private ReadSet chosenReads;

    public void setTracks(List<Track> ts) {
        tracks.clear();
        tracks.addAll(ts);
        invalidateScene();
    }
    private int matrixScroll;

    /** Runs only while an animated move is under way. */
    private final javax.swing.Timer timer;

    // the scene (see the class comment)
    private java.awt.image.BufferedImage scene;
    private double sceneX0, sceneBpp, sceneScale;
    private int sceneW, sceneH, sceneContent = -1;
    private int content;                     // bumped whenever what the scene shows changes (not the view)
    /** Width of the area being drawn: the scene's while drawing it, else the component's. */
    private int vw;
    /** While zooming, the old scene is stretched; it is drawn again sharp once the wheel rests. */
    private final javax.swing.Timer settle;
    private boolean stretching;

    // caches (cleared on model change)
    private final Map<Allele, String> tokenCache = new IdentityHashMap<>();
    private final Map<Haplotype, int[]> devCache = new IdentityHashMap<>();
    private int[][] selCounts;
    private int selCountsVersion = -1, selCountsSel = -1, selVersion;
    private List<Genes.Placed> genes = List.of();
    private int genesVersion = -1;

    // interaction
    private Hit hover = Hit.NONE;
    /** Strands drawn into the scene, in scene coordinates (for hit testing). */
    private final List<StrandGeo> geo = new ArrayList<>();
    private double mx = -1, my = -1, pressX, pressY, pressX0;
    private boolean panning, dragStarted;
    private Hint hintListener;

    interface Hint { void show(String text); }

    enum HitKind { NONE, STRAND, TUBE, DRIP, GENE, ROW, CELL, TAIL, READ, COVERAGE }

    /** What is under the pointer. For a {@code READ}, {@code site} holds the read's index. */
    record Hit(HitKind kind, int site, int allele, int hap, long pos, String text) {
        static final Hit NONE = new Hit(HitKind.NONE, -1, -1, -1, -1, null);
    }

    /** Where a strand was drawn in the scene (for hit testing). */
    record StrandGeo(int site, int allele, double xa, double xb, double y, double th, Shape shape) {}

    public GooTrack(Session ed) {
        this.ed = ed;
        setFocusable(true);
        setFont(new Font(Font.SANS_SERIF, Font.PLAIN, 11));
        setPreferredSize(new Dimension(900, 560));
        ed.onModel(this::modelChanged);
        ed.onSelection(() -> { selVersion++; invalidateScene(); });
        Mouse m = new Mouse();
        addMouseListener(m);
        addMouseMotionListener(m);
        addMouseWheelListener(m);
        installKeys();
        timer = new javax.swing.Timer(16, e -> step());
        settle = new javax.swing.Timer(160, e -> { stretching = false; repaint(); });
        settle.setRepeats(false);
        addComponentListener(new ComponentAdapter() {
            @Override public void componentResized(ComponentEvent e) { vw = getWidth(); clampView(); viewChanged(); }
        });
    }

    void setHintListener(Hint h) { hintListener = h; }

    private void hint(String s) { if (hintListener != null) hintListener.show(s); }

    private Pangenome pg() { return ed.pg(); }

    // ------------------------------------------------------------------ coordinates

    double px(double pos) { return (pos - x0) / bpp; }

    double pos(double x) { return x0 + x * bpp; }

    double tubeY() { return GOO_TOP + gooH() / 2.0; }

    double gooH() { return Math.max(150, Math.min(300, getHeight() * 0.42)); }

    double tracksTop() { return GOO_TOP + gooH() + 6; }

    double readsTop() { return tracksTop() + tracks.size() * 26; }

    double matrixTop() { return readsTop() + reads.height(getHeight()) + 4; }

    /** Width of what is being drawn: the scene's while it is drawn, else the view's. */
    int vwidth() { return vw > 0 ? vw : getWidth(); }

    // ------------------------------------------------------------------ view

    public void fitView() {
        long L = Math.max(1, pg().length());
        animateTo(0, L / (double) Math.max(200, getWidth()));
    }

    /** Shows backbone positions [from, to) with a little margin. */
    public void showRange(double from, double to) {
        double w = Math.max(200, getWidth());
        double span = Math.max(to - from, 20);
        double nb = span * 1.15 / w;
        animateTo((from + to) / 2 - nb * w / 2, nb);
    }

    /** Backbone position at the middle of the view (the wheel's needle points at it too). */
    public double center() { return x0 + Math.max(1, getWidth()) * bpp / 2; }

    /** Moves the view so {@code pos} is in the middle, keeping the zoom; no animation. */
    public void setCenter(double pos) {
        x0 = pos - Math.max(1, getWidth()) * bpp / 2;
        tx0 = Double.NaN;
        viewChanged();
    }

    /** Sets the zoom (bp per pixel) around the middle of the view. */
    public void setBpp(double nbpp) {
        double c = center();
        bpp = Math.max(0.02, Math.min(nbpp, maxBpp()));
        x0 = c - Math.max(1, getWidth()) * bpp / 2;
        tx0 = Double.NaN;
        stretch();
        viewChanged();
    }

    public void centerOn(double pos) {
        double w = Math.max(200, getWidth());
        double nb = Math.min(bpp, 0.6);
        animateTo(pos - nb * w / 2, nb);
    }

    /** Moves the view to {@code nx0} at {@code nbpp}: a short glide on screen, a jump when not showing. */
    void animateTo(double nx0, double nbpp) {
        if (!isShowing() || getWidth() == 0) {
            x0 = nx0;
            bpp = nbpp;
            tx0 = Double.NaN;
            clampView();
            viewChanged();
        } else {
            tx0 = nx0;
            tbpp = nbpp;
            timer.start();
        }
    }

    public void zoom(double factor, double atX) {
        double p = pos(atX);
        bpp = Math.max(0.02, Math.min(bpp * factor, maxBpp()));
        x0 = p - atX * bpp;
        tx0 = Double.NaN;
        clampView();
        stretch();
        viewChanged();
    }

    /** Keeps stretching the current scene for a moment instead of drawing it again at every zoom step. */
    private void stretch() {
        stretching = true;
        settle.restart();
    }

    private double maxBpp() { return Math.max(1, pg().length() * 1.2 / Math.max(200, getWidth())); }

    private void clampView() {
        double w = Math.max(1, getWidth()), L = pg().length();
        bpp = Math.max(0.02, Math.min(bpp, maxBpp()));
        double span = w * bpp;
        if (span >= L) x0 = (L - span) / 2;
        else x0 = Math.max(-span * 0.1, Math.min(x0, L - span * 0.9));
    }

    /** Left end of what is being drawn (the view, or the scene while it is drawn), clamped to the genome. */
    double viewFrom() { return Math.max(0, x0); }

    /** Right end of what is being drawn; {@code vw} is the scene's width while it is drawn, else the view's. */
    double viewTo() { return Math.min(pg().length(), x0 + (vw > 0 ? vw : getWidth()) * bpp); }

    /** Listeners told when the visible window moves (the ring view follows). */
    private final List<Runnable> viewListeners = new ArrayList<>();

    void onView(Runnable r) { viewListeners.add(r); }

    private double lastX0 = Double.NaN, lastBpp = Double.NaN;

    // ------------------------------------------------------------------ model reactions

    private void modelChanged() {
        hover = Hit.NONE;
        if (chosenReads != ed.reads()) { chosenRead = -1; chosenReads = null; reads.scroll = 0; }
        tokenCache.clear();
        devCache.clear();
        selCounts = null;
        invalidateScene();
    }

    /** What the scene shows has changed (not just where the view is). */
    void invalidateScene() {
        content++;
        repaint();
    }

    /** The view moved: tell the ring and the wheel, and repaint. */
    private void viewChanged() {
        if (x0 != lastX0 || bpp != lastBpp) {
            lastX0 = x0;
            lastBpp = bpp;
            for (Runnable r : viewListeners) r.run();
        }
        repaint();
    }

    /** One frame of an animated move. */
    private void step() {
        if (!Double.isNaN(tx0)) {
            stretching = true; // glide on the stretched scene; it is drawn sharp when the move ends
            double k = 0.22;
            x0 += (tx0 - x0) * k;
            bpp = Math.exp(Math.log(bpp) + (Math.log(tbpp) - Math.log(bpp)) * k);
            if (Math.abs(tx0 - x0) < bpp * 0.5 && Math.abs(Math.log(tbpp / bpp)) < 0.01) {
                x0 = tx0;
                bpp = tbpp;
                tx0 = Double.NaN;
                clampView();
            }
        }
        if (Double.isNaN(tx0)) {
            timer.stop();
            if (!settle.isRunning()) stretching = false;
        }
        viewChanged();
    }

    // ------------------------------------------------------------------ cached data

    int[][] selectionCounts() {
        Pangenome p = pg();
        int key = selVersion;
        if (selCounts != null && selCountsVersion == p.version() && selCountsSel == key) return selCounts;
        BitSet sel = ed.selectedBits();
        int[][] out = new int[p.siteCount()][];
        if (sel.cardinality() > 0) for (int s = 0; s < p.siteCount(); s++) out[s] = ed.alleleCounts(s, sel);
        selCounts = out;
        selCountsVersion = p.version();
        selCountsSel = key;
        return out;
    }

    String alleleToken(int s, int a) {
        Pangenome p = pg();
        Site site = p.site(s);
        Allele al = site.allele(a);
        String t = tokenCache.get(al);
        if (t == null) {
            if (a == site.ref()) t = "backbone";
            else if (site.tail()) t = "private end (" + al.length() + " bp)";
            else {
                try {
                    StringBuilder sb = new StringBuilder();
                    List<Mut> ms = Notation.forLabels(p, Notation.diff(site.refAllele().seq, al.seq, p.siteStart(s)));
                    for (Mut m : ms) {
                        if (sb.length() > 0) sb.append(' ');
                        sb.append(Notation.token(p, m));
                    }
                    t = sb.length() == 0 ? "same bases" : sb.toString();
                } catch (RuntimeException e) {
                    t = al.length() + " bp";
                }
            }
            tokenCache.put(al, t);
        }
        return t;
    }

    int[] deviations(int h) {
        Haplotype hap = pg().hap(h);
        int[] d = devCache.get(hap);
        if (d == null) {
            d = pg().deviations(h);
            devCache.put(hap, d);
        }
        return d;
    }

    List<Genes.Placed> genes() {
        if (genesVersion != pg().version()) {
            genes = Genes.place(pg());
            genesVersion = pg().version();
        }
        return genes;
    }

    /** Lane of each allele (0 = on the tube; then below, above, below, ...), with rare alleles bundled. */
    int[] lanes(Site site) {
        int n = site.alleleCount();
        Integer[] ord = new Integer[n];
        for (int i = 0; i < n; i++) ord[i] = i;
        Arrays.sort(ord, (x, y) -> x == site.ref() ? -1 : y == site.ref() ? 1
                : Integer.compare(site.allele(y).count(), site.allele(x).count()));
        int[] lane = new int[n];
        int next = 1;
        for (int r = 0; r < n; r++) {
            int a = ord[r];
            if (a == site.ref()) lane[a] = 0;
            else {
                int k = Math.min(next, MAX_LANES - 1);
                lane[a] = (k % 2 == 1) ? (k + 1) / 2 : -(k / 2);
                next++;
            }
        }
        return lane;
    }

    /** Color of allele {@code a} at site {@code s}, shared by every view. */
    Color alleleColor(int s, int a) {
        Site site = pg().site(s);
        if (a < 0) return Theme.ERROR;
        if (a == site.ref()) return Theme.BACKBONE;
        int[] lane = lanes(site);
        return laneColor(lane[a]);
    }

    static Color laneColor(int lane) {
        if (lane == 0) return Theme.BACKBONE;
        return Theme.PALETTE[(1 + (Math.abs(lane) - 1) * 2 + (lane < 0 ? 1 : 0)) % Theme.PALETTE.length];
    }

    double thickness(int count) {
        int P = Math.max(1, pg().hapCount());
        if (count <= 0) return 0;
        return Math.max(1.8, TUBE * Math.sqrt(count / (double) P));
    }

    // ------------------------------------------------------------------ painting

    @Override
    protected void paintComponent(Graphics g0) {
        Graphics2D g = (Graphics2D) g0.create();
        int w = getWidth(), h = getHeight();
        vw = w;
        paintBackground(g, w, h);
        if (pg().length() == 0 || w <= 0 || h <= 0) {
            g.dispose();
            return;
        }
        double scale = deviceScale(g);
        if (needsScene(w, h, scale)) renderScene(w, h, scale);
        // slide (and, while zooming, stretch) the scene into place
        AffineTransform at = sceneToScreen();
        at.scale(1 / sceneScale, 1 / sceneScale);
        Graphics2D gs = (Graphics2D) g.create();
        gs.setRenderingHint(RenderingHints.KEY_INTERPOLATION, sceneBpp == bpp
                ? RenderingHints.VALUE_INTERPOLATION_NEAREST_NEIGHBOR : RenderingHints.VALUE_INTERPOLATION_BILINEAR);
        gs.drawImage(scene, at, null);
        gs.dispose();
        Theme.hints(g);
        paintHoverStrand(g);
        paintReadOutlines(g);
        paintFixed(g, w, h);
        paintHover(g, w);
        g.dispose();
    }

    /** Pixels per logical pixel of the screen (2 on a typical high-density display). */
    private static double deviceScale(Graphics2D g) {
        AffineTransform t = g.getDeviceConfiguration() != null ? g.getDeviceConfiguration().getDefaultTransform() : null;
        double s = t != null ? t.getScaleX() : g.getTransform().getScaleX();
        return Math.max(1, Math.min(4, s));
    }

    /** Maps scene coordinates (logical pixels) to screen coordinates. */
    private AffineTransform sceneToScreen() {
        AffineTransform at = AffineTransform.getTranslateInstance((sceneX0 - x0) / bpp, 0);
        at.scale(sceneBpp / bpp, 1);
        return at;
    }

    /** Screen x to scene x. */
    private double toScene(double x) { return (x0 + x * bpp - sceneX0) / sceneBpp; }

    private boolean needsScene(int w, int h, double scale) {
        if (scene == null || sceneContent != content || sceneH != h || sceneScale != scale || sceneW != 3 * w) return true;
        double ratio = sceneBpp / bpp;
        if (ratio != 1 && (!stretching || ratio > 4 || ratio < 0.25)) return true;
        double a = Math.max(0, (sceneX0 - x0) / bpp), b = Math.min(w, (sceneX0 + sceneW * sceneBpp - x0) / bpp);
        return (b - a) / w < (ratio == 1 ? 0.999 : 0.7);
    }

    /** Draws everything that moves with the genome, for the view plus one screen on either side. */
    private void renderScene(int w, int h, double scale) {
        int sw = 3 * w;
        int iw = (int) Math.ceil(sw * scale), ih = (int) Math.ceil(h * scale);
        if (scene == null || scene.getWidth() != iw || scene.getHeight() != ih) {
            scene = null; // let the old one go first
            scene = new java.awt.image.BufferedImage(iw, ih, java.awt.image.BufferedImage.TYPE_INT_RGB);
        }
        double keepX0 = x0;
        sceneX0 = x0 - w * bpp;
        sceneBpp = bpp;
        sceneW = sw;
        sceneH = h;
        sceneScale = scale;
        sceneContent = content;
        Graphics2D g = scene.createGraphics();
        g.scale(scale, scale);
        x0 = sceneX0;
        vw = sw;
        try {
            paintBackground(g, sw, h);
            paintScene(g, sw, h);
        } finally {
            x0 = keepX0;
            vw = w;
            g.dispose();
        }
    }

    /** The moving content, in the coordinates that {@code x0} and {@code vw} describe. */
    private void paintScene(Graphics2D g, int w, int h) {
        Theme.hints(g);
        geo.clear();
        paintRuler(g, w);
        paintGenes(g, w);
        Shape clip = g.getClip();
        g.clipRect(0, GOO_TOP - 4, w, (int) gooH() + 8);
        if (bpp > DRIP_BPP) paintDrips(g, w);
        else paintBubbles(g, w);
        g.setClip(clip);
        paintTracks(g, w);
        reads.paint(g, w, h);
        paintMatrix(g, w, h);
    }

    /**
     * Draws the current view, exactly as on screen but without the hover label, into {@code g} (for export).
     * {@code g} is in logical pixels; the caller sets any scale.
     */
    public void paintView(Graphics2D g) {
        int w = getWidth(), h = getHeight();
        vw = w;
        Graphics2D c = (Graphics2D) g.create();
        c.clipRect(0, 0, w, h);
        paintBackground(c, w, h);
        paintScene(c, w, h);
        Theme.hints(c);
        paintFixed(c, w, h);
        c.dispose();
        invalidateScene(); // the strand geometry now describes the export, not the scene
    }

    private void paintBackground(Graphics2D g, int w, int h) {
        g.setPaint(new LinearGradientPaint(0, 0, 0, Math.max(1, h), new float[]{0f, 0.5f, 1f},
                new Color[]{Theme.SKY_TOP, Theme.SKY_MID, new Color(0x262447)}));
        g.fillRect(0, 0, w, h);
        g.setColor(new Color(0, 0, 0, 50));
        g.fillRect(0, 0, w, RULER_H);
    }

    /** Labels that stay where they are on screen: legends, track names, the haplotype names of the rows. */
    private void paintFixed(Graphics2D g, int w, int h) {
        Pangenome p = pg();
        g.setFont(getFont().deriveFont(10.5f));
        FontMetrics fm = g.getFontMetrics();
        String numbering = p.numbering();
        if (numbering.length() > 24) numbering = numbering.substring(0, 23) + "…";
        String nb = numbering + " numbering";
        g.setColor(new Color(0x8C86A8));
        g.setColor(new Color(21, 23, 46, 200));
        g.fillRect(w - fm.stringWidth(nb) - 14, 0, fm.stringWidth(nb) + 14, 14);
        g.setColor(new Color(0x8C86A8));
        g.drawString(nb, w - fm.stringWidth(nb) - 8, 11);
        g.setFont(getFont().deriveFont(9.5f));
        if (bpp > DRIP_BPP) {
            if (!ed.selected().isEmpty()) {
                g.setColor(Theme.alpha(Theme.CLADE, 200));
                g.drawString("▲ selection differs from backbone", 6, (float) (GOO_TOP + 10));
            }
            g.setColor(new Color(0xB8B2D6));
            g.drawString("▼ haplotypes differing from backbone (log scale)", 6, (float) (GOO_TOP + gooH() - 4));
        }
        double y = tracksTop();
        g.setColor(new Color(0xD9D3F2));
        for (Track t : tracks) {
            g.drawString(t.name + " (" + fmt(t.min) + "–" + fmt(t.max) + ")", 6, (float) y + 11);
            y += 26;
        }
        reads.paintFixed(g, w, h);
        paintMatrixNames(g, w, h);
    }

    /** The hovered and the chosen read, outlined (over the scene). */
    private void paintReadOutlines(Graphics2D g) {
        if (chosenRead >= 0 && chosenReads == ed.reads()) reads.outline(g, chosenRead, Theme.FOCUS, 1.6f);
        if (hover.kind() == HitKind.READ) reads.outline(g, hover.site(), Color.WHITE, 1.2f);
    }

    /** The hovered strand, brightened (drawn over the scene so that hovering never redraws it). */
    private void paintHoverStrand(Graphics2D g) {
        if (hover.kind() != HitKind.STRAND || scene == null) return;
        for (StrandGeo sg : geo) {
            if (sg.site() != hover.site() || sg.allele() != hover.allele() || sg.shape() == null) continue;
            Graphics2D c = (Graphics2D) g.create();
            c.transform(sceneToScreen());
            c.setStroke(new BasicStroke((float) Math.max(2, sg.th() * 0.6), BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
            c.setColor(new Color(255, 255, 255, 80));
            c.draw(sg.shape());
            c.dispose();
        }
    }

    private void paintRuler(Graphics2D g, int w) {
        Pangenome p = pg();
        double span = w * bpp;
        double[] steps = {1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000, 10000};
        double step = steps[steps.length - 1];
        for (double s : steps) if (s / bpp >= 80) { step = s; break; }
        g.setFont(getFont().deriveFont(10.5f));
        FontMetrics fm = g.getFontMetrics();
        long from = (long) Math.max(0, Math.floor(x0 / step) * step), to = (long) Math.min(p.length(), x0 + span);
        for (long q = from; q <= to; q += (long) step) {
            double x = px(q);
            if (x < -40 || x > w + 40) continue;
            g.setColor(new Color(255, 255, 255, 60));
            g.drawLine((int) x, RULER_H - 6, (int) x, RULER_H);
            String lab = p.label(Math.min(q, p.length() - 1));
            g.setColor(new Color(0xD9D3F2));
            g.drawString(lab, (int) x - fm.stringWidth(lab) / 2, RULER_H - 9);
        }
        g.setColor(new Color(255, 255, 255, 30));
        g.drawLine(0, RULER_H, w, RULER_H);
    }

    private void paintGenes(Graphics2D g, int w) {
        List<Genes.Placed> gs = genes();
        if (gs.isEmpty()) return;
        g.setFont(getFont().deriveFont(Font.BOLD, 10f));
        FontMetrics fm = g.getFontMetrics();
        for (Genes.Placed pl : gs) {
            double a = px(pl.from()), b = px(pl.to());
            if (b < 0 || a > w) continue;
            boolean trna = pl.f().kind() == Genes.Kind.TRNA;
            double y = GENE_Y + (trna ? 5 : 0), hh = trna ? GENE_H - 10 : GENE_H;
            Color c = Genes.color(pl.f());
            g.setColor(Theme.alpha(c, trna ? 140 : 200));
            g.fill(new RoundRectangle2D.Double(a, y, Math.max(1.5, b - a), hh, hh, hh));
            String name = pl.f().name() + (pl.f().minus() ? " ◂" : "");
            if (!trna && b - a > fm.stringWidth(name) + 8) {
                double cx = Math.max(Math.max(a, 0) + fm.stringWidth(name) / 2.0 + 4, Math.min((a + b) / 2, Math.min(b, w) - fm.stringWidth(name) / 2.0 - 4));
                g.setColor(Theme.INK);
                g.drawString(name, (float) (cx - fm.stringWidth(name) / 2.0), (float) (y + hh / 2 + fm.getAscent() / 2.0 - 1));
            } else if (trna && b - a > fm.stringWidth(pl.f().name()) + 2 && bpp < 1.5) {
                g.setColor(new Color(0xD9D3F2));
                g.drawString(pl.f().name(), (float) ((a + b) / 2 - fm.stringWidth(pl.f().name()) / 2.0), (float) (y - 2));
            }
        }
    }

    private void paintTube(Graphics2D g, double xa, double xb, double th) {
        double yT = tubeY();
        if (xb <= xa) return;
        Line2D.Double path = new Line2D.Double(xa, yT, xb, yT);
        g.setStroke(new BasicStroke((float) th + 3, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        g.setColor(new Color(0, 0, 0, 80));
        g.draw(path);
        g.setPaint(new GradientPaint(0, (float) (yT - th / 2), Theme.brighter(Theme.BACKBONE, 0.3), 0, (float) (yT + th / 2), Theme.darker(Theme.BACKBONE, 0.35)));
        g.setStroke(new BasicStroke((float) th, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        g.draw(path);
        g.setColor(new Color(255, 255, 255, 70));
        g.setStroke(new BasicStroke((float) Math.max(1, th / 5), BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        g.draw(AffineTransform.getTranslateInstance(0, -th * 0.22).createTransformedShape(path));
    }

    /** Far out: one drip per pixel column, as long as the share of haplotypes that differ there. */
    private void paintDrips(Graphics2D g, int w) {
        Pangenome p = pg();
        int P = Math.max(1, p.hapCount());
        double yT = tubeY();
        paintTube(g, Math.max(px(0), -20), Math.min(px(p.length()), w + 20), TUBE);
        int[][] sc = selectionCounts();
        int nSel = ed.selected().size();
        double[] col = new double[w + 1], colSel = new double[w + 1];
        int[] colSite = new int[w + 1];
        Arrays.fill(colSite, -1);
        int s0 = p.firstSiteFrom((long) viewFrom());
        double maxLen = gooH() / 2 - 18;
        for (int s = s0; s < p.normalSites(); s++) {
            long st = p.siteStart(s);
            if (st > viewTo()) break;
            int x = (int) Math.round(px((st + p.siteEnd(s)) / 2.0));
            if (x < 0 || x > w) continue;
            Site site = p.site(s);
            int other = 0;
            for (int a = 0; a < site.alleleCount(); a++) if (a != site.ref()) other += site.allele(a).count();
            double f = Math.log1p(other) / Math.log1p(P);
            if (f > col[x]) {
                col[x] = f;
                colSite[x] = s;
            }
            if (nSel > 0 && sc[s] != null) {
                int o = 0;
                for (int a = 0; a < sc[s].length; a++) if (a != site.ref()) o += sc[s][a];
                double fs = o / (double) nSel;
                colSel[x] = Math.max(colSel[x], fs);
            }
        }
        for (int x = 0; x <= w; x++) {
            if (col[x] <= 0) continue;
            double len = 4 + col[x] * maxLen;
            double yb = yT + TUBE / 2 - 1;
            g.setStroke(new BasicStroke(2.2f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
            g.setColor(Theme.alpha(Theme.mix(Theme.BACKBONE, Theme.PALETTE[2], col[x]), 210));
            g.draw(new Line2D.Double(x, yb, x, yb + len));
            g.fill(new Ellipse2D.Double(x - 2.2, yb + len - 1, 4.4, 4.4));
            if (colSel[x] > 0) {
                double ls = 4 + colSel[x] * maxLen * 0.3;
                g.setColor(Theme.alpha(Theme.CLADE, 220));
                g.setStroke(new BasicStroke(2.2f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
                g.draw(new Line2D.Double(x, yT - TUBE / 2 + 1, x, yT - TUBE / 2 + 1 - ls));
            }
            geo.add(new StrandGeo(colSite[x], -1, x - 1.5, x + 1.5, yb + len / 2, len, null));
        }
        paintTails(g, w);
        paintFocusBeads(g, w);
    }

    /** Beads on the tube where the focus haplotype differs, with its mutation names when there is room. */
    private void paintFocusBeads(Graphics2D g, int w) {
        int fh = ed.focusIndex();
        if (fh < 0) return;
        Pangenome p = pg();
        double yT = tubeY();
        g.setFont(getFont().deriveFont(Font.BOLD, 10f));
        FontMetrics fm = g.getFontMetrics();
        double[] rowRight = {-1e9, -1e9, -1e9};
        for (int s : deviations(fh)) {
            if (s >= p.normalSites()) continue;
            double x = px((p.siteStart(s) + p.siteEnd(s)) / 2.0);
            if (x < -10 || x > w + 10) continue;
            int c = p.site(s).code(fh);
            Color col = c >= 0 ? Theme.FOCUS : Theme.ERROR;
            g.setColor(Theme.darker(col, 0.5));
            g.fill(new Ellipse2D.Double(x - 4.5, yT - 4.5, 9, 9));
            g.setColor(col);
            g.fill(new Ellipse2D.Double(x - 3.5, yT - 3.5, 7, 7));
            String t = c >= 0 ? alleleToken(s, c) : "?";
            if (t.length() > 14) t = t.substring(0, 13) + "…";
            int tw = fm.stringWidth(t) + 12;
            int row = -1;
            for (int r = 0; r < rowRight.length; r++) if (x - tw / 2.0 > rowRight[r] + 3) { row = r; break; }
            if (row >= 0) {
                double ly = yT - TUBE - 10 - row * 17;
                g.setColor(new Color(255, 255, 255, 50));
                g.draw(new Line2D.Double(x, yT - 5, x, ly + 4));
                Theme.pill(g, t, x, ly, new Color(0x2B2547), Theme.FOCUS);
                rowRight[row] = x + tw / 2.0;
            }
            geo.add(new StrandGeo(s, c, x - 5, x + 5, yT, 10, null));
        }
    }

    /** Closer: each site as a bubble with one goo strand per allele. */
    private void paintBubbles(Graphics2D g, int w) {
        Pangenome p = pg();
        double yT = tubeY();
        int[][] sc = selectionCounts();
        int nSel = ed.selected().size();
        int fh = ed.focusIndex();
        boolean bases = bpp < BASE_BPP;
        double laneGap = Math.min(24, (gooH() / 2 - 16) / ((MAX_LANES + 1) / 2.0));
        int s0 = p.firstSiteFrom((long) viewFrom());
        double from = viewFrom(), to = viewTo();

        // the tube, interrupted where sites split it
        List<double[]> gaps = new ArrayList<>();
        List<Integer> vis = new ArrayList<>();
        for (int s = Math.max(0, s0 - 1); s < p.normalSites(); s++) {
            long st = p.siteStart(s), en = p.siteEnd(s);
            if (st > to + 1) break;
            if (en < from - 1) continue;
            vis.add(s);
            double[] xs = siteX(s);
            gaps.add(xs);
        }
        double cursor = Math.max(px(0), -20);
        double end = Math.min(px(p.length()), w + 20);
        for (double[] xs : gaps) {
            if (xs[0] > cursor) paintTube(g, cursor, xs[0], TUBE);
            cursor = Math.max(cursor, xs[1]);
        }
        if (end > cursor) paintTube(g, cursor, end, TUBE);

        // strands
        Site selSite = ed.selectedSite();
        for (int s : vis) {
            Site site = p.site(s);
            double[] xs = siteX(s);
            int[] lane = lanes(site);
            int n = site.alleleCount();
            Integer[] order = new Integer[n];
            for (int i = 0; i < n; i++) order[i] = i;
            Arrays.sort(order, (x, y) -> Integer.compare(Math.abs(lane[y]), Math.abs(lane[x]))); // far lanes first
            for (int a : order) {
                Allele al = site.allele(a);
                double th = thickness(al.count());
                if (th < 0.3 && a != site.ref()) continue;
                double ly = yT + lane[a] * laneGap;
                Shape sh = strandPath(xs[0], xs[1], yT, ly);
                Color base = a == site.ref() ? Theme.BACKBONE : laneColor(lane[a]);
                boolean chosen = site == selSite && ed.selectedAllele() == a;
                g.setStroke(new BasicStroke((float) th + 2.5f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
                g.setColor(new Color(0, 0, 0, 90));
                g.draw(sh);
                g.setStroke(new BasicStroke((float) Math.max(th, 0.8), BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
                g.setColor(chosen ? Theme.brighter(base, 0.45) : base);
                g.draw(sh);
                if (th > 4) {
                    g.setColor(new Color(255, 255, 255, 60));
                    g.setStroke(new BasicStroke((float) th / 5, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
                    g.draw(AffineTransform.getTranslateInstance(0, -th * 0.2).createTransformedShape(sh));
                }
                if (nSel > 0 && sc[s] != null && sc[s][a] > 0) {
                    double ct = Math.max(1.6, Math.min(th, thickness(sc[s][a])));
                    g.setColor(Theme.alpha(Theme.CLADE, 230));
                    g.setStroke(new BasicStroke((float) ct, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
                    g.draw(sh);
                }
                if (chosen) {
                    g.setColor(Theme.HILITE);
                    g.setStroke(new BasicStroke(1.2f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 1, new float[]{3, 3}, 0));
                    g.draw(new BasicStroke((float) th + 6, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND).createStrokedShape(sh));
                }
                geo.add(new StrandGeo(s, a, xs[0], xs[1], ly, Math.max(th, 6), sh));
                if (bases && a != site.ref() && lane[a] != 0) paintAlleleBases(g, al.seq, xs, ly);
            }
            // labels for strands when there is room
            if (xs[1] - xs[0] > 46 && !bases) {
                g.setFont(getFont().deriveFont(9.5f));
                FontMetrics fm = g.getFontMetrics();
                for (int a = 0; a < n; a++) {
                    if (a == site.ref() || site.allele(a).count() == 0 && site != selSite) continue;
                    if (Math.abs(lane[a]) > 2) continue;
                    String t = alleleToken(s, a);
                    if (fm.stringWidth(t) > xs[1] - xs[0] - 6) continue;
                    double ly = yT + lane[a] * laneGap + (lane[a] > 0 ? 13 : -9);
                    g.setColor(new Color(0xEDE7FF));
                    g.drawString(t, (float) ((xs[0] + xs[1]) / 2 - fm.stringWidth(t) / 2.0), (float) ly);
                }
            }
        }
        if (bases) paintBackboneBases(g, w, gaps);
        paintTails(g, w);
        paintFocusThread(g, vis, laneGap);
        if (ed.reads() != null) for (int s : vis) paintReadPellets(g, s, siteX(s), lanes(p.site(s)), yT, laneGap);
    }

    /** Small counters on the strands: how many reads take each allele here. */
    private void paintReadPellets(Graphics2D g, int s, double[] xs, int[] lane, double yT, double laneGap) {
        ReadSet rs = ed.reads();
        if (rs == null || rs.siteReads(s) == 0 || xs[1] - xs[0] < 17) return;
        Site site = pg().site(s);
        g.setFont(getFont().deriveFont(Font.BOLD, 8.5f));
        FontMetrics fm = g.getFontMetrics();
        double cx = (xs[0] + xs[1]) / 2;
        for (int a = 0; a <= site.alleleCount(); a++) {
            boolean novel = a == site.alleleCount();
            int n = rs.support(s, novel ? ReadSet.NOVEL : a);
            if (n == 0) continue;
            double ly = novel ? yT + (MAX_LANES / 2 + 0.6) * laneGap : yT + lane[a] * laneGap;
            String t = Integer.toString(n);
            double w = fm.stringWidth(t) + 8, hgt = 11;
            RoundRectangle2D.Double pill = new RoundRectangle2D.Double(cx - w / 2, ly - hgt / 2, w, hgt, hgt, hgt);
            g.setColor(new Color(0, 0, 0, 90));
            g.fill(new RoundRectangle2D.Double(pill.x + 1, pill.y + 1.5, w, hgt, hgt, hgt));
            g.setColor(novel ? ReadsLane.NOVEL : ReadsLane.COVER);
            g.fill(pill);
            g.setColor(Theme.INK);
            g.drawString(t, (float) (cx - fm.stringWidth(t) / 2.0), (float) (ly + 3.5));
        }
    }

    /** Screen x-range [left anchor end, right anchor start] of a site, widened to stay grabbable. */
    double[] siteX(int s) {
        Pangenome p = pg();
        double a = px(p.siteStart(s)), b = px(p.siteEnd(s));
        double minW = 18;
        if (b - a < minW) {
            double c = (a + b) / 2;
            a = c - minW / 2;
            b = c + minW / 2;
        }
        return new double[]{a, b};
    }

    private Shape strandPath(double xa, double xb, double yT, double ly) {
        Path2D.Double path = new Path2D.Double();
        double neck = Math.min(9, (xb - xa) / 3);
        path.moveTo(xa - 2, yT);
        if (Math.abs(ly - yT) < 0.5) {
            path.lineTo(xb + 2, yT);
            return path;
        }
        path.curveTo(xa + neck * 0.6, yT, xa + neck * 0.4, ly, xa + neck, ly);
        path.lineTo(xb - neck, ly);
        path.curveTo(xb - neck * 0.4, ly, xb - neck * 0.6, yT, xb + 2, yT);
        return path;
    }

    private void paintKnot(Graphics2D g, double x, double y, Color c, double r) {
        if (r <= 0) r = 5;
        g.setColor(new Color(0, 0, 0, 100));
        g.fill(new Ellipse2D.Double(x - r, y - r + 1, 2 * r + 2, 2 * r + 2));
        g.setColor(Theme.darker(c, 0.35));
        g.fill(new Ellipse2D.Double(x - r - 1, y - r - 1, 2 * (r + 1), 2 * (r + 1)));
        g.setColor(c);
        g.fill(new Ellipse2D.Double(x - r, y - r, 2 * r, 2 * r));
        g.setColor(new Color(255, 255, 255, 150));
        g.fill(new Ellipse2D.Double(x - r * 0.5, y - r * 0.6, r * 0.7, r * 0.55));
    }

    private void paintFocusThread(Graphics2D g, List<Integer> vis, double laneGap) {
        int fh = ed.focusIndex();
        if (fh < 0) return;
        Pangenome p = pg();
        double yT = tubeY();
        int w = vw;
        Path2D.Double path = new Path2D.Double();
        double cursor = Math.max(px(0), -20);
        path.moveTo(cursor, yT);
        int dep = p.departure(fh);
        double depX = dep >= 0 ? px(p.siteStart(dep)) : Double.POSITIVE_INFINITY;
        List<double[]> beads = new ArrayList<>();
        for (int s : vis) {
            Site site = p.site(s);
            int c = site.code(fh);
            if (c < 0) continue;
            double[] xs = siteX(s);
            if (xs[0] > depX) break;
            int[] lane = lanes(site);
            if (lane[c] == 0) continue;
            double ly = yT + lane[c] * laneGap;
            Shape sh = strandPath(xs[0], xs[1], yT, ly);
            path.lineTo(xs[0] - 2, yT);
            path.append(sh, true);
            beads.add(new double[]{(xs[0] + xs[1]) / 2, ly, s, c});
        }
        double end = Math.min(Math.min(px(p.length()), w + 20), depX);
        path.lineTo(end, yT);
        g.setStroke(new BasicStroke(5f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        g.setColor(Theme.alpha(Theme.FOCUS, 60));
        g.draw(path);
        g.setStroke(new BasicStroke(2f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND));
        g.setColor(Theme.FOCUS);
        g.draw(path);
        for (double[] b : beads) paintKnot(g, b[0], b[1], Theme.FOCUS, 5.5);
        // the focus thread also has a knot on the tube where it follows the backbone allele at the selected site
        for (int s : vis) {
            Site site = p.site(s);
            int c = site.code(fh);
            if (c < 0 || site.tail()) continue;
            int[] lane = lanes(site);
            if (lane[c] != 0 || site.alleleCount() < 2) continue;
            double[] xs = siteX(s);
            if (xs[1] - xs[0] < 14) continue;
            if (site != ed.selectedSite()) continue; // only where the user is looking
            paintKnot(g, (xs[0] + xs[1]) / 2, yT, Theme.FOCUS, 4);
        }
    }

    private void paintTails(Graphics2D g, int w) {
        Pangenome p = pg();
        double yT = tubeY();
        for (int t = p.normalSites(); t < p.siteCount(); t++) {
            Site ts = p.site(t);
            double x = px(p.siteStart(t));
            if (x > w + 10 || x < -400) continue;
            int lane = 0;
            boolean bundle = ed.selectedSite() != ts;
            for (int a = 1; a < ts.alleleCount(); a++) {
                Allele al = ts.allele(a);
                if (al.count() == 0) continue;
                lane++;
                if (bundle && lane > 1) continue;
                int total = 0;
                for (int b = 1; b < ts.alleleCount(); b++) total += ts.allele(b).count();
                double th = bundle ? thickness(total) : thickness(al.count());
                double drop = Math.min(gooH() / 2 - 8, 26 + lane * 7);
                double len = Math.min(al.length() / bpp, w + 200);
                Path2D.Double path = new Path2D.Double();
                path.moveTo(x, yT);
                path.curveTo(x + 20, yT, x + 22, yT + drop, x + 50, yT + drop);
                path.lineTo(x + 50 + len, yT + drop);
                Color c = Theme.alpha(Theme.PALETTE[(6 + lane) % Theme.PALETTE.length], 200);
                g.setStroke(new BasicStroke((float) th + 2, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 1, new float[]{6, 4}, 0));
                g.setColor(new Color(0, 0, 0, 80));
                g.draw(path);
                g.setStroke(new BasicStroke((float) th, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 1, new float[]{6, 4}, 0));
                g.setColor(c);
                g.draw(path);
                geo.add(new StrandGeo(t, bundle ? -1 : a, x + 30, x + 50 + Math.min(len, 600), yT + drop, Math.max(th, 8), path));
                if (lane == 1) {
                    g.setFont(getFont().deriveFont(9.5f));
                    g.setColor(new Color(0xEDE7FF));
                    g.drawString(total + " private " + (total == 1 ? "end" : "ends") + " leave here" + (bundle && ts.alleleCount() > 2 ? " (click to fan out)" : ""),
                            (float) x + 54, (float) (yT + drop - 6));
                }
            }
        }
    }

    private void paintBackboneBases(Graphics2D g, int w, List<double[]> gaps) {
        Pangenome p = pg();
        long a = (long) Math.max(0, Math.floor(x0)), b = (long) Math.min(p.length(), Math.ceil(x0 + w * bpp) + 1);
        String seq = p.backboneSeq(a, b);
        g.setFont(new Font(Font.MONOSPACED, Font.BOLD, (int) Math.max(9, Math.min(14, 0.75 / bpp))));
        FontMetrics fm = g.getFontMetrics();
        double yT = tubeY();
        int gi = 0;
        for (int i = 0; i < seq.length(); i++) {
            double x = px(a + i + 0.5);
            while (gi < gaps.size() && gaps.get(gi)[1] < x) gi++;
            boolean inGap = gi < gaps.size() && gaps.get(gi)[0] <= x && x <= gaps.get(gi)[1];
            char c = seq.charAt(i);
            String s = String.valueOf(c);
            float bx = (float) (x - fm.charWidth(c) / 2.0), by = (float) (yT + fm.getAscent() / 2.0 - 1);
            if (inGap) {
                g.setColor(new Color(21, 23, 46, 200));
                g.fill(new RoundRectangle2D.Double(bx - 2, by - fm.getAscent() + 1, fm.charWidth(c) + 4, fm.getAscent() + 2, 5, 5));
                g.setColor(Theme.brighter(Theme.base(c), 0.25));
            } else g.setColor(Theme.darker(Theme.base(c), 0.55));
            g.drawString(s, bx, by);
        }
    }

    private void paintAlleleBases(Graphics2D g, String seq, double[] xs, double ly) {
        double avail = xs[1] - xs[0] - 4;
        if (seq.isEmpty()) {
            g.setColor(new Color(0xEDE7FF));
            g.setFont(getFont().deriveFont(Font.BOLD, 10f));
            g.drawString("–", (float) ((xs[0] + xs[1]) / 2 - 3), (float) ly + 4);
            return;
        }
        Font f = new Font(Font.MONOSPACED, Font.BOLD, 11);
        g.setFont(f);
        FontMetrics fm = g.getFontMetrics();
        String s = seq;
        if (fm.stringWidth(s) > avail) {
            int keep = Math.max(1, (int) (avail / fm.charWidth('A')) - 1);
            s = seq.substring(0, Math.min(keep, seq.length())) + "…";
        }
        double x = (xs[0] + xs[1]) / 2 - fm.stringWidth(s) / 2.0;
        g.setColor(new Color(21, 23, 46, 215));
        g.fill(new RoundRectangle2D.Double(x - 3, ly - fm.getAscent() / 2.0 - 2, fm.stringWidth(s) + 6, fm.getAscent() + 4, 8, 8));
        for (int i = 0; i < s.length(); i++) {
            char c = s.charAt(i);
            g.setColor(Theme.brighter(Theme.base(c), 0.25));
            g.drawString(String.valueOf(c), (float) x, (float) (ly + fm.getAscent() / 2.0 - 1));
            x += fm.charWidth(c);
        }
    }

    private void paintTracks(Graphics2D g, int w) {
        Pangenome p = pg();
        double y = tracksTop();
        for (Track t : tracks) {
            double h = 20;
            g.setColor(new Color(0, 0, 0, 40));
            g.fill(new Rectangle2D.Double(0, y, w, h));
            double range = t.max - t.min;
            if (range <= 0) range = 1;
            Path2D.Double area = new Path2D.Double();
            area.moveTo(0, y + h);
            for (int x = 0; x <= w; x += 1) {
                long q = (long) pos(x);
                double v = q < 0 || q >= p.length() ? Double.NaN : t.at(p, q);
                double yy = Double.isNaN(v) ? y + h : y + h - (v - t.min) / range * (h - 2);
                area.lineTo(x, yy);
            }
            area.lineTo(w, y + h);
            area.closePath();
            g.setColor(Theme.alpha(Theme.PALETTE[6], 150));
            g.fill(area);
            y += 26;
        }
    }

    static String fmt(double v) {
        if (v == Math.rint(v)) return Long.toString((long) v);
        return String.format("%.2f", v);
    }

    /** Rows for the selected haplotypes, with a cell wherever one differs from the backbone. */
    private void paintMatrix(Graphics2D g, int w, int h) {
        Pangenome p = pg();
        double top = matrixTop();
        g.setColor(new Color(0x15172E));
        g.fill(new Rectangle2D.Double(0, top, w, h - top));
        g.setColor(new Color(255, 255, 255, 25));
        g.drawLine(0, (int) top, w, (int) top);
        int[] rows = matrixRows();
        if (rows.length == 0) return;
        int visible = (int) ((h - top - 4) / ROW_H);
        matrixScroll = Math.max(0, Math.min(matrixScroll, Math.max(0, rows.length - visible)));
        Site selSite = ed.selectedSite();
        int selIdx = ed.selectedSiteIndex();
        if (selIdx >= 0) {
            double[] xs = selIdx < p.normalSites() ? siteX(selIdx) : new double[]{px(p.siteStart(selIdx)), px(p.siteStart(selIdx)) + 30};
            g.setColor(new Color(255, 243, 168, 30));
            g.fill(new Rectangle2D.Double(xs[0], top, xs[1] - xs[0], h - top));
        }
        int fh = ed.focusIndex();
        for (int r = 0; r < visible && r + matrixScroll < rows.length; r++) {
            int hap = rows[r + matrixScroll];
            double y = top + 3 + r * ROW_H;
            if (hap == fh) {
                g.setColor(new Color(255, 209, 102, 28));
                g.fill(new Rectangle2D.Double(0, y, w, ROW_H));
            }
            g.setColor(new Color(255, 255, 255, 14));
            g.draw(new Line2D.Double(0, y + ROW_H - 1, w, y + ROW_H - 1));
            for (int s : deviations(hap)) {
                Site site = p.site(s);
                int c = site.code(hap);
                double xa, xb;
                if (site.tail()) {
                    xa = px(p.siteStart(s));
                    xb = w + 10;
                } else {
                    double[] xs = siteX(s);
                    xa = Math.max(xs[0] + 4, px(p.siteStart(s)) - 1.5);
                    xb = Math.min(xs[1] - 4, px(p.siteEnd(s)) + 1.5);
                    if (xb - xa < 3) {
                        double cx = (xa + xb) / 2;
                        xa = cx - 1.5;
                        xb = cx + 1.5;
                    }
                }
                if (xb < NAME_W - 20 || xa > w) continue;
                Color col = alleleColor(s, c);
                g.setColor(col);
                g.fill(new RoundRectangle2D.Double(xa, y + 2, xb - xa, ROW_H - 5, 4, 4));
            }
        }
    }

    /** The name gutter of the rows and their scroll position (fixed on screen). */
    private void paintMatrixNames(Graphics2D g, int w, int h) {
        Pangenome p = pg();
        double top = matrixTop();
        int[] rows = matrixRows();
        g.setFont(getFont().deriveFont(10f));
        FontMetrics fm = g.getFontMetrics();
        if (rows.length == 0) {
            g.setColor(Theme.MUTED);
            String m = "Select haplotypes or a clade on the left to compare them here. Each row marks where a haplotype leaves the backbone.";
            g.drawString(m, 10, (int) top + 20);
            return;
        }
        int visible = (int) ((h - top - 4) / ROW_H);
        int fh = ed.focusIndex();
        for (int r = 0; r < visible && r + matrixScroll < rows.length; r++) {
            int hap = rows[r + matrixScroll];
            double y = top + 3 + r * ROW_H;
            String name = p.hap(hap).name();
            g.setColor(new Color(21, 23, 46, 220));
            g.fill(new Rectangle2D.Double(0, y, NAME_W, ROW_H - 1));
            g.setColor(hap == fh ? Theme.FOCUS : new Color(0xD9D3F2));
            String nm = name;
            while (fm.stringWidth(nm) > NAME_W - 34 && nm.length() > 3) nm = nm.substring(0, nm.length() - 2);
            if (!nm.equals(name)) nm += "…";
            g.drawString(nm, 6, (float) (y + ROW_H - 4));
            g.setColor(Theme.MUTED);
            String nd = Integer.toString(deviations(hap).length);
            g.drawString(nd, NAME_W - 6 - fm.stringWidth(nd), (float) (y + ROW_H - 4));
        }
        if (rows.length > visible) {
            double frac = visible / (double) rows.length;
            double bh = Math.max(16, (h - top) * frac), by = top + (h - top - bh) * matrixScroll / Math.max(1.0, rows.length - visible);
            g.setColor(new Color(255, 255, 255, 50));
            g.fill(new RoundRectangle2D.Double(w - 6, by, 4, bh, 4, 4));
            g.setColor(Theme.MUTED);
            String m = (matrixScroll + 1) + "–" + Math.min(rows.length, matrixScroll + visible) + " of " + rows.length;
            g.drawString(m, w - 14 - fm.stringWidth(m), (float) top + 12);
        }
    }

    /** Selected haplotypes, focus first, then in model order. */
    int[] matrixRows() {
        int[] sel = ed.selectedIndexes();
        int fh = ed.focusIndex();
        if (fh < 0) return sel;
        int[] out = new int[sel.length];
        out[0] = fh;
        int n = 1;
        for (int h : sel) if (h != fh && n < out.length) out[n++] = h;
        return Arrays.copyOf(out, n);
    }

    private void paintHover(Graphics2D g, int w) {
        String t = hoverText();
        if (t == null) return;
        g.setFont(getFont().deriveFont(10.5f));
        FontMetrics fm = g.getFontMetrics();
        double x = Math.max(fm.stringWidth(t) / 2.0 + 8, Math.min(mx, w - fm.stringWidth(t) / 2.0 - 8));
        double y = my < matrixTop() ? Math.max(RULER_H + 10, my - 18) : my - 16;
        Theme.pill(g, t, x, y, new Color(0x2B2547), new Color(0xEDE7FF));
    }

    private String hoverText() {
        Pangenome p = pg();
        switch (hover.kind()) {
            case STRAND: case DRIP: case TAIL: {
                if (hover.site() < 0) return null;
                Site site = p.site(hover.site());
                int a = hover.allele();
                String where = p.label(p.siteStart(hover.site()));
                if (a < 0) {
                    int other = 0;
                    for (int i = 0; i < site.alleleCount(); i++) if (i != site.ref()) other += site.allele(i).count();
                    return where + " · " + site.alleleCount() + " alleles · " + other + " differ";
                }
                return where + " · " + alleleToken(hover.site(), a) + " · " + site.allele(a).count() + " haplotypes";
            }
            case TUBE: {
                String gene = Genes.at(genes(), hover.pos());
                String b = p.backboneSeq(hover.pos(), hover.pos() + 1);
                return p.label(hover.pos()) + " " + b + (gene != null ? " · " + gene : "");
            }
            case GENE: return hover.text();
            case READ: return ed.reads() != null && hover.site() < ed.reads().size() ? reads.readText(hover.site()) : null;
            case COVERAGE: return ed.reads() != null ? reads.coverageText(hover.pos()) : null;
            case ROW: return hover.hap() >= 0 ? p.hap(hover.hap()).name() + " · " + deviations(hover.hap()).length + " differences" : null;
            case CELL: return hover.hap() >= 0 && hover.site() >= 0
                    ? p.hap(hover.hap()).name() + " · " + (p.site(hover.site()).code(hover.hap()) >= 0 ? alleleToken(hover.site(), p.site(hover.site()).code(hover.hap())) : "unknown") : null;
            default: return null;
        }
    }

    // ------------------------------------------------------------------ hit testing

    private boolean hitsStrand(StrandGeo sg, double x, double y, double tol) {
        if (sg.shape() == null) return x >= sg.xa() - tol && x <= sg.xb() + tol && Math.abs(y - sg.y()) <= sg.th() / 2 + tol;
        if (x < sg.xa() - 12 || x > sg.xb() + 12) return false;
        Shape s = new BasicStroke((float) (sg.th() + 2 * tol)).createStrokedShape(sg.shape());
        return s.contains(x, y);
    }

    Hit hitTest(double x, double y) {
        Pangenome p = pg();
        if (y >= matrixTop()) {
            int[] rows = matrixRows();
            int r = (int) ((y - matrixTop() - 3) / ROW_H) + matrixScroll;
            if (r < 0 || r >= rows.length) return Hit.NONE;
            int hap = rows[r];
            if (x < NAME_W) return new Hit(HitKind.ROW, -1, -1, hap, -1, null);
            for (int s : deviations(hap)) {
                double[] xs = p.site(s).tail() ? new double[]{px(p.siteStart(s)), getWidth()} : siteX(s);
                if (x >= xs[0] - 2 && x <= xs[1] + 2) return new Hit(HitKind.CELL, s, p.site(s).code(hap), hap, -1, null);
            }
            return new Hit(HitKind.ROW, -1, -1, hap, -1, null);
        }
        if (reads.inCoverage(y)) {
            long q = (long) Math.floor(pos(x));
            return q >= 0 && q < p.length() ? new Hit(HitKind.COVERAGE, -1, -1, -1, q, null) : Hit.NONE;
        }
        if (reads.inPile(y)) {
            int i = reads.readAt(x, y);
            return i >= 0 ? new Hit(HitKind.READ, i, -1, -1, -1, null) : Hit.NONE;
        }
        if (y >= GENE_Y && y <= GENE_Y + GENE_H) {
            long q = (long) pos(x);
            String gname = Genes.at(genes(), q);
            if (gname != null) return new Hit(HitKind.GENE, -1, -1, -1, q, gname + " · " + p.label(q));
        }
        StrandGeo best = null;
        double sx = toScene(x), tol = 3 * bpp / sceneBpp;
        for (int i = geo.size() - 1; i >= 0; i--) {
            StrandGeo sg = geo.get(i);
            if (hitsStrand(sg, sx, y, Math.max(1, tol))) {
                if (best == null || (sg.allele() != p.site(sg.site()).ref() && best.allele() == p.site(best.site()).ref())) best = sg;
                if (best.allele() != p.site(best.site()).ref()) break;
            }
        }
        if (best != null) {
            Site site = p.site(best.site());
            HitKind kind = site.tail() ? HitKind.TAIL : bpp > DRIP_BPP && best.shape() == null && best.allele() < 0 ? HitKind.DRIP : HitKind.STRAND;
            return new Hit(kind, best.site(), best.allele(), -1, -1, null);
        }
        double yT = tubeY();
        if (Math.abs(y - yT) <= TUBE / 2 + 3) {
            long q = (long) Math.floor(pos(x));
            if (q >= 0 && q < p.length()) return new Hit(HitKind.TUBE, p.siteAt(q), -1, -1, q, null);
        }
        return Hit.NONE;
    }

    // ------------------------------------------------------------------ menus

    /** Context menu for a backbone base. */
    void baseMenu(long q, int x, int y) { baseMenu(this, q, x, y); }

    void baseMenu(Component on, long q, int x, int y) {
        Pangenome p = pg();
        JPopupMenu m = new JPopupMenu();
        String b = p.backboneSeq(q, q + 1);
        JMenuItem head = new JMenuItem(p.label(q) + " " + b + (Genes.at(genes(), q) != null ? " · " + Genes.at(genes(), q) : ""));
        head.setEnabled(false);
        m.add(head);
        m.addSeparator();
        int s = p.siteAt(q);
        if (s >= 0) {
            Site site = p.site(s);
            List<Integer> differ = new ArrayList<>();
            for (int h = 0; h < p.hapCount(); h++) if (site.code(h) != site.ref()) differ.add(h);
            JMenuItem sel = new JMenuItem("Select the " + differ.size() + " haplotypes that differ here");
            sel.setEnabled(!differ.isEmpty());
            sel.addActionListener(e -> ed.selectHaps(differ, -1, null));
            m.add(sel);
        }
        JMenuItem zoomIn = new JMenuItem("Zoom in here");
        zoomIn.addActionListener(e -> showRange(q - 25, q + 26));
        m.add(zoomIn);
        m.show(on, x, y);
    }

    void strandMenu(int s, int a, int x, int y) { strandMenu(this, s, a, x, y); }

    void strandMenu(Component on, int s, int a, int x, int y) {
        Pangenome p = pg();
        Site site = p.site(s);
        JPopupMenu m = new JPopupMenu();
        JMenuItem head = new JMenuItem(p.label(p.siteStart(s)) + " · " + (a >= 0 ? alleleToken(s, a) : site.alleleCount() + " alleles"));
        head.setEnabled(false);
        m.add(head);
        m.addSeparator();
        if (a >= 0) {
            int cnt = site.allele(a).count();
            JMenuItem selc = new JMenuItem("Select its " + cnt + " carriers");
            selc.setEnabled(cnt > 0);
            selc.addActionListener(e -> ed.selectHaps(site.carriers(a, p.hapCount()), -1, null));
            m.add(selc);
        }
        JMenuItem zoomIn = new JMenuItem("Zoom to this site");
        zoomIn.addActionListener(e -> showRange(p.siteStart(s) - 20, p.siteEnd(s) + 20));
        m.add(zoomIn);
        m.show(on, x, y);
    }

    private final class Mouse extends MouseAdapter {
        @Override public void mouseMoved(MouseEvent e) {
            mx = e.getX();
            my = e.getY();
            Hit h = hitTest(mx, my);
            if (!h.equals(hover)) {
                hover = h;
                setCursor(Cursor.getPredefinedCursor(h.kind() == HitKind.STRAND || h.kind() == HitKind.CELL || h.kind() == HitKind.ROW
                        || h.kind() == HitKind.READ ? Cursor.HAND_CURSOR : Cursor.DEFAULT_CURSOR));
            }
            repaint(); // only the overlay changes
        }

        @Override public void mouseExited(MouseEvent e) {
            hover = Hit.NONE;
            mx = my = -1;
            repaint();
        }

        @Override public void mousePressed(MouseEvent e) {
            requestFocusInWindow();
            mx = pressX = e.getX();
            my = pressY = e.getY();
            pressX0 = x0;
            dragStarted = false;
            Hit h = hitTest(mx, my);
            if (e.isPopupTrigger()) { popup(e, h); return; }
            panning = SwingUtilities.isLeftMouseButton(e) && my < matrixTop();
        }

        @Override public void mouseDragged(MouseEvent e) {
            mx = e.getX();
            my = e.getY();
            if (Math.hypot(mx - pressX, my - pressY) > 3) dragStarted = true;
            if (panning && dragStarted) {
                x0 = pressX0 - (mx - pressX) * bpp;
                tx0 = Double.NaN;
                clampView();
                viewChanged();
            }
        }

        @Override public void mouseReleased(MouseEvent e) {
            if (e.isPopupTrigger()) { popup(e, hitTest(e.getX(), e.getY())); return; }
            boolean wasPan = panning && dragStarted;
            panning = false;
            if (wasPan || !SwingUtilities.isLeftMouseButton(e)) return;
            click(e, hitTest(e.getX(), e.getY()));
        }

        @Override public void mouseWheelMoved(MouseWheelEvent e) {
            if (reads.inPile(e.getY()) && !e.isControlDown()) {
                reads.scroll += e.getWheelRotation() * 3;
                reads.clampScroll(getHeight());
                hover = Hit.NONE;
                invalidateScene();
                return;
            }
            if (e.getY() >= matrixTop()) {
                matrixScroll += e.getWheelRotation() * 3;
                invalidateScene();
                return;
            }
            if (e.isShiftDown()) {
                x0 += e.getPreciseWheelRotation() * 60 * bpp;
                tx0 = Double.NaN;
                clampView();
                viewChanged();
            } else zoom(Math.pow(1.18, e.getPreciseWheelRotation()), e.getX());
        }
    }

    private void click(MouseEvent e, Hit h) {
        Pangenome p = pg();
        switch (h.kind()) {
            case STRAND: case TAIL: case DRIP:
                if (h.site() >= 0) {
                    ed.selectSite(h.site(), h.allele());
                    if (e.getClickCount() == 2 && bpp > DRIP_BPP) showRange(p.siteStart(h.site()) - 30, p.siteEnd(h.site()) + 30);
                }
                break;
            case TUBE:
                if (e.getClickCount() == 2) centerOn(h.pos());
                else ed.selectSite(h.site(), -1);
                break;
            case GENE:
                for (Genes.Placed pl : genes()) if (h.pos() >= pl.from() && h.pos() < pl.to() && pl.f().kind() != Genes.Kind.TRNA) {
                    showRange(pl.from(), pl.to());
                    break;
                }
                break;
            case ROW:
                if (e.isControlDown() || e.isMetaDown()) ed.toggleHap(h.hap());
                else ed.selectHaps(Arrays.stream(ed.selectedIndexes()).boxed().toList(), h.hap(), ed.selectedClade());
                break;
            case READ:
                if (e.getClickCount() == 2) showRange(ed.reads().start(h.site()) - 10, ed.reads().end(h.site()) + 10);
                else chooseRead(h.site());
                break;
            case CELL:
                ed.selectHaps(Arrays.stream(ed.selectedIndexes()).boxed().toList(), h.hap(), ed.selectedClade());
                ed.selectSite(h.site(), h.allele());
                if (e.getClickCount() == 2) showRange(p.siteStart(h.site()) - 25, p.siteEnd(h.site()) + 25);
                break;
            default:
                if (e.getClickCount() == 2 && e.getY() < matrixTop()) zoom(0.5, e.getX());
        }
    }

    private void popup(MouseEvent e, Hit h) {
        switch (h.kind()) {
            case STRAND: case TAIL: case DRIP:
                if (h.site() >= 0) strandMenu(h.site(), h.allele(), e.getX(), e.getY());
                break;
            case TUBE: baseMenu(h.pos(), e.getX(), e.getY()); break;
            case READ: readMenu(h.site(), e.getX(), e.getY()); break;
            default:
        }
    }

    /** Selects the genomes that read {@code i} fits (the best fit overall in gold) and outlines the read. */
    void chooseRead(int i) {
        ReadSet rs = ed.reads();
        if (rs == null) return;
        chosenRead = i;
        chosenReads = rs;
        BitSet ok = rs.compatible(i);
        int n = ok.cardinality(), H = pg().hapCount();
        if (n == 0) {
            hint("No genome fits this read everywhere: it takes a way no genome takes, or mixes the ways of several");
            repaint();
            return;
        }
        if (n == H) {
            hint("This read fits every genome: it spans no site where they differ");
            repaint();
            return;
        }
        int focus = -1;
        for (ReadSet.Fit f : rs.fits()) if (ok.get(f.hap())) { focus = f.hap(); break; }
        List<Integer> sel = new ArrayList<>(n);
        for (int h = ok.nextSetBit(0); h >= 0; h = ok.nextSetBit(h + 1)) sel.add(h);
        ed.selectHaps(sel, focus, null);
        hint(String.format("This read fits %,d of %,d genomes; they are selected (gold: the one that fits all the reads best)", n, H));
    }

    void readMenu(int i, int x, int y) {
        ReadSet rs = ed.reads();
        if (rs == null) return;
        JPopupMenu m = new JPopupMenu();
        JMenuItem head = new JMenuItem(rs.name(i));
        head.setEnabled(false);
        m.add(head);
        m.addSeparator();
        int n = rs.compatible(i).cardinality();
        JMenuItem sel = new JMenuItem(String.format("Select the %,d genomes it fits", n));
        sel.setEnabled(n > 0 && n < pg().hapCount());
        sel.addActionListener(e -> chooseRead(i));
        m.add(sel);
        JMenuItem zoomIn = new JMenuItem("Zoom to this read");
        zoomIn.addActionListener(e -> showRange(rs.start(i) - 10, rs.end(i) + 10));
        m.add(zoomIn);
        JMenuItem copy = new JMenuItem("Copy its name");
        copy.addActionListener(e -> Toolkit.getDefaultToolkit().getSystemClipboard().setContents(new java.awt.datatransfer.StringSelection(rs.name(i)), null));
        m.add(copy);
        m.show(this, x, y);
    }

    private void installKeys() {
        InputMap im = getInputMap(WHEN_FOCUSED);
        ActionMap am = getActionMap();
        bind(im, am, "F", "fit", this::fitView);
        bind(im, am, "LEFT", "left", () -> { x0 -= getWidth() * bpp * 0.2; clampView(); viewChanged(); });
        bind(im, am, "RIGHT", "right", () -> { x0 += getWidth() * bpp * 0.2; clampView(); viewChanged(); });
        bind(im, am, "EQUALS", "in", () -> zoom(0.7, getWidth() / 2.0));
        bind(im, am, "PLUS", "in2", () -> zoom(0.7, getWidth() / 2.0));
        bind(im, am, "MINUS", "out", () -> zoom(1 / 0.7, getWidth() / 2.0));
        bind(im, am, "ESCAPE", "clear", ed::clearSelection);
        bind(im, am, "N", "next", () -> jumpDeviation(1));
        bind(im, am, "P", "prev", () -> jumpDeviation(-1));
    }

    private static void bind(InputMap im, ActionMap am, String key, String name, Runnable r) {
        im.put(KeyStroke.getKeyStroke(key), name);
        am.put(name, new AbstractAction() {
            @Override public void actionPerformed(ActionEvent e) { r.run(); }
        });
    }

    /** Jumps to the next (or previous) site where the focus haplotype differs from the backbone. */
    void jumpDeviation(int dir) {
        int fh = ed.focusIndex();
        Pangenome p = pg();
        if (fh < 0) { hint("Select a haplotype first: N and P jump between its differences"); return; }
        double center = x0 + getWidth() * bpp / 2;
        int[] dev = deviations(fh);
        int pick = -1;
        if (dir > 0) { for (int s : dev) if (s < p.normalSites() && p.siteStart(s) > center + 1) { pick = s; break; } }
        else for (int i = dev.length - 1; i >= 0; i--) if (dev[i] < p.normalSites() && p.siteEnd(dev[i]) < center - 1) { pick = dev[i]; break; }
        if (pick < 0) { hint("No more differences that way"); return; }
        ed.selectSite(pick, p.site(pick).code(fh));
        double span = Math.min(getWidth() * bpp, 120);
        double mid = (p.siteStart(pick) + p.siteEnd(pick)) / 2.0;
        showRange(mid - span / 2, mid + span / 2);
    }

    // ------------------------------------------------------------------ export

    /** Renders the current view into an image of {@code w} x {@code h} (used by --render). */
    public java.awt.image.BufferedImage render(int w, int h) {
        setSize(w, h);
        tx0 = Double.NaN;
        clampView();
        java.awt.image.BufferedImage img = new java.awt.image.BufferedImage(w, h, java.awt.image.BufferedImage.TYPE_INT_RGB);
        Graphics2D g = img.createGraphics();
        paintView(g);
        g.dispose();
        return img;
    }
}

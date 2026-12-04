package panographics.export;

import java.awt.AlphaComposite;
import java.awt.BasicStroke;
import java.awt.Color;
import java.awt.Composite;
import java.awt.Font;
import java.awt.FontMetrics;
import java.awt.GradientPaint;
import java.awt.Graphics;
import java.awt.Graphics2D;
import java.awt.GraphicsConfiguration;
import java.awt.Image;
import java.awt.LinearGradientPaint;
import java.awt.MultipleGradientPaint;
import java.awt.Paint;
import java.awt.Polygon;
import java.awt.RadialGradientPaint;
import java.awt.Rectangle;
import java.awt.RenderingHints;
import java.awt.Shape;
import java.awt.Stroke;
import java.awt.font.FontRenderContext;
import java.awt.font.GlyphVector;
import java.awt.font.TextLayout;
import java.awt.geom.AffineTransform;
import java.awt.geom.Arc2D;
import java.awt.geom.Area;
import java.awt.geom.Ellipse2D;
import java.awt.geom.Line2D;
import java.awt.geom.NoninvertibleTransformException;
import java.awt.geom.PathIterator;
import java.awt.geom.Point2D;
import java.awt.geom.Rectangle2D;
import java.awt.geom.RoundRectangle2D;
import java.awt.image.BufferedImage;
import java.awt.image.BufferedImageOp;
import java.awt.image.ImageObserver;
import java.awt.image.RenderedImage;
import java.awt.image.renderable.RenderableImage;
import java.text.AttributedCharacterIterator;
import java.util.Map;

import static panographics.export.PdfDocument.num;

/**
 * A {@link Graphics2D} that writes PDF vector operators. Everything is reduced to filled paths in page space: a
 * stroke becomes the outline Java2D itself would fill ({@link Stroke#createStrokedShape}), text becomes glyph
 * outlines (so no fonts need embedding), and gradients become PDF shadings clipped to the shape. Colors with alpha
 * and {@link AlphaComposite} use transparency states. Images are embedded (with a soft mask for transparency).
 *
 * <p>Copies made with {@link #create()} share the page and have their own state, as in Java2D. Not thread-safe.
 */
public final class PdfGraphics2D extends Graphics2D {
    private static final BufferedImage SCRATCH = new BufferedImage(1, 1, BufferedImage.TYPE_INT_ARGB);

    private final PdfDocument doc;
    private AffineTransform transform = new AffineTransform();
    private Area clip;                         // in page space; null = none
    private Paint paint = Color.BLACK;
    private Color color = Color.BLACK, background = Color.WHITE;
    private Stroke stroke = new BasicStroke();
    private Font font = new Font(Font.SANS_SERIF, Font.PLAIN, 12);
    private Composite composite = AlphaComposite.SrcOver;
    private final RenderingHints hints = new RenderingHints(null);

    PdfGraphics2D(PdfDocument doc) {
        this.doc = doc;
    }

    private PdfGraphics2D(PdfGraphics2D o) {
        doc = o.doc;
        transform = new AffineTransform(o.transform);
        clip = o.clip == null ? null : new Area(o.clip);
        paint = o.paint;
        color = o.color;
        background = o.background;
        stroke = o.stroke;
        font = o.font;
        composite = o.composite;
        hints.putAll(o.hints);
    }

    // ------------------------------------------------------------------ drawing core

    private float extraAlpha() {
        return composite instanceof AlphaComposite ac ? ac.getAlpha() : 1f;
    }

    /** Fills {@code s} (user space) with the current paint. */
    @Override
    public void fill(Shape s) {
        Shape dev = transform.createTransformedShape(s);
        Rectangle2D b = dev.getBounds2D();
        if (b.isEmpty() && b.getWidth() == 0 && b.getHeight() == 0) return;
        if (clip != null && !clip.intersects(b)) return;
        StringBuilder c = doc.content;
        c.append("q\n");
        clipOps(c);
        if (paint instanceof Color col) {
            int a = Math.round(col.getAlpha() * extraAlpha());
            if (a <= 0) { c.append("Q\n"); return; }
            if (a < 255) c.append('/').append(doc.alpha(a)).append(" gs\n");
            rgb(c, col).append(" rg\n");
            path(c, dev);
            c.append(dev.getPathIterator(null).getWindingRule() == PathIterator.WIND_EVEN_ODD ? "f*\n" : "f\n");
        } else if (paint instanceof GradientPaint || paint instanceof MultipleGradientPaint) {
            path(c, dev);
            c.append(dev.getPathIterator(null).getWindingRule() == PathIterator.WIND_EVEN_ODD ? "W* n\n" : "W n\n");
            gradient(c);
        } else { // any other paint: its average color, roughly
            Color avg = averageColor(paint);
            int a = Math.round(avg.getAlpha() * extraAlpha());
            if (a < 255) c.append('/').append(doc.alpha(a)).append(" gs\n");
            rgb(c, avg).append(" rg\n");
            path(c, dev);
            c.append("f\n");
        }
        c.append("Q\n");
    }

    @Override
    public void draw(Shape s) {
        Stroke st = stroke;
        if (st instanceof BasicStroke bs && bs.getLineWidth() < 0.05f) {
            st = new BasicStroke(0.05f, bs.getEndCap(), bs.getLineJoin(), bs.getMiterLimit(), bs.getDashArray(), bs.getDashPhase());
        }
        fill(st.createStrokedShape(s));
    }

    private void clipOps(StringBuilder c) {
        if (clip == null) return;
        path(c, clip);
        c.append(clip.getPathIterator(null).getWindingRule() == PathIterator.WIND_EVEN_ODD ? "W* n\n" : "W n\n");
    }

    private static StringBuilder rgb(StringBuilder c, Color col) {
        return c.append(num(col.getRed() / 255.0)).append(' ').append(num(col.getGreen() / 255.0)).append(' ').append(num(col.getBlue() / 255.0));
    }

    private static void path(StringBuilder c, Shape s) {
        PathIterator it = s.getPathIterator(null);
        double[] p = new double[6];
        double lx = 0, ly = 0;
        while (!it.isDone()) {
            switch (it.currentSegment(p)) {
                case PathIterator.SEG_MOVETO -> { pt(c, p[0], p[1]).append(" m\n"); lx = p[0]; ly = p[1]; }
                case PathIterator.SEG_LINETO -> { pt(c, p[0], p[1]).append(" l\n"); lx = p[0]; ly = p[1]; }
                case PathIterator.SEG_QUADTO -> {
                    double c1x = lx + 2.0 / 3 * (p[0] - lx), c1y = ly + 2.0 / 3 * (p[1] - ly);
                    double c2x = p[2] + 2.0 / 3 * (p[0] - p[2]), c2y = p[3] + 2.0 / 3 * (p[1] - p[3]);
                    pt(c, c1x, c1y).append(' ');
                    pt(c, c2x, c2y).append(' ');
                    pt(c, p[2], p[3]).append(" c\n");
                    lx = p[2];
                    ly = p[3];
                }
                case PathIterator.SEG_CUBICTO -> {
                    pt(c, p[0], p[1]).append(' ');
                    pt(c, p[2], p[3]).append(' ');
                    pt(c, p[4], p[5]).append(" c\n");
                    lx = p[4];
                    ly = p[5];
                }
                case PathIterator.SEG_CLOSE -> c.append("h\n");
                default -> { }
            }
            it.next();
        }
    }

    private static StringBuilder pt(StringBuilder c, double x, double y) {
        return c.append(num(x)).append(' ').append(num(y));
    }

    private static StringBuilder matrix(StringBuilder c, AffineTransform t) {
        return c.append(num(t.getScaleX())).append(' ').append(num(t.getShearY())).append(' ').append(num(t.getShearX())).append(' ')
                .append(num(t.getScaleY())).append(' ').append(num(t.getTranslateX())).append(' ').append(num(t.getTranslateY()));
    }

    // ------------------------------------------------------------------ gradients

    /** Paints the current gradient over the current clip (the shape has already been made the clip). */
    private void gradient(StringBuilder c) {
        float[] fr;
        Color[] cols;
        AffineTransform gt = new AffineTransform(transform);
        String type, coords;
        if (paint instanceof GradientPaint gp) {
            fr = new float[]{0f, 1f};
            cols = new Color[]{gp.getColor1(), gp.getColor2()};
            type = "2";
            coords = num(gp.getPoint1().getX()) + " " + num(gp.getPoint1().getY()) + " " + num(gp.getPoint2().getX()) + " " + num(gp.getPoint2().getY());
        } else if (paint instanceof LinearGradientPaint lp) {
            fr = lp.getFractions();
            cols = lp.getColors();
            gt.concatenate(lp.getTransform());
            type = "2";
            coords = num(lp.getStartPoint().getX()) + " " + num(lp.getStartPoint().getY()) + " " + num(lp.getEndPoint().getX()) + " " + num(lp.getEndPoint().getY());
        } else {
            RadialGradientPaint rp = (RadialGradientPaint) paint;
            fr = rp.getFractions();
            cols = rp.getColors();
            gt.concatenate(rp.getTransform());
            type = "3";
            Point2D f = rp.getFocusPoint(), ce = rp.getCenterPoint();
            coords = num(f.getX()) + " " + num(f.getY()) + " 0 " + num(ce.getX()) + " " + num(ce.getY()) + " " + num(rp.getRadius());
        }
        double alpha = 0;
        for (Color col : cols) alpha += col.getAlpha();
        int a = (int) Math.round(alpha / cols.length * extraAlpha());
        if (a <= 0) return;
        if (a < 255) c.append('/').append(doc.alpha(a)).append(" gs\n");
        String sh = doc.shading("<< /ShadingType " + type + " /ColorSpace /DeviceRGB /Coords [" + coords + "] /Function "
                + function(fr, cols) + " 0 R /Extend [true true] >>");
        matrix(c, gt).append(" cm\n/").append(sh).append(" sh\n");
    }

    /** A function from [0, 1] to the gradient's colors: one exponential piece per pair of stops, stitched. */
    private int function(float[] fr, Color[] cols) {
        // stops covering 0..1, constant beyond the first and last stop
        int n = fr.length;
        java.util.List<Float> f = new java.util.ArrayList<>();
        java.util.List<Color> c = new java.util.ArrayList<>();
        if (fr[0] > 0) { f.add(0f); c.add(cols[0]); }
        for (int i = 0; i < n; i++) { f.add(fr[i]); c.add(cols[i]); }
        if (fr[n - 1] < 1) { f.add(1f); c.add(cols[n - 1]); }
        if (f.size() == 1) { f.add(1f); c.add(c.get(0)); }
        int pieces = f.size() - 1;
        if (pieces == 1) return doc.function(piece(c.get(0), c.get(1)));
        StringBuilder fns = new StringBuilder(), bounds = new StringBuilder(), enc = new StringBuilder();
        for (int i = 0; i < pieces; i++) {
            fns.append(doc.function(piece(c.get(i), c.get(i + 1)))).append(" 0 R ");
            if (i > 0) bounds.append(num(f.get(i))).append(' ');
            enc.append("0 1 ");
        }
        return doc.function("<< /FunctionType 3 /Domain [0 1] /Functions [" + fns.toString().trim() + "] /Bounds ["
                + bounds.toString().trim() + "] /Encode [" + enc.toString().trim() + "] >>");
    }

    private static String piece(Color a, Color b) {
        return "<< /FunctionType 2 /Domain [0 1] /C0 [" + rgb(new StringBuilder(), a) + "] /C1 [" + rgb(new StringBuilder(), b) + "] /N 1 >>";
    }

    private static Color averageColor(Paint p) {
        if (p instanceof Color c) return c;
        return Color.GRAY;
    }

    // ------------------------------------------------------------------ text

    @Override
    public FontRenderContext getFontRenderContext() {
        boolean aa = hints.get(RenderingHints.KEY_TEXT_ANTIALIASING) != RenderingHints.VALUE_TEXT_ANTIALIAS_OFF;
        boolean fm = hints.get(RenderingHints.KEY_FRACTIONALMETRICS) == RenderingHints.VALUE_FRACTIONALMETRICS_ON;
        return new FontRenderContext(null, aa, fm);
    }

    @Override
    public FontMetrics getFontMetrics(Font f) {
        Graphics2D g = SCRATCH.createGraphics();
        try {
            g.setRenderingHints(hints);
            return g.getFontMetrics(f);
        } finally {
            g.dispose();
        }
    }

    @Override
    public void drawString(String str, float x, float y) {
        if (str == null || str.isEmpty()) return;
        drawGlyphVector(font.createGlyphVector(getFontRenderContext(), str), x, y);
    }

    @Override public void drawString(String str, int x, int y) { drawString(str, (float) x, (float) y); }

    @Override
    public void drawString(AttributedCharacterIterator it, float x, float y) {
        if (it.getEndIndex() <= it.getBeginIndex()) return;
        TextLayout tl = new TextLayout(it, getFontRenderContext());
        fill(tl.getOutline(AffineTransform.getTranslateInstance(x, y)));
    }

    @Override public void drawString(AttributedCharacterIterator it, int x, int y) { drawString(it, (float) x, (float) y); }

    @Override public void drawGlyphVector(GlyphVector g, float x, float y) { fill(g.getOutline(x, y)); }

    // ------------------------------------------------------------------ images

    private static BufferedImage buffered(Image img) {
        if (img instanceof BufferedImage b) return b;
        int w = img.getWidth(null), h = img.getHeight(null);
        if (w <= 0 || h <= 0) return null;
        BufferedImage b = new BufferedImage(w, h, BufferedImage.TYPE_INT_ARGB);
        Graphics2D g = b.createGraphics();
        g.drawImage(img, 0, 0, null);
        g.dispose();
        return b;
    }

    @Override
    public boolean drawImage(Image img, AffineTransform xform, ImageObserver obs) {
        BufferedImage b = img == null ? null : buffered(img);
        if (b == null) return true;
        AffineTransform t = new AffineTransform(transform);
        if (xform != null) t.concatenate(xform);
        // the image occupies [0, w] x [0, h] in its own space, first row at the top; PDF maps the unit square
        t.concatenate(new AffineTransform(b.getWidth(), 0, 0, -b.getHeight(), 0, b.getHeight()));
        StringBuilder c = doc.content;
        c.append("q\n");
        clipOps(c);
        int a = Math.round(255 * extraAlpha());
        if (a < 255) c.append('/').append(doc.alpha(a)).append(" gs\n");
        matrix(c, t).append(" cm\n/").append(doc.image(b)).append(" Do\nQ\n");
        return true;
    }

    @Override
    public boolean drawImage(Image img, int x, int y, ImageObserver obs) {
        return drawImage(img, AffineTransform.getTranslateInstance(x, y), obs);
    }

    @Override
    public boolean drawImage(Image img, int x, int y, int w, int h, ImageObserver obs) {
        BufferedImage b = img == null ? null : buffered(img);
        if (b == null) return true;
        AffineTransform t = AffineTransform.getTranslateInstance(x, y);
        t.scale(w / (double) b.getWidth(), h / (double) b.getHeight());
        return drawImage(b, t, obs);
    }

    @Override
    public boolean drawImage(Image img, int x, int y, Color bg, ImageObserver obs) {
        BufferedImage b = img == null ? null : buffered(img);
        if (b == null) return true;
        return drawImage(img, x, y, b.getWidth(), b.getHeight(), bg, obs);
    }

    @Override
    public boolean drawImage(Image img, int x, int y, int w, int h, Color bg, ImageObserver obs) {
        if (bg != null) {
            Paint keep = paint;
            setPaint(bg);
            fill(new Rectangle(x, y, w, h));
            setPaint(keep);
        }
        return drawImage(img, x, y, w, h, obs);
    }

    @Override
    public boolean drawImage(Image img, int dx1, int dy1, int dx2, int dy2, int sx1, int sy1, int sx2, int sy2, ImageObserver obs) {
        return drawImage(img, dx1, dy1, dx2, dy2, sx1, sy1, sx2, sy2, null, obs);
    }

    @Override
    public boolean drawImage(Image img, int dx1, int dy1, int dx2, int dy2, int sx1, int sy1, int sx2, int sy2, Color bg, ImageObserver obs) {
        BufferedImage b = img == null ? null : buffered(img);
        if (b == null) return true;
        int x0 = Math.max(0, Math.min(sx1, sx2)), y0 = Math.max(0, Math.min(sy1, sy2));
        int x1 = Math.min(b.getWidth(), Math.max(sx1, sx2)), y1 = Math.min(b.getHeight(), Math.max(sy1, sy2));
        if (x1 <= x0 || y1 <= y0) return true;
        BufferedImage sub = b.getSubimage(x0, y0, x1 - x0, y1 - y0);
        BufferedImage copy = new BufferedImage(sub.getWidth(), sub.getHeight(), b.getColorModel().hasAlpha() ? BufferedImage.TYPE_INT_ARGB : BufferedImage.TYPE_INT_RGB);
        Graphics2D g = copy.createGraphics();
        // mirror when the source or destination corners are swapped
        g.drawImage(sub, sx2 < sx1 ? sub.getWidth() : 0, sy2 < sy1 ? sub.getHeight() : 0,
                sx2 < sx1 ? -sub.getWidth() : sub.getWidth(), sy2 < sy1 ? -sub.getHeight() : sub.getHeight(), null);
        g.dispose();
        int x = Math.min(dx1, dx2), y = Math.min(dy1, dy2), w = Math.abs(dx2 - dx1), h = Math.abs(dy2 - dy1);
        AffineTransform t = new AffineTransform();
        t.translate(dx2 < dx1 ? x + w : x, dy2 < dy1 ? y + h : y);
        t.scale((dx2 < dx1 ? -w : w) / (double) copy.getWidth(), (dy2 < dy1 ? -h : h) / (double) copy.getHeight());
        if (bg != null) {
            Paint keep = paint;
            setPaint(bg);
            fill(new Rectangle(x, y, w, h));
            setPaint(keep);
        }
        return drawImage(copy, t, obs);
    }

    @Override
    public void drawImage(BufferedImage img, BufferedImageOp op, int x, int y) {
        drawImage(op == null ? img : op.filter(img, null), x, y, null);
    }

    @Override
    public void drawRenderedImage(RenderedImage img, AffineTransform xform) {
        if (img instanceof BufferedImage b) {
            drawImage(b, xform, null);
            return;
        }
        java.awt.image.ColorModel cm = img.getColorModel();
        java.awt.image.WritableRaster r = cm.createCompatibleWritableRaster(img.getWidth(), img.getHeight());
        img.copyData(r);
        drawImage(new BufferedImage(cm, r, cm.isAlphaPremultiplied(), null), xform, null);
    }

    @Override
    public void drawRenderableImage(RenderableImage img, AffineTransform xform) {
        drawRenderedImage(img.createDefaultRendering(), xform);
    }

    // ------------------------------------------------------------------ shapes (int conveniences)

    @Override public void drawLine(int x1, int y1, int x2, int y2) { draw(new Line2D.Float(x1, y1, x2, y2)); }

    @Override public void fillRect(int x, int y, int w, int h) { if (w > 0 && h > 0) fill(new Rectangle(x, y, w, h)); }

    @Override
    public void clearRect(int x, int y, int w, int h) {
        Paint keep = paint;
        Composite kc = composite;
        paint = background;
        composite = AlphaComposite.SrcOver;
        fillRect(x, y, w, h);
        paint = keep;
        composite = kc;
    }

    @Override public void drawRoundRect(int x, int y, int w, int h, int aw, int ah) { draw(new RoundRectangle2D.Float(x, y, w, h, aw, ah)); }

    @Override public void fillRoundRect(int x, int y, int w, int h, int aw, int ah) { fill(new RoundRectangle2D.Float(x, y, w, h, aw, ah)); }

    @Override public void drawOval(int x, int y, int w, int h) { draw(new Ellipse2D.Float(x, y, w, h)); }

    @Override public void fillOval(int x, int y, int w, int h) { fill(new Ellipse2D.Float(x, y, w, h)); }

    @Override public void drawArc(int x, int y, int w, int h, int a0, int ext) { draw(new Arc2D.Float(x, y, w, h, a0, ext, Arc2D.OPEN)); }

    @Override public void fillArc(int x, int y, int w, int h, int a0, int ext) { fill(new Arc2D.Float(x, y, w, h, a0, ext, Arc2D.PIE)); }

    @Override
    public void drawPolyline(int[] xs, int[] ys, int n) {
        if (n < 2) return;
        java.awt.geom.Path2D.Float p = new java.awt.geom.Path2D.Float();
        p.moveTo(xs[0], ys[0]);
        for (int i = 1; i < n; i++) p.lineTo(xs[i], ys[i]);
        draw(p);
    }

    @Override public void drawPolygon(int[] xs, int[] ys, int n) { draw(new Polygon(xs, ys, n)); }

    @Override public void fillPolygon(int[] xs, int[] ys, int n) { fill(new Polygon(xs, ys, n)); }

    // ------------------------------------------------------------------ state

    @Override public Graphics create() { return new PdfGraphics2D(this); }

    @Override public void dispose() { }

    @Override public Color getColor() { return color; }

    @Override
    public void setColor(Color c) {
        if (c == null) return;
        color = c;
        paint = c;
    }

    @Override public Paint getPaint() { return paint; }

    @Override
    public void setPaint(Paint p) {
        if (p == null) return;
        paint = p;
        if (p instanceof Color c) color = c;
    }

    @Override public void setPaintMode() { composite = AlphaComposite.SrcOver; }

    @Override public void setXORMode(Color c) { }

    @Override public Font getFont() { return font; }

    @Override public void setFont(Font f) { if (f != null) font = f; }

    @Override public Stroke getStroke() { return stroke; }

    @Override public void setStroke(Stroke s) { if (s != null) stroke = s; }

    @Override public Composite getComposite() { return composite; }

    @Override public void setComposite(Composite c) { if (c != null) composite = c; }

    @Override public Color getBackground() { return background; }

    @Override public void setBackground(Color c) { if (c != null) background = c; }

    @Override public void setRenderingHint(RenderingHints.Key k, Object v) { if (v == null) hints.remove(k); else hints.put(k, v); }

    @Override public Object getRenderingHint(RenderingHints.Key k) { return hints.get(k); }

    @Override
    public void setRenderingHints(Map<?, ?> m) {
        hints.clear();
        hints.putAll(m);
    }

    @Override public void addRenderingHints(Map<?, ?> m) { hints.putAll(m); }

    @Override public RenderingHints getRenderingHints() { return (RenderingHints) hints.clone(); }

    @Override public GraphicsConfiguration getDeviceConfiguration() {
        Graphics2D g = SCRATCH.createGraphics();
        try {
            return g.getDeviceConfiguration();
        } finally {
            g.dispose();
        }
    }

    @Override public void copyArea(int x, int y, int w, int h, int dx, int dy) { }

    // transform

    @Override public void translate(int x, int y) { transform.translate(x, y); }

    @Override public void translate(double x, double y) { transform.translate(x, y); }

    @Override public void rotate(double t) { transform.rotate(t); }

    @Override public void rotate(double t, double x, double y) { transform.rotate(t, x, y); }

    @Override public void scale(double sx, double sy) { transform.scale(sx, sy); }

    @Override public void shear(double sx, double sy) { transform.shear(sx, sy); }

    @Override public void transform(AffineTransform t) { transform.concatenate(t); }

    @Override public void setTransform(AffineTransform t) { transform = new AffineTransform(t); }

    @Override public AffineTransform getTransform() { return new AffineTransform(transform); }

    // clip (kept in page space, reported in user space)

    @Override
    public void clip(Shape s) {
        if (s == null) { clip = null; return; }
        Area a = new Area(transform.createTransformedShape(s));
        if (clip == null) clip = a;
        else clip.intersect(a);
    }

    @Override public void clipRect(int x, int y, int w, int h) { clip(new Rectangle(x, y, w, h)); }

    @Override public void setClip(int x, int y, int w, int h) { setClip(new Rectangle(x, y, w, h)); }

    @Override public void setClip(Shape s) { clip = s == null ? null : new Area(transform.createTransformedShape(s)); }

    @Override
    public Shape getClip() {
        if (clip == null) return null;
        try {
            return transform.createInverse().createTransformedShape(clip);
        } catch (NoninvertibleTransformException e) {
            return null;
        }
    }

    @Override
    public Rectangle getClipBounds() {
        Shape c = getClip();
        return c == null ? null : c.getBounds();
    }

    @Override
    public boolean hit(Rectangle r, Shape s, boolean onStroke) {
        Shape dev = transform.createTransformedShape(onStroke ? stroke.createStrokedShape(s) : s);
        return dev.intersects(r);
    }
}

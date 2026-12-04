package panographics.export;

import javax.imageio.ImageIO;
import javax.imageio.ImageReader;
import javax.imageio.metadata.IIOMetadata;
import javax.imageio.stream.ImageInputStream;
import java.awt.*;
import java.awt.geom.*;
import java.awt.image.BufferedImage;
import java.io.File;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.concurrent.TimeUnit;
import java.util.function.Consumer;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Self-test of PDF and PNG export. Usage: {@code java panographics.export.ExportSelfTest scratchDir}.
 * The PDF is checked structurally and, when poppler's {@code pdftoppm} is installed, rasterized and compared with
 * Java2D's own rendering of the same painter.
 */
public final class ExportSelfTest {
    private static int failures, passes;

    public static void main(String[] args) throws Exception {
        Path dir = Path.of(args.length > 0 ? args[0] : System.getProperty("java.io.tmpdir"), "export-test");
        Files.createDirectories(dir);
        int W = 480, H = 320;
        Path pdf = dir.resolve("test.pdf");
        PdfExport.write(pdf, W, H, ExportSelfTest::paint);
        byte[] bytes = Files.readAllBytes(pdf);
        String text = new String(bytes, StandardCharsets.ISO_8859_1);
        check(text.startsWith("%PDF-1.4"), "header");
        check(text.endsWith("%%EOF\n"), "trailer");
        Matcher sx = Pattern.compile("startxref\\n(\\d+)").matcher(text);
        check(sx.find(), "startxref present");
        int xref = Integer.parseInt(sx.group(1));
        check(text.startsWith("xref", xref), "startxref points at the xref table");
        Matcher entries = Pattern.compile("(\\d{10}) 00000 n ").matcher(text.substring(xref));
        int obj = 1, bad = 0;
        while (entries.find()) {
            int off = Integer.parseInt(entries.group(1));
            if (!text.startsWith(obj + " 0 obj", off)) bad++;
            obj++;
        }
        check(obj > 6 && bad == 0, "every xref offset points at its object (" + (obj - 1) + " objects, " + bad + " wrong)");
        check(!Files.exists(dir.resolve("test.pdf.part")), "no partial file left");

        String info = run(dir, "pdfinfo", pdf.toString());
        if (info == null) System.out.println("SKIP  pdfinfo not available");
        else {
            check(info.contains("Pages:           1"), "pdfinfo: one page");
            check(info.contains("Page size:       360 x 240 pts"), "pdfinfo: page size 360 x 240 pt (" + line(info, "Page size") + ")");
        }
        String r = run(dir, "pdftoppm", "-r", "96", "-png", "-singlefile", pdf.toString(), dir.resolve("raster").toString());
        if (r == null || !Files.exists(dir.resolve("raster.png"))) System.out.println("SKIP  pdftoppm not available: no pixel comparison");
        else {
            BufferedImage pdfPix = ImageIO.read(dir.resolve("raster.png").toFile());
            BufferedImage ref = PngExport.render(W, H, 96, ExportSelfTest::paint);
            check(pdfPix.getWidth() == W && pdfPix.getHeight() == H, "raster size " + pdfPix.getWidth() + " x " + pdfPix.getHeight());
            double[] d = diff(ref, pdfPix);
            check(d[0] < 6, String.format("PDF looks like Java2D: mean difference %.2f of 255", d[0]));
            check(d[1] < 60, String.format("no region differs much: worst 16x16 block %.1f of 255", d[1]));
        }

        // PNG at 300 DPI: size and recorded resolution
        BufferedImage hi = PngExport.render(W, H, 300, ExportSelfTest::paint);
        check(hi.getWidth() == Math.round(W * 300 / 96.0) && hi.getHeight() == Math.round(H * 300 / 96.0),
                "300 DPI picture is " + hi.getWidth() + " x " + hi.getHeight());
        Path png = dir.resolve("test.png");
        PngExport.write(hi, png, 300);
        check(readDpi(png.toFile()) == 300, "PNG records 300 DPI (read back " + readDpi(png.toFile()) + ")");
        try {
            PngExport.render(20000, 20000, 1200, g -> { });
            check(false, "an absurd size is refused");
        } catch (java.io.IOException e) {
            check(e.getMessage().contains("too large"), "an absurd size is refused: " + e.getMessage());
        }

        System.out.println();
        System.out.println(passes + " passed, " + failures + " failed");
        System.exit(failures == 0 ? 0 : 1);
    }

    /** Exercises curves, fill rules, strokes, clips, text, alpha, the three gradients and images. */
    static void paint(Graphics2D g) {
        g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
        g.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_ON);
        g.setPaint(new LinearGradientPaint(0, 0, 0, 320, new float[]{0f, 0.4f, 1f},
                new Color[]{new Color(0x1E1B3A), new Color(0x3B3570), new Color(0x262447)}));
        g.fillRect(0, 0, 480, 320);
        g.setPaint(new RadialGradientPaint(380, 80, 60, new float[]{0f, 1f}, new Color[]{new Color(0xFFD166), new Color(0x6A4C93)}));
        g.fill(new Ellipse2D.Double(320, 20, 120, 120));
        g.setPaint(new GradientPaint(20, 200, new Color(0x06D6A0), 200, 200, new Color(0xEF476F)));
        g.fill(new RoundRectangle2D.Double(20, 180, 180, 40, 20, 20));
        Path2D.Double star = new Path2D.Double(Path2D.WIND_EVEN_ODD);
        for (int i = 0; i < 5; i++) {
            double a = -Math.PI / 2 + i * 4 * Math.PI / 5;
            if (i == 0) star.moveTo(110 + 60 * Math.cos(a), 90 + 60 * Math.sin(a));
            else star.lineTo(110 + 60 * Math.cos(a), 90 + 60 * Math.sin(a));
        }
        star.closePath();
        g.setColor(new Color(0x118AB2));
        g.fill(star);
        g.setColor(new Color(255, 255, 255, 140));
        g.setStroke(new BasicStroke(6f, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 1, new float[]{14, 10}, 0));
        g.draw(new QuadCurve2D.Double(220, 280, 300, 160, 460, 280));
        Graphics2D c = (Graphics2D) g.create();
        c.clipRect(230, 170, 200, 60);
        c.clip(new Ellipse2D.Double(250, 150, 160, 100));
        c.setColor(new Color(0xEF476F));
        c.fillRect(200, 140, 260, 120);
        c.dispose();
        g.setColor(Color.WHITE);
        g.setFont(new Font(Font.SANS_SERIF, Font.BOLD, 22));
        g.drawString("PanOgraphics 263G 315.1C", 20, 270);
        Graphics2D r = (Graphics2D) g.create();
        r.rotate(-0.3, 250, 120);
        r.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 16));
        r.setColor(new Color(0xFFD166));
        r.drawString("ACGT rotated", 220, 120);
        r.dispose();
        BufferedImage img = new BufferedImage(16, 16, BufferedImage.TYPE_INT_ARGB);
        for (int y = 0; y < 16; y++) for (int x = 0; x < 16; x++) img.setRGB(x, y, ((x + y) % 2 == 0 ? 0xFF000000 : 0x40000000) | (x * 16 << 16) | (y * 16));
        g.drawImage(img, 400, 230, 64, 64, null);
        Graphics2D ri = (Graphics2D) g.create();
        ri.setComposite(AlphaComposite.getInstance(AlphaComposite.SRC_OVER, 0.6f));
        ri.drawImage(img, AffineTransform.getRotateInstance(0.4, 300, 40), null);
        ri.dispose();
    }

    static double[] diff(BufferedImage a, BufferedImage b) {
        int w = Math.min(a.getWidth(), b.getWidth()), h = Math.min(a.getHeight(), b.getHeight());
        double sum = 0, worst = 0;
        int blocks = 0;
        for (int by = 0; by + 16 <= h; by += 16) for (int bx = 0; bx + 16 <= w; bx += 16) {
            double s = 0;
            for (int y = by; y < by + 16; y++) for (int x = bx; x < bx + 16; x++) {
                int p = a.getRGB(x, y), q = b.getRGB(x, y);
                s += (Math.abs((p >> 16 & 255) - (q >> 16 & 255)) + Math.abs((p >> 8 & 255) - (q >> 8 & 255)) + Math.abs((p & 255) - (q & 255))) / 3.0;
            }
            sum += s;
            worst = Math.max(worst, s / 256);
            blocks++;
        }
        return new double[]{sum / (blocks * 256.0), worst};
    }

    static int readDpi(File f) throws Exception {
        try (ImageInputStream in = ImageIO.createImageInputStream(f)) {
            ImageReader r = ImageIO.getImageReaders(in).next();
            r.setInput(in);
            IIOMetadata m = r.getImageMetadata(0);
            org.w3c.dom.Node root = m.getAsTree("javax_imageio_png_1.0");
            for (org.w3c.dom.Node n = root.getFirstChild(); n != null; n = n.getNextSibling()) {
                if (n.getNodeName().equals("pHYs")) {
                    long ppm = Long.parseLong(n.getAttributes().getNamedItem("pixelsPerUnitXAxis").getNodeValue());
                    return (int) Math.round(ppm * 0.0254);
                }
            }
            return -1;
        }
    }

    static String run(Path dir, String... cmd) {
        try {
            Process p = new ProcessBuilder(cmd).directory(dir.toFile()).redirectErrorStream(true).start();
            String out = new String(p.getInputStream().readAllBytes(), StandardCharsets.UTF_8);
            if (!p.waitFor(60, TimeUnit.SECONDS)) { p.destroyForcibly(); return null; }
            return p.exitValue() == 0 ? out : null;
        } catch (Exception e) {
            return null;
        }
    }

    static String line(String text, String key) {
        for (String l : text.split("\n")) if (l.startsWith(key)) return l.trim();
        return "?";
    }

    static void check(boolean ok, String msg) {
        if (ok) passes++;
        else failures++;
        System.out.println((ok ? "PASS  " : "FAIL  ") + msg);
    }
}

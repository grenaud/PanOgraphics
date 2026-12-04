package panographics.export;

import java.awt.image.BufferedImage;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.time.ZonedDateTime;
import java.time.format.DateTimeFormatter;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.IdentityHashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.Deflater;

/**
 * The objects of a one-page PDF: the page's content stream (in screen pixels, y down) and the resources it uses
 * (transparency states, shadings, images). {@link #write} lays them out with an exact cross-reference table.
 */
final class PdfDocument {
    final int width, height;
    /** Page content, as PDF operators. Coordinates are screen pixels with y down (see {@link #write}). */
    final StringBuilder content = new StringBuilder(1 << 16);

    private final List<byte[]> objects = new ArrayList<>(); // body of object i + 1
    private final Map<Integer, String> alphaNames = new HashMap<>();
    private final Map<String, Integer> extGStates = new LinkedHashMap<>(), shadings = new LinkedHashMap<>(), xobjects = new LinkedHashMap<>();
    private final Map<BufferedImage, String> imageNames = new IdentityHashMap<>();

    private static final int CATALOG = 1, PAGES = 2, PAGE = 3, CONTENTS = 4, INFO = 5;

    PdfDocument(int width, int height) {
        this.width = width;
        this.height = height;
        for (int i = 0; i < 5; i++) objects.add(null);
    }

    /** Name of a graphics state with fill and stroke opacity {@code alpha255 / 255}. */
    String alpha(int alpha255) {
        int a = Math.max(0, Math.min(255, alpha255));
        return alphaNames.computeIfAbsent(a, k -> {
            String name = "Ga" + k;
            extGStates.put(name, add("<< /Type /ExtGState /ca " + num(k / 255.0) + " /CA " + num(k / 255.0) + " >>"));
            return name;
        });
    }

    /** Registers a shading dictionary and returns its resource name. */
    String shading(String dict) {
        String name = "Sh" + (shadings.size() + 1);
        shadings.put(name, add(dict));
        return name;
    }

    /** Registers a function object and returns its object number. */
    int function(String dict) { return add(dict); }

    /** Embeds an image (once per image object) and returns its resource name. */
    String image(BufferedImage img) {
        String known = imageNames.get(img);
        if (known != null) return known;
        int w = img.getWidth(), h = img.getHeight();
        byte[] rgb = new byte[w * h * 3];
        byte[] alpha = img.getColorModel().hasAlpha() ? new byte[w * h] : null;
        boolean anyAlpha = false;
        int[] row = new int[w];
        for (int y = 0; y < h; y++) {
            img.getRGB(0, y, w, 1, row, 0, w);
            for (int x = 0; x < w; x++) {
                int p = row[x], i = y * w + x;
                rgb[3 * i] = (byte) (p >> 16);
                rgb[3 * i + 1] = (byte) (p >> 8);
                rgb[3 * i + 2] = (byte) p;
                if (alpha != null) {
                    alpha[i] = (byte) (p >>> 24);
                    if ((p >>> 24) != 255) anyAlpha = true;
                }
            }
        }
        String smask = "";
        if (alpha != null && anyAlpha) {
            int m = addStream("<< /Type /XObject /Subtype /Image /Width " + w + " /Height " + h
                    + " /ColorSpace /DeviceGray /BitsPerComponent 8 /Filter /FlateDecode", deflate(alpha));
            smask = " /SMask " + m + " 0 R";
        }
        int id = addStream("<< /Type /XObject /Subtype /Image /Width " + w + " /Height " + h
                + " /ColorSpace /DeviceRGB /BitsPerComponent 8 /Filter /FlateDecode" + smask, deflate(rgb));
        String name = "Im" + (xobjects.size() + 1);
        xobjects.put(name, id);
        imageNames.put(img, name);
        return name;
    }

    private int add(String body) {
        objects.add(body.getBytes(StandardCharsets.ISO_8859_1));
        return objects.size();
    }

    /** {@code dictStart} is a dictionary without its closing {@code >>}; the length and stream are appended. */
    private int addStream(String dictStart, byte[] data) {
        ByteArrayOutputStream b = new ByteArrayOutputStream(data.length + 100);
        b.writeBytes((dictStart + " /Length " + data.length + " >>\nstream\n").getBytes(StandardCharsets.ISO_8859_1));
        b.writeBytes(data);
        b.writeBytes("\nendstream".getBytes(StandardCharsets.ISO_8859_1));
        objects.add(b.toByteArray());
        return objects.size();
    }

    private static byte[] deflate(byte[] in) {
        Deflater d = new Deflater(Deflater.BEST_COMPRESSION);
        d.setInput(in);
        d.finish();
        ByteArrayOutputStream out = new ByteArrayOutputStream(Math.max(64, in.length / 4));
        byte[] buf = new byte[1 << 16];
        while (!d.finished()) out.write(buf, 0, d.deflate(buf));
        d.end();
        return out.toByteArray();
    }

    private static String names(Map<String, Integer> m) {
        StringBuilder sb = new StringBuilder("<<");
        for (Map.Entry<String, Integer> e : m.entrySet()) sb.append(" /").append(e.getKey()).append(' ').append(e.getValue()).append(" 0 R");
        return sb.append(" >>").toString();
    }

    void write(OutputStream os) throws IOException {
        double pw = width * 0.75, ph = height * 0.75;
        String prefix = "0.75 0 0 -0.75 0 " + num(ph) + " cm\n"; // screen pixels, y down
        byte[] page = deflate((prefix + content).getBytes(StandardCharsets.ISO_8859_1));
        ByteArrayOutputStream cs = new ByteArrayOutputStream(page.length + 64);
        cs.writeBytes(("<< /Length " + page.length + " /Filter /FlateDecode >>\nstream\n").getBytes(StandardCharsets.ISO_8859_1));
        cs.writeBytes(page);
        cs.writeBytes("\nendstream".getBytes(StandardCharsets.ISO_8859_1));
        objects.set(CONTENTS - 1, cs.toByteArray());
        objects.set(CATALOG - 1, ("<< /Type /Catalog /Pages " + PAGES + " 0 R >>").getBytes(StandardCharsets.ISO_8859_1));
        objects.set(PAGES - 1, ("<< /Type /Pages /Kids [" + PAGE + " 0 R] /Count 1 >>").getBytes(StandardCharsets.ISO_8859_1));
        String res = "<< /ProcSet [/PDF /ImageC /ImageB]"
                + (extGStates.isEmpty() ? "" : " /ExtGState " + names(extGStates))
                + (shadings.isEmpty() ? "" : " /Shading " + names(shadings))
                + (xobjects.isEmpty() ? "" : " /XObject " + names(xobjects)) + " >>";
        objects.set(PAGE - 1, ("<< /Type /Page /Parent " + PAGES + " 0 R /MediaBox [0 0 " + num(pw) + " " + num(ph) + "] /Resources "
                + res + " /Contents " + CONTENTS + " 0 R >>").getBytes(StandardCharsets.ISO_8859_1));
        String date = ZonedDateTime.now().format(DateTimeFormatter.ofPattern("yyyyMMddHHmmssxx")).replaceFirst("([+-]\\d\\d)(\\d\\d)$", "$1'$2'");
        objects.set(INFO - 1, ("<< /Producer (PanOgraphics) /Creator (PanOgraphics) /CreationDate (D:" + date + ") >>")
                .getBytes(StandardCharsets.ISO_8859_1));

        CountingStream out = new CountingStream(os);
        out.write("%PDF-1.4\n%âãÏÓ\n".getBytes(StandardCharsets.ISO_8859_1));
        long[] offsets = new long[objects.size()];
        for (int i = 0; i < objects.size(); i++) {
            offsets[i] = out.count;
            out.write(((i + 1) + " 0 obj\n").getBytes(StandardCharsets.ISO_8859_1));
            out.write(objects.get(i));
            out.write("\nendobj\n".getBytes(StandardCharsets.ISO_8859_1));
        }
        long xref = out.count;
        StringBuilder sb = new StringBuilder("xref\n0 " + (objects.size() + 1) + "\n0000000000 65535 f \n");
        for (long o : offsets) sb.append(String.format("%010d 00000 n \n", o));
        sb.append("trailer\n<< /Size ").append(objects.size() + 1).append(" /Root ").append(CATALOG).append(" 0 R /Info ")
                .append(INFO).append(" 0 R >>\nstartxref\n").append(xref).append("\n%%EOF\n");
        out.write(sb.toString().getBytes(StandardCharsets.ISO_8859_1));
        out.flush();
    }

    /** A number as PDF writes it: plain decimal, at most four decimals. */
    static String num(double v) {
        if (!Double.isFinite(v)) return "0";
        long r = Math.round(v * 10000);
        if (r == 0) return "0";
        boolean neg = r < 0;
        r = Math.abs(r);
        long ip = r / 10000, fp = r % 10000;
        StringBuilder sb = new StringBuilder(12);
        if (neg) sb.append('-');
        sb.append(ip);
        if (fp != 0) {
            String f = String.format("%04d", fp);
            int end = f.length();
            while (f.charAt(end - 1) == '0') end--;
            sb.append('.').append(f, 0, end);
        }
        return sb.toString();
    }

    private static final class CountingStream extends OutputStream {
        private final OutputStream out;
        long count;

        CountingStream(OutputStream out) { this.out = out; }

        @Override public void write(int b) throws IOException { out.write(b); count++; }

        @Override public void write(byte[] b, int off, int len) throws IOException { out.write(b, off, len); count += len; }

        @Override public void flush() throws IOException { out.flush(); }
    }
}

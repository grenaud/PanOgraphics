package panographics.export;

import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.io.IOException;
import java.io.OutputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.function.Consumer;

/** One-page vector PDF of a view, written without any library (see {@link PdfGraphics2D}). */
public final class PdfExport {
    private PdfExport() {}

    /**
     * Writes a page of {@code width} x {@code height} screen pixels: the painter draws in screen pixels (origin top
     * left, y down), and the page measures {@code width * 0.75} x {@code height * 0.75} points, so it has the size the
     * view has on a 96 dpi screen. The file appears only when complete.
     */
    public static void write(Path out, int width, int height, Consumer<Graphics2D> painter) throws IOException {
        if (width <= 0 || height <= 0) throw new IOException("the view has no size");
        PdfDocument doc = new PdfDocument(width, height);
        PdfGraphics2D g = new PdfGraphics2D(doc);
        try {
            g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
            g.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_ON);
            painter.accept(g);
        } finally {
            g.dispose();
        }
        Path abs = out.toAbsolutePath();
        Path tmp = abs.resolveSibling(abs.getFileName() + ".part");
        boolean ok = false;
        try {
            try (OutputStream os = Files.newOutputStream(tmp)) {
                doc.write(os);
            }
            Files.move(tmp, abs, StandardCopyOption.REPLACE_EXISTING);
            ok = true;
        } finally {
            if (!ok) Files.deleteIfExists(tmp);
        }
    }
}

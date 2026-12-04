package panographics.export;

import javax.imageio.IIOImage;
import javax.imageio.ImageIO;
import javax.imageio.ImageTypeSpecifier;
import javax.imageio.ImageWriteParam;
import javax.imageio.ImageWriter;
import javax.imageio.metadata.IIOMetadata;
import javax.imageio.metadata.IIOMetadataNode;
import javax.imageio.stream.ImageOutputStream;
import java.awt.Color;
import java.awt.Graphics2D;
import java.awt.RenderingHints;
import java.awt.image.BufferedImage;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardCopyOption;
import java.util.Iterator;
import java.util.function.Consumer;

/** PNG export at a chosen resolution, with the resolution recorded in the file (the pHYs chunk). */
public final class PngExport {
    /** Largest picture we agree to make, in pixels (about 1.6 GB of memory). */
    static final long MAX_PIXELS = 400_000_000L;

    private PngExport() {}

    /**
     * Paints a view of {@code width} x {@code height} screen pixels (96 per inch) at {@code dpi}: the painter draws
     * in screen pixels, and the picture gets {@code dpi / 96} times as many pixels in each direction.
     */
    public static BufferedImage render(int width, int height, int dpi, Consumer<Graphics2D> painter) throws IOException {
        if (width <= 0 || height <= 0) throw new IOException("the view has no size");
        if (dpi <= 0) throw new IOException("the resolution must be positive");
        long w = Math.max(1, Math.round(width * dpi / 96.0)), h = Math.max(1, Math.round(height * dpi / 96.0));
        // the picture (4 bytes a pixel) plus room for encoding it must fit in the memory Java may use
        long limit = Math.min(MAX_PIXELS, Runtime.getRuntime().maxMemory() / 8);
        if (w * h > limit) {
            throw new IOException(String.format("%,d x %,d pixels is too large a picture; choose a lower DPI (at most about %d here)",
                    w, h, (int) (96 * Math.sqrt(limit / ((double) width * height)))));
        }
        BufferedImage img = new BufferedImage((int) w, (int) h, BufferedImage.TYPE_INT_RGB);
        Graphics2D g = img.createGraphics();
        try {
            g.setColor(Color.WHITE);
            g.fillRect(0, 0, (int) w, (int) h);
            g.scale(w / (double) width, h / (double) height);
            g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
            g.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_ON);
            g.setRenderingHint(RenderingHints.KEY_RENDERING, RenderingHints.VALUE_RENDER_QUALITY);
            g.setRenderingHint(RenderingHints.KEY_STROKE_CONTROL, RenderingHints.VALUE_STROKE_PURE);
            g.setRenderingHint(RenderingHints.KEY_INTERPOLATION, RenderingHints.VALUE_INTERPOLATION_BILINEAR);
            painter.accept(g);
        } finally {
            g.dispose();
        }
        return img;
    }

    /** Writes {@code img} as PNG, recording {@code dpi}; the file appears only when complete. */
    public static void write(BufferedImage img, Path out, int dpi) throws IOException {
        Iterator<ImageWriter> it = ImageIO.getImageWritersByFormatName("png");
        if (!it.hasNext()) throw new IOException("no PNG writer available");
        ImageWriter writer = it.next();
        Path abs = out.toAbsolutePath();
        Path tmp = abs.resolveSibling(abs.getFileName() + ".part");
        boolean ok = false;
        try {
            ImageWriteParam param = writer.getDefaultWriteParam();
            IIOMetadata meta = writer.getDefaultImageMetadata(ImageTypeSpecifier.createFromRenderedImage(img), param);
            String fmt = "javax_imageio_png_1.0";
            IIOMetadataNode root = new IIOMetadataNode(fmt);
            IIOMetadataNode phys = new IIOMetadataNode("pHYs");
            String ppm = Long.toString(Math.round(dpi / 0.0254));
            phys.setAttribute("pixelsPerUnitXAxis", ppm);
            phys.setAttribute("pixelsPerUnitYAxis", ppm);
            phys.setAttribute("unitSpecifier", "meter");
            root.appendChild(phys);
            meta.mergeTree(fmt, root);
            Files.deleteIfExists(tmp);
            try (ImageOutputStream ios = ImageIO.createImageOutputStream(tmp.toFile())) {
                if (ios == null) throw new IOException("cannot write " + tmp);
                writer.setOutput(ios);
                writer.write(null, new IIOImage(img, null, meta), param);
            }
            Files.move(tmp, abs, StandardCopyOption.REPLACE_EXISTING);
            ok = true;
        } finally {
            writer.dispose();
            if (!ok) Files.deleteIfExists(tmp);
        }
    }
}

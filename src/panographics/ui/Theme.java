package panographics.ui;

import java.awt.*;

/** Shared colors and small drawing helpers (the same goo palette as DemeOgraphics). */
final class Theme {
    private Theme() {}

    static final Color[] PALETTE = {
            new Color(0x7ED957), new Color(0xF4A261), new Color(0x9D8CFF), new Color(0x4CC9F0),
            new Color(0xFF6B9A), new Color(0xFFD166), new Color(0x2EC4B6), new Color(0xE76F51),
            new Color(0xB5E48C), new Color(0xC77DFF), new Color(0x58B4AE), new Color(0xF9844A)};
    static final Color INK = new Color(0x1A1726);
    static final Color SKY_TOP = new Color(0x1C2140), SKY_MID = new Color(0x2A2A52), SKY_LOW = new Color(0x3A3566);
    static final Color BACKBONE = new Color(0xD9D3F2);
    static final Color STRAND = new Color(255, 250, 235);
    static final Color HILITE = new Color(0xFFF3A8);
    static final Color FOCUS = new Color(0xFFD166);
    static final Color CLADE = new Color(0x4CC9F0);
    static final Color ERROR = new Color(0xFF4D5E);
    static final Color MUTED = new Color(0x8C86A8);
    static final Color PANEL_TEXT = new Color(0x55506A);
    static final Color PANEL_HEAD = new Color(0x6B6488);
    static final Color OK = new Color(0x2E7D32);
    static final Color BAD = new Color(0xB3261E);

    /** Allele colors: index 0 is the backbone allele. */
    static Color allele(int i) {
        if (i == 0) return BACKBONE;
        return PALETTE[i % PALETTE.length];
    }

    static Color base(char c) {
        switch (Character.toUpperCase(c)) {
            case 'A': return new Color(0x7ED957);
            case 'C': return new Color(0x4CC9F0);
            case 'G': return new Color(0xFFD166);
            case 'T': return new Color(0xFF6B9A);
            default: return new Color(0x9A94B8);
        }
    }

    static Color alpha(Color c, int a) { return new Color(c.getRed(), c.getGreen(), c.getBlue(), Math.max(0, Math.min(255, a))); }

    static Color mix(Color a, Color b, double t) {
        t = Math.max(0, Math.min(1, t));
        return new Color((int) (a.getRed() + (b.getRed() - a.getRed()) * t), (int) (a.getGreen() + (b.getGreen() - a.getGreen()) * t),
                (int) (a.getBlue() + (b.getBlue() - a.getBlue()) * t), (int) (a.getAlpha() + (b.getAlpha() - a.getAlpha()) * t));
    }

    static Color darker(Color c, double f) { return mix(c, Color.BLACK, f); }

    static Color brighter(Color c, double f) { return mix(c, Color.WHITE, f); }

    /** A dark rounded label with white text centered at (cx, cy); returns its bounds. */
    static Rectangle pill(Graphics2D g, String text, double cx, double cy, Color bg, Color fg) {
        FontMetrics fm = g.getFontMetrics();
        int w = fm.stringWidth(text) + 12, h = fm.getHeight() + 2;
        int x = (int) Math.round(cx - w / 2.0), y = (int) Math.round(cy - h / 2.0);
        g.setColor(new Color(0, 0, 0, 60));
        g.fillRoundRect(x + 1, y + 2, w, h, h, h);
        g.setColor(bg);
        g.fillRoundRect(x, y, w, h, h, h);
        g.setColor(new Color(255, 255, 255, 50));
        g.drawRoundRect(x, y, w - 1, h - 1, h, h);
        g.setColor(fg);
        g.drawString(text, x + 6, y + fm.getAscent() + 1);
        return new Rectangle(x, y, w, h);
    }

    static void hints(Graphics2D g) {
        g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON);
        g.setRenderingHint(RenderingHints.KEY_STROKE_CONTROL, RenderingHints.VALUE_STROKE_PURE);
        g.setRenderingHint(RenderingHints.KEY_TEXT_ANTIALIASING, RenderingHints.VALUE_TEXT_ANTIALIAS_ON);
    }
}

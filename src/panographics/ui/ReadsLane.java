package panographics.ui;

import panographics.model.Pangenome;
import panographics.model.ReadSet;
import panographics.model.Site;

import java.awt.*;
import java.awt.geom.*;
import java.util.BitSet;

/**
 * The reads lane of the strip view, under the goo: a <b>coverage hill</b> (how many reads cover each base, with
 * colored stripes where many reads show another base than the backbone) and a <b>pileup</b> of the reads themselves,
 * each a capsule pointing the way it was read.
 *
 * <p>On a read, a block in a strand's color marks a known variant: the read takes that strand (that allele) of the
 * goo above. A letter in base colors marks a difference that no genome in the graph has (a sequencing error, damage
 * or a new mutation); a gap is a deletion, a violet tick an insertion, and a faint tail a clipped, unaligned end.
 */
final class ReadsLane {
    static final int HEAD = 15, COV_H = 40, ROW_H = 10;
    static final Color FWD = new Color(0xBDB9CF), REV = new Color(0x8F9DB3), NOVEL = new Color(0xFF5FB4), INS = new Color(0xC77DFF);
    static final Color COVER = new Color(0x2EC4B6), PILE_BG = new Color(0x1E1D3B);

    private final GooTrack t;
    /** First pileup row on screen. */
    int scroll;

    ReadsLane(GooTrack t) { this.t = t; }

    ReadSet rs() { return t.ed.reads(); }

    // ------------------------------------------------------------------ layout

    double top() { return t.readsTop(); }

    double covTop() { return top() + HEAD; }

    double pileTop() { return covTop() + COV_H + 4; }

    /** Height of the whole lane (0 without reads) in a view {@code h} high. */
    int height(int h) {
        if (rs() == null) return 0;
        return HEAD + COV_H + 4 + visibleRows(h) * ROW_H + 6;
    }

    int visibleRows(int h) {
        ReadSet rs = rs();
        if (rs == null) return 0;
        double reserve = t.ed.selected().isEmpty() ? 46 : 6 * GooTrack.ROW_H + 30;
        double avail = h - top() - HEAD - COV_H - 10 - reserve;
        return (int) Math.max(3, Math.min(rs.rows(), Math.floor(avail / ROW_H)));
    }

    void clampScroll(int h) {
        ReadSet rs = rs();
        int max = rs == null ? 0 : Math.max(0, rs.rows() - visibleRows(h));
        scroll = Math.max(0, Math.min(scroll, max));
    }

    // ------------------------------------------------------------------ painting (scene)

    void paint(Graphics2D g, int w, int h) {
        ReadSet rs = rs();
        if (rs == null) return;
        clampScroll(h);
        Pangenome p = t.ed.pg();
        double top = top();
        g.setColor(new Color(0, 0, 0, 45));
        g.fill(new Rectangle2D.Double(0, top, w, height(h)));
        paintCoverage(g, w, rs, p);
        double pt = pileTop();
        int rowsVis = visibleRows(h);
        g.setColor(PILE_BG);
        g.fill(new Rectangle2D.Double(0, pt - 2, w, rowsVis * ROW_H + 4));
        Shape clip = g.getClip();
        g.clip(new Rectangle2D.Double(0, pt - 2, w, rowsVis * ROW_H + 4));
        long L = p.length();
        double from = t.pos(0), to = t.pos(w);
        for (int i = rs.firstFrom((long) Math.floor(from)); i < rs.size() && rs.start(i) < to; i++) paintRead(g, rs, p, i, 0, rowsVis);
        if (p.hasWrapEdge() && from < rs.maxSpan()) {
            // the parts of reads that run across the origin, drawn again at the start
            for (int i = rs.firstFrom(L); i < rs.size(); i++) if (rs.wraps(i)) paintRead(g, rs, p, i, -L, rowsVis);
        }
        g.setClip(clip);
    }

    private void paintCoverage(Graphics2D g, int w, ReadSet rs, Pangenome p) {
        long L = p.length();
        double yb = covTop() + COV_H, scale = (COV_H - 3) / (double) Math.max(1, rs.maxDepth());
        int xa = (int) Math.max(0, Math.floor(t.px(0))), xb = (int) Math.min(w, Math.ceil(t.px(L)));
        if (xb <= xa) return;
        Path2D.Double area = new Path2D.Double();
        area.moveTo(xa, yb);
        double bpp = t.bpp;
        if (bpp >= 1) {
            for (int x = xa; x <= xb; x++) {
                long p0 = (long) Math.floor(t.pos(x)), p1 = Math.max(p0 + 1, (long) Math.floor(t.pos(x + 1)));
                int d = 0;
                for (long q = Math.max(0, p0); q < Math.min(L, p1); q++) d = Math.max(d, rs.depth((int) q));
                area.lineTo(x, yb - d * scale);
            }
        } else {
            for (long q = Math.max(0, (long) Math.floor(t.pos(xa))); q < Math.min(L, (long) Math.ceil(t.pos(xb)) + 1); q++) {
                double y = yb - rs.depth((int) q) * scale;
                area.lineTo(t.px(q), y);
                area.lineTo(t.px(q + 1), y);
            }
        }
        area.lineTo(xb, yb);
        area.closePath();
        g.setPaint(new GradientPaint(0, (float) (yb - COV_H), Theme.alpha(COVER, 230), 0, (float) yb, Theme.alpha(COVER, 90)));
        g.fill(area);
        g.setColor(Theme.alpha(Theme.brighter(COVER, 0.4), 200));
        g.setStroke(new BasicStroke(1f));
        g.draw(area);
        // stripes where at least a fifth of the reads show another base than the backbone
        long q0 = Math.max(0, (long) Math.floor(t.pos(xa))), q1 = Math.min(L, (long) Math.ceil(t.pos(xb)));
        double colW = Math.max(1.6, 1 / bpp);
        for (long q = q0; q < q1; q++) {
            int d = rs.depth((int) q);
            if (d < 3) continue;
            int sumAlt = 0;
            for (int b = 0; b < 5; b++) sumAlt += rs.alt(b, (int) q);
            if (sumAlt * 5 < d) continue;
            double x = t.px(q) + (1 / bpp - colW) / 2, y = yb;
            for (int b = 0; b < 5; b++) {
                int c = rs.alt(b, (int) q);
                if (c == 0) continue;
                double hh = c * scale;
                g.setColor(b < 4 ? Theme.base("ACGT".charAt(b)) : INS);
                g.fill(new Rectangle2D.Double(x, y - hh, colW, hh));
                y -= hh;
            }
        }
    }

    /** Draws read {@code i} moved by {@code shift} bases (to show the part past the origin at the other end). */
    private void paintRead(Graphics2D g, ReadSet rs, Pangenome p, int i, long shift, int rowsVis) {
        int r = rs.row(i) - scroll;
        if (r < 0 || r >= rowsVis) return;
        double y = pileTop() + r * ROW_H, hh = ROW_H - 2;
        double x1 = t.px(rs.start(i) + shift), x2 = t.px(rs.end(i) + shift);
        if (x2 < -40 || x1 > t.vwidth() + 40) return;
        boolean rev = rs.reverse(i);
        Color body = rev ? REV : FWD;
        if (rs.mapq(i) == 0) body = Theme.alpha(body, 95);
        // loose (clipped) ends
        for (int k = 0; k < rs.diffCount(i); k++) {
            byte c = rs.diffCode(i, k);
            if (c != ReadSet.D_CLIP_LEFT && c != ReadSet.D_CLIP_RIGHT) continue;
            int len = rs.diffLen(i, k);
            double a = c == ReadSet.D_CLIP_LEFT ? t.px(rs.start(i) + shift - len) : x2, b = c == ReadSet.D_CLIP_LEFT ? x1 : t.px(rs.end(i) + shift + len);
            g.setColor(Theme.alpha(body, 45));
            g.fill(new Rectangle2D.Double(a, y + hh * 0.3, b - a, hh * 0.4));
        }
        g.setColor(body);
        g.fill(capsule(x1, x2, y, hh, rev));
        Site site;
        boolean letters = t.bpp < GooTrack.BASE_BPP * 1.4;
        Font small = t.getFont().deriveFont(Font.BOLD, 8.5f);
        // known variants: blocks in the color of the strand they follow
        for (int k = 0; k < rs.callCount(i); k++) {
            int s = rs.callSite(i, k), a = rs.callAllele(i, k);
            site = p.site(s);
            if (a == site.ref()) continue;
            long st = p.siteStart(s) + (rs.callSecondCopy(i, k) ? p.length() : 0) + shift, en = p.siteEnd(s) + (rs.callSecondCopy(i, k) ? p.length() : 0) + shift;
            double a1 = t.px(st), a2 = t.px(en);
            if (a2 - a1 < 2.2) { double c = (a1 + a2) / 2; a1 = c - 1.1; a2 = c + 1.1; }
            Color col = a == ReadSet.NOVEL ? NOVEL : t.alleleColor(s, a);
            g.setColor(Theme.darker(col, 0.45));
            g.fill(new Rectangle2D.Double(a1 - 0.6, y - 0.4, a2 - a1 + 1.2, hh + 0.8));
            g.setColor(col);
            g.fill(new Rectangle2D.Double(a1, y + 0.5, a2 - a1, hh - 1));
            if (letters && a != ReadSet.NOVEL) {
                String seq = site.allele(a).seq;
                if (seq.length() == en - st && seq.length() <= 40) {
                    g.setFont(small);
                    g.setColor(Theme.INK);
                    for (int j = 0; j < seq.length(); j++) centered(g, String.valueOf(seq.charAt(j)), t.px(st + j + 0.5), y + hh - 1);
                }
            }
        }
        // the read's own differences
        for (int k = 0; k < rs.diffCount(i); k++) {
            byte c = rs.diffCode(i, k);
            long pos = rs.diffPos(i, k) + shift;
            switch (c) {
                case ReadSet.D_CLIP_LEFT: case ReadSet.D_CLIP_RIGHT: break;
                case ReadSet.D_DEL: {
                    double a = t.px(pos), b = t.px(pos + rs.diffLen(i, k));
                    g.setColor(PILE_BG);
                    g.fill(new Rectangle2D.Double(a, y - 0.5, Math.max(1, b - a), hh + 1));
                    g.setColor(Theme.alpha(body, 220));
                    g.fill(new Rectangle2D.Double(a, y + hh / 2 - 0.6, Math.max(1, b - a), 1.2));
                    break;
                }
                case ReadSet.D_INS: {
                    double a = t.px(pos);
                    g.setColor(INS);
                    g.fill(new Rectangle2D.Double(a - 1, y - 1, 2, hh + 2));
                    break;
                }
                default: {
                    double a = t.px(pos), wd = Math.max(1.8, 1 / t.bpp);
                    if (wd > 3) a += (1 / t.bpp - wd) / 2;
                    g.setColor(Theme.base((char) c));
                    g.fill(new Rectangle2D.Double(a, y + 0.5, wd, hh - 1));
                    if (letters) {
                        g.setFont(small);
                        g.setColor(Theme.INK);
                        centered(g, String.valueOf((char) c), t.px(pos + 0.5), y + hh - 1);
                    }
                }
            }
        }
    }

    private static void centered(Graphics2D g, String s, double cx, double baseline) {
        FontMetrics fm = g.getFontMetrics();
        g.drawString(s, (float) (cx - fm.stringWidth(s) / 2.0), (float) baseline);
    }

    /** A read body: a capsule with a point at the end the read was read towards. */
    static Shape capsule(double x1, double x2, double y, double h, boolean rev) {
        double w = x2 - x1;
        if (w < 7) return new Rectangle2D.Double(x1, y, Math.max(1, w), h);
        double tip = Math.min(4, w / 4), r = Math.min(h / 2, w / 4);
        Path2D.Double p = new Path2D.Double();
        if (!rev) {
            p.moveTo(x1 + r, y);
            p.lineTo(x2 - tip, y);
            p.lineTo(x2, y + h / 2);
            p.lineTo(x2 - tip, y + h);
            p.lineTo(x1 + r, y + h);
            p.quadTo(x1, y + h, x1, y + h / 2);
            p.quadTo(x1, y, x1 + r, y);
        } else {
            p.moveTo(x2 - r, y);
            p.lineTo(x1 + tip, y);
            p.lineTo(x1, y + h / 2);
            p.lineTo(x1 + tip, y + h);
            p.lineTo(x2 - r, y + h);
            p.quadTo(x2, y + h, x2, y + h / 2);
            p.quadTo(x2, y, x2 - r, y);
        }
        p.closePath();
        return p;
    }

    // ------------------------------------------------------------------ fixed labels and overlays (screen)

    void paintFixed(Graphics2D g, int w, int h) {
        ReadSet rs = rs();
        if (rs == null) return;
        double top = top();
        g.setFont(t.getFont().deriveFont(Font.BOLD, 10f));
        FontMetrics fm = g.getFontMetrics();
        String head = "READS  " + rs.source + String.format(" · %,d placed · coverage up to %,d", rs.size(), rs.maxDepth());
        g.setColor(new Color(21, 23, 46, 200));
        g.fillRect(0, (int) top, fm.stringWidth(head) + 12, HEAD - 1);
        g.setColor(new Color(0xBFF5EF));
        g.drawString(head, 6, (float) top + 11);
        // legend on the right
        g.setFont(t.getFont().deriveFont(9.5f));
        fm = g.getFontMetrics();
        String[] labels = {"read ▸", "known variant (strand color)", "A", "C", "G", "T", "base no genome has", "deletion", "insertion"};
        double x = w - 8;
        double y = top + 11;
        java.util.List<Runnable> draw = new java.util.ArrayList<>();
        double[] widths = new double[labels.length];
        double total = 0;
        for (int i = 0; i < labels.length; i++) {
            widths[i] = fm.stringWidth(labels[i]) + (i >= 2 && i <= 5 ? 6 : 16);
            total += widths[i];
        }
        x -= total;
        g.setColor(new Color(21, 23, 46, 200));
        g.fillRect((int) x - 6, (int) top, (int) total + 14, HEAD - 1);
        for (int i = 0; i < labels.length; i++) {
            Color sw = switch (i) {
                case 0 -> FWD;
                case 1 -> Theme.PALETTE[0];
                case 2, 3, 4, 5 -> Theme.base(labels[i].charAt(0));
                case 6 -> null;
                case 7 -> PILE_BG;
                default -> INS;
            };
            if (i >= 2 && i <= 5) {
                g.setColor(sw);
                g.drawString(labels[i], (float) x, (float) y);
            } else {
                if (sw != null) {
                    g.setColor(sw);
                    if (i == 7) { g.setColor(FWD); g.fillRect((int) x, (int) y - 4, 10, 2); }
                    else if (i == 8) g.fillRect((int) x + 4, (int) y - 8, 2, 9);
                    else g.fillRoundRect((int) x, (int) y - 7, 11, 7, 6, 6);
                }
                g.setColor(new Color(0xB8B2D6));
                g.drawString(labels[i], (float) x + (sw != null ? 14 : 0), (float) y);
            }
            x += widths[i];
        }
        // scroll position of the pileup
        int vis = visibleRows(h);
        if (rs.rows() > vis) {
            String m = String.format("rows %d–%d of %,d · scroll here for more", scroll + 1, Math.min(rs.rows(), scroll + vis), rs.rows());
            double pt = pileTop();
            g.setColor(new Color(21, 23, 46, 210));
            g.fillRect(w - fm.stringWidth(m) - 16, (int) (pt + vis * ROW_H - 13), fm.stringWidth(m) + 12, 13);
            g.setColor(Theme.MUTED);
            g.drawString(m, w - fm.stringWidth(m) - 10, (float) (pt + vis * ROW_H - 3));
            double frac = vis / (double) rs.rows();
            double bh = Math.max(10, vis * ROW_H * frac), by = pt + (vis * ROW_H - bh) * scroll / Math.max(1.0, rs.rows() - vis);
            g.setColor(new Color(255, 255, 255, 60));
            g.fill(new RoundRectangle2D.Double(w - 5, by, 3, bh, 3, 3));
        }
    }

    /** Outlines read {@code i} (hovered or chosen), on screen. */
    void outline(Graphics2D g, int i, Color c, float width) {
        ReadSet rs = rs();
        if (rs == null || i < 0 || i >= rs.size()) return;
        int r = rs.row(i) - scroll;
        int vis = visibleRows(t.getHeight());
        if (r < 0 || r >= vis) return;
        double y = pileTop() + r * ROW_H;
        long L = t.ed.pg().length();
        Graphics2D c2 = (Graphics2D) g.create();
        c2.clip(new Rectangle2D.Double(0, pileTop() - 2, t.getWidth(), vis * ROW_H + 4));
        c2.setColor(c);
        c2.setStroke(new BasicStroke(width));
        for (long shift : new long[]{0, -L}) {
            if (shift != 0 && !rs.wraps(i)) continue;
            c2.draw(capsule(t.px(rs.start(i) + shift), t.px(rs.end(i) + shift), y, ROW_H - 2, rs.reverse(i)));
        }
        c2.dispose();
    }

    // ------------------------------------------------------------------ hit testing

    /** The read under (x, y), or -1. */
    int readAt(double x, double y) {
        ReadSet rs = rs();
        if (rs == null) return -1;
        double pt = pileTop();
        int vis = visibleRows(t.getHeight());
        if (y < pt || y >= pt + vis * ROW_H) return -1;
        int row = (int) ((y - pt) / ROW_H) + scroll;
        double q = t.pos(x);
        long L = t.ed.pg().length();
        for (double qq : new double[]{q, q + L}) {
            for (int i = rs.firstFrom((long) Math.floor(qq)); i < rs.size() && rs.start(i) <= qq; i++)
                if (rs.row(i) == row && rs.end(i) > qq) return i;
        }
        return -1;
    }

    boolean inCoverage(double y) { return rs() != null && y >= covTop() && y < covTop() + COV_H; }

    boolean inPile(double y) {
        return rs() != null && y >= pileTop() - 2 && y < pileTop() + visibleRows(t.getHeight()) * ROW_H + 2;
    }

    // ------------------------------------------------------------------ texts

    String readText(int i) {
        ReadSet rs = rs();
        Pangenome p = t.ed.pg();
        BitSet ok = rs.compatible(i);
        int fit = ok.cardinality();
        String q = rs.mapq(i) >= 0 ? " · MAPQ " + rs.mapq(i) : "";
        return String.format("%s · %d bp · %s strand%s · %.1f%% identity · %s", rs.name(i), rs.readLength(i), rs.reverse(i) ? "−" : "+", q,
                rs.identity(i) * 100, fit == p.hapCount() ? "fits every genome" : String.format("fits %,d of %,d genomes", fit, p.hapCount()));
    }

    String coverageText(long pos) {
        ReadSet rs = rs();
        Pangenome p = t.ed.pg();
        int d = rs.depth((int) pos);
        StringBuilder sb = new StringBuilder(p.label(pos) + String.format(" · %,d reads", d));
        if (d > 0) {
            int other = 0;
            for (int b = 0; b < 5; b++) other += rs.alt(b, (int) pos);
            String bb = p.backboneSeq(pos, pos + 1);
            sb.append(String.format(" · %,d %s (backbone)", Math.max(0, d - other), bb));
            for (int b = 0; b < 4; b++) if (rs.alt(b, (int) pos) > 0) sb.append(String.format(", %,d %c", rs.alt(b, (int) pos), "ACGT".charAt(b)));
            if (rs.alt(4, (int) pos) > 0) sb.append(String.format(", %,d indel", rs.alt(4, (int) pos)));
        }
        return sb.toString();
    }
}

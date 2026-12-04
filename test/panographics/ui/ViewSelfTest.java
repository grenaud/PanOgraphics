package panographics.ui;

import panographics.export.PdfExport;
import panographics.model.Pangenome;
import panographics.model.Session;

import java.awt.Graphics2D;
import java.awt.image.BufferedImage;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;

/**
 * Self-test of the viewer side: graphs made of separate pieces, the selection, and the cached strand view (its hit
 * testing must keep working while the cached scene is slid around). Usage:
 * {@code java -Djava.awt.headless=true panographics.ui.ViewSelfTest projectDir scratchDir}.
 */
public final class ViewSelfTest {
    private static int failures, passes;

    public static void main(String[] args) throws Exception {
        Path project = Path.of(args.length > 0 ? args[0] : ".");
        Path dir = Path.of(args.length > 1 ? args[1] : System.getProperty("java.io.tmpdir"), "view-test");
        Files.createDirectories(dir);
        pieces(dir);
        strandView(project, dir);
        System.out.println();
        System.out.println(passes + " passed, " + failures + " failed");
        System.exit(failures == 0 ? 0 : 1);
    }

    static void pieces(Path base) throws Exception {
        Path dir = base.resolve("pieces");
        Files.createDirectories(dir);
        String nodes = "H\tVN:Z:1.1\nS\t1\tACGT\nS\t2\tG\nS\t3\tT\nS\t4\tCCA\nS\t11\tGGGT\nS\t12\tA\nS\t13\tC\nS\t14\tTTAG\n";
        String paths = "P\tbeetle1\t1+,2+,4+\t*\nP\tbeetle2\t1+,3+,4+\t*\nP\tbird1\t11+,12+,14+\t*\nP\tbird2\t11+,13+,14+\t*\nP\tbird3\t11+,12+,14+\t*\n";
        Path gfa = dir.resolve("two.gfa");
        Files.writeString(gfa, nodes + paths);
        Files.writeString(dir.resolve("two.clade"), "0 Coleoptera 0.1 2  1 4\n1 Aves 0.2 3  11 14\n");
        Loader.Result r = Loader.load(gfa, null, s -> { });
        check(r.pieces() != null && r.pieces().size() == 2, "two separate pieces found");
        check(r.pieces().name(0).equals("Aves") && r.pieces().name(1).equals("Coleoptera"), "named from the .clade file, sorted: "
                + r.pieces().name(0) + ", " + r.pieces().name(1));
        check(r.pg().hapCount() == 3 && r.pg().hapIndex("bird2") >= 0, "the first piece (Aves) is shown: " + r.pg().hapCount() + " genomes");
        check(r.pg().siteCount() == 1, "Aves has one variable site (" + r.pg().siteCount() + ")");
        Loader.Result b = Loader.openPiece(r.pieces(), 1, null, s -> { });
        check(b.pg().hapCount() == 2 && b.pg().hapIndex("beetle1") >= 0, "the other piece opens with its own genomes");
        check(b.pg().sequence(b.pg().hapIndex("beetle2")).equals("ACGTTCCA"), "its genomes are spelled right");
        Loader.Result byPath = Loader.load(gfa, null, "beetle2", s -> { });
        check(byPath.piece() == 1 && byPath.pg().hapIndex("beetle2") >= 0, "--piece accepts the name of a path in the piece");
        Loader.Result byName = Loader.load(gfa, null, "coleoptera", s -> { });
        check(byName.piece() == 1, "--piece accepts a piece name, ignoring case");

        // without names: pieces are named after their first path
        Path dir2 = base.resolve("pieces2");
        Files.createDirectories(dir2);
        Files.writeString(dir2.resolve("two.gfa"), nodes + paths);
        Loader.Result u = Loader.load(dir2.resolve("two.gfa"), null, s -> { });
        check(u.pieces() != null && List.of(u.pieces().name(0), u.pieces().name(1)).containsAll(List.of("beetle1", "bird1")),
                "unnamed pieces are named after their first path");

        // one piece in which a path never meets the backbone but is joined through another path
        Path dir3 = base.resolve("bridge");
        Files.createDirectories(dir3);
        Files.writeString(dir3.resolve("b.gfa"), nodes + "P\ta\t1+,2+,4+\t*\nP\tb\t4+,11+\t*\nP\tc\t11+,12+,14+\t*\n");
        Loader.Result one = Loader.load(dir3.resolve("b.gfa"), null, s -> { });
        check(one.pieces() == null && one.pg().hapCount() == 3, "a bridged graph stays one piece");
    }

    static void strandView(Path project, Path dir) throws Exception {
        Loader.Result r = Loader.load(project.resolve("examples/panmito_sample.gfa.gz"), null, s -> { });
        Pangenome pg = r.pg();
        Session ed = new Session(pg);
        ed.selectHap(3);
        check(ed.focusIndex() == 3 && ed.selected().size() == 1, "select one haplotype");
        ed.toggleHap(5);
        check(ed.selected().size() == 2, "add one with toggle");
        ed.clearSelection();
        check(ed.selected().isEmpty() && ed.focus() == null, "select nothing");

        GooTrack t = new GooTrack(ed);
        int W = 1200, H = 600;
        t.setSize(W, H);
        BufferedImage img = new BufferedImage(W, H, BufferedImage.TYPE_INT_RGB);
        Graphics2D g = img.createGraphics();
        // zoom to a busy site so strands are drawn
        int site = 0;
        for (int s = 0; s < pg.normalSites(); s++) if (pg.site(s).alleleCount() >= 3) { site = s; break; }
        t.setBpp(0.4);
        t.setCenter((pg.siteStart(site) + pg.siteEnd(site)) / 2.0);
        t.paintComponent(g);
        t.paintComponent(g); // after the zoom has settled
        GooTrack.Hit found = null;
        int fx = -1, fy = -1;
        for (int y = 60; y < 300 && found == null; y += 2) for (int x = 0; x < W && found == null; x += 2) {
            GooTrack.Hit h = t.hitTest(x, y);
            if (h.kind() == GooTrack.HitKind.STRAND && h.allele() >= 0 && h.allele() != pg.site(h.site()).ref()) { found = h; fx = x; fy = y; }
        }
        check(found != null, "a non-backbone strand can be hit");
        if (found != null) {
            double x0 = t.x0;
            t.setCenter(t.center() - 100 * t.bpp); // the genome moves 100 px to the right
            t.paintComponent(g);
            GooTrack.Hit h = t.hitTest(fx + 100, fy);
            check(h.site() == found.site() && h.allele() == found.allele(), "after panning, the same strand is under the moved pointer");
            check(Math.abs(t.x0 - (x0 - 100 * t.bpp)) < 1e-6, "the view moved by 100 px");
        }
        // both views export without trouble
        Path pdf = dir.resolve("strip.pdf");
        PdfExport.write(pdf, W, H, t::paintView);
        check(Files.size(pdf) > 10_000, "the strip exports as PDF (" + Files.size(pdf) + " bytes)");
        WheelView wv = new WheelView(ed, t);
        wv.setSize(W, H);
        Path wpdf = dir.resolve("wheel.pdf");
        PdfExport.write(wpdf, W, H, wv::paintView);
        check(Files.size(wpdf) > 10_000, "the wheel exports as PDF (" + Files.size(wpdf) + " bytes)");
        BufferedImage strip = t.render(W, H);
        check(strip.getWidth() == W, "the strip renders to an image");
    }

    static void check(boolean ok, String msg) {
        if (ok) passes++;
        else failures++;
        System.out.println((ok ? "PASS  " : "FAIL  ") + msg);
    }
}

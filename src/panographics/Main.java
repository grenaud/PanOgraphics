package panographics;

import panographics.io.Fasta;
import panographics.io.GfaWriter;
import panographics.model.*;
import panographics.ui.GooTrack;
import panographics.ui.Loader;
import panographics.ui.MainFrame;

import javax.swing.*;
import java.io.File;
import java.io.PrintStream;
import java.io.Writer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;

public final class Main {
    private static final String USAGE = """
            PanOgraphics — a gooey viewer for pangenome graphs

              java -jar PanOgraphics.jar [graph.gbz|graph.gfa[.gz]]       open the viewer
              java -jar PanOgraphics.jar --check GRAPH                     summary and problems
              java -jar PanOgraphics.jar --mutations GRAPH NAME...         mutations of haplotypes (rCRS numbering)
              java -jar PanOgraphics.jar --export-gfa GRAPH OUT.gfa[.gz]   convert (e.g. GBZ to GFA)
              java -jar PanOgraphics.jar --export-fasta GRAPH OUT.fa [NAME...]
              java -jar PanOgraphics.jar --render GRAPH OUT.png|OUT.pdf [WIDTH HEIGHT] [--dpi 300] [--region 16000-16569]
                                         [--hap NAME] [--wheel | --strip]

            Options for every command:
              --backbone NAME   default: rCRS / H2a2a1 if present, else the first path
              --piece NAME      for a graph of separate pieces (e.g. euka: one per taxon), the piece to use
                                (its name, or the name of one of its paths); default: the first
              --reads FILE      aligned reads (GAM, GAF, BAM or SAM) to show; --check then says which genomes fit them
            --render draws a circular graph as the wheel and a linear one as the strip, unless --wheel or --strip is given.
            WIDTH and HEIGHT are screen pixels (default 1400 x 700); a PNG gets DPI/96 times as many (default 96 DPI).
            """;

    public static void main(String[] args) throws Exception {
        List<String> a = new ArrayList<>(Arrays.asList(args));
        String backbone = option(a, "--backbone");
        String piece = option(a, "--piece");
        readsArg = option(a, "--reads");
        if (a.contains("-h") || a.contains("--help")) { System.out.print(USAGE); return; }
        if (!a.isEmpty() && a.get(0).startsWith("--")) {
            try {
                System.exit(cli(a, backbone, piece));
            } catch (java.io.IOException | IllegalArgumentException e) {
                System.err.println("error: " + e.getMessage());
                System.exit(1);
            }
            return;
        }
        System.setProperty("awt.useSystemAAFontSettings", "on");
        SwingUtilities.invokeLater(() -> {
            try {
                UIManager.setLookAndFeel(UIManager.getCrossPlatformLookAndFeelClassName());
            } catch (Exception ignored) {}
            MainFrame f = new MainFrame();
            f.setVisible(true);
            if (!a.isEmpty()) f.load(new File(a.get(0)));
        });
    }

    private static String readsArg;

    private static String option(List<String> a, String name) {
        int i = a.indexOf(name);
        if (i < 0 || i + 1 >= a.size()) return null;
        String v = a.get(i + 1);
        a.remove(i + 1);
        a.remove(i);
        return v;
    }

    private static int cli(List<String> a, String backbone, String piece) throws Exception {
        String cmd = a.get(0);
        PrintStream out = System.out;
        if (a.size() < 2) { System.err.print(USAGE); return 2; }
        Path in = Path.of(a.get(1));
        String region = option(a, "--region"), hap = option(a, "--hap"), dpiArg = option(a, "--dpi");
        boolean wheelArg = a.remove("--wheel"), stripArg = a.remove("--strip");
        Loader.Result r = Loader.load(in, backbone, piece, s -> System.err.println("  " + s));
        Pangenome pg = r.pg();
        ReadSet reads = readsArg == null ? null : Loader.loadReads(pg, Path.of(readsArg), s -> System.err.println("  " + s));
        switch (cmd) {
            case "--check": {
                out.println(pg.source());
                out.printf("backbone %s, %,d bp, %s numbering%n", pg.backboneName(), pg.length(), pg.numbering());
                out.printf("%,d haplotypes, %,d sites, %d tail sites%n", pg.hapCount(), pg.normalSites(), pg.siteCount() - pg.normalSites());
                out.println(pg.hasWrapEdge() ? "circular graph: the paths close from the end back to the start"
                        : "linear graph: no path or link closes it into a circle");
                for (String n : r.notes()) out.println(n);
                if (r.pieces() != null) {
                    out.println("pieces (use --piece NAME):");
                    for (int i = 0; i < r.pieces().size(); i++) out.printf("  %s\t%d genomes%n", r.pieces().name(i), r.pieces().genomes(i));
                }
                if (reads != null) printReads(out, pg, reads, r.pieces());
                List<Problem> ps = Problems.check(pg);
                for (Problem p : ps) out.println((p.error() ? "ERROR   " : "note    ") + p.message());
                long errs = ps.stream().filter(Problem::error).count();
                out.println(errs == 0 ? "OK: valid pangenome" : errs + " problems");
                return errs == 0 ? 0 : 1;
            }
            case "--mutations": {
                int bad = 0;
                for (String n : a.subList(2, a.size())) {
                    int h = pg.hapIndex(n);
                    if (h < 0) { System.err.println("no haplotype called " + n); bad++; continue; }
                    out.println(n + "\t" + Notation.join(Notation.describe(pg, h)));
                }
                return bad == 0 ? 0 : 1;
            }
            case "--export-gfa": {
                if (a.size() < 3) { System.err.print(USAGE); return 2; }
                Path o = Path.of(a.get(2));
                GfaWriter.write(pg, o, pct -> {});
                if (pg.tree() != null) Files.writeString(o.resolveSibling(o.getFileName().toString().replaceFirst("\\.gfa(\\.gz)?$", "") + ".nwk"),
                        pg.tree().toNewick(), StandardCharsets.UTF_8);
                System.err.println("wrote " + o);
                return 0;
            }
            case "--export-fasta": {
                if (a.size() < 3) { System.err.print(USAGE); return 2; }
                try (Writer w = Files.newBufferedWriter(Path.of(a.get(2)), StandardCharsets.UTF_8)) {
                    List<String> names = a.subList(3, a.size());
                    for (int h = 0; h < pg.hapCount(); h++)
                        if (names.isEmpty() || names.contains(pg.hap(h).name())) Fasta.write(w, pg.hap(h).name(), pg.sequence(h));
                }
                return 0;
            }
            case "--render": {
                if (a.size() < 3) { System.err.print(USAGE); return 2; }
                int w = a.size() > 3 ? Integer.parseInt(a.get(3)) : 1400, h = a.size() > 4 ? Integer.parseInt(a.get(4)) : 700;
                Session ed = new Session(pg);
                if (reads != null) ed.setReads(reads, Path.of(readsArg));
                GooTrack t = new GooTrack(ed);
                t.setSize(w, h);
                t.setTracks(r.tracks());
                if (hap != null) {
                    int i = pg.hapIndex(hap);
                    if (i < 0) { System.err.println("no haplotype called " + hap); return 1; }
                    if (pg.tree() != null && pg.tree().tip(hap) != null && pg.tree().tip(hap).parent != null) {
                        List<Integer> sib = new ArrayList<>();
                        for (Tree.Node n : pg.tree().tipsUnder(pg.tree().tip(hap).parent)) { int j = pg.hapIndex(n.name); if (j >= 0) sib.add(j); }
                        ed.selectHaps(sib, i, null);
                    } else ed.selectHap(i);
                }
                if (region != null) {
                    String[] ab = region.split("-");
                    long x = Loader.parseLabel(pg, ab[0]), y = Loader.parseLabel(pg, ab[1]);
                    t.showRange(x, y + 1);
                } else t.fitView();
                boolean wheel = wheelArg || !stripArg && pg.hasWrapEdge();
                String outName = a.get(2);
                boolean pdf = outName.toLowerCase().endsWith(".pdf");
                int dpi = dpiArg != null ? Integer.parseInt(dpiArg) : 96;
                java.util.function.Consumer<java.awt.Graphics2D> painter;
                t.render(w, h); // settles the view
                if (wheel) {
                    if (region != null) {
                        String[] ab = region.split("-");
                        long x = Loader.parseLabel(pg, ab[0]), y = Loader.parseLabel(pg, ab[1]);
                        t.setBpp((y - x + 1.0) / w * 1.6);
                        t.setCenter((x + y) / 2.0);
                    }
                    panographics.ui.WheelView wv = new panographics.ui.WheelView(ed, t);
                    wv.setSize(w, h);
                    painter = wv::paintView;
                } else painter = t::paintView;
                if (pdf) panographics.export.PdfExport.write(Path.of(outName), w, h, painter);
                else panographics.export.PngExport.write(panographics.export.PngExport.render(w, h, dpi, painter), Path.of(outName), dpi);
                System.err.println("wrote " + outName);
                return 0;
            }
            default:
                System.err.print(USAGE);
                return 2;
        }
    }

    private static void printReads(PrintStream out, Pangenome pg, ReadSet rs, Loader.Pieces pieces) {
        out.printf("reads: %s; deepest coverage %,d%n", rs.describe(), rs.maxDepth());
        if (pieces != null && rs.elsewhere > 0) {
            int[] per = pieces.countByPiece(rs.elsewhereNodes());
            for (int i = 0; i < per.length; i++) if (per[i] > 0) out.printf("  %,d reads on piece %s%n", per[i], pieces.name(i));
        }
        List<ReadSet.Fit> fits = rs.fits();
        out.println("genomes that best explain the reads (read-sites agreeing / disagreeing):");
        for (int i = 0; i < Math.min(10, fits.size()); i++) {
            ReadSet.Fit f = fits.get(i);
            out.printf("  %2d. %-24s %,8d / %,d%n", i + 1, pg.hap(f.hap()).name(), f.agree(), f.conflict());
        }
        List<int[]> mixed = rs.mixedSites(5, 0.15);
        if (!mixed.isEmpty()) {
            out.printf("%d sites where the reads disagree among themselves (at least 15%% take another allele):%n", mixed.size());
            for (int[] m : mixed.subList(0, Math.min(10, mixed.size()))) {
                Site s = pg.site(m[0]);
                out.printf("  %s: %d reads, %d / %d%n", pg.label(pg.siteStart(m[0])), rs.siteReads(m[0]), rs.support(m[0], m[1] == s.alleleCount() ? ReadSet.NOVEL : m[1]),
                        rs.support(m[0], m[2] == s.alleleCount() ? ReadSet.NOVEL : m[2]));
            }
        }
    }
}

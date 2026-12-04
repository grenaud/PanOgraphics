package panographics.ui;

import panographics.model.Pangenome;
import panographics.model.ReadSet;
import panographics.model.Session;

import java.awt.Graphics2D;
import java.awt.image.BufferedImage;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.BitSet;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/**
 * Self-test of aligned reads: reading GAF, SAM, GAM and BAM, placing reads on the backbone (both orientations, across
 * the origin of a circular genome, linear alignments to a genome of the graph), allele calls, the reads' own
 * differences, coverage, which genomes fit, and the reads lane of the strip view. Usage:
 * {@code java -Djava.awt.headless=true panographics.ui.ReadsSelfTest projectDir scratchDir}.
 */
public final class ReadsSelfTest {
    private static int failures, passes;

    // backbone "ref": 1 (0-9) 2 (10) 4 (11-20) 6 (21-30); L = 31
    static final String NODES = "H\tVN:Z:1.1\nS\t1\tACGTACGTAC\nS\t2\tG\nS\t3\tT\nS\t4\tCCCCAAAAGG\nS\t5\tA\nS\t6\tTTTTGGGGCC\n";
    static final String PATHS = "P\tref\t1+,2+,4+,6+\t*\nP\talt\t1+,3+,4+,5+,6+\t*\nP\talt2\t1+,3+,4+,6+\t*\n";

    public static void main(String[] args) throws Exception {
        Path project = Path.of(args.length > 0 ? args[0] : ".");
        Path dir = Path.of(args.length > 1 ? args[1] : System.getProperty("java.io.tmpdir"), "reads-test");
        Files.createDirectories(dir);
        small(dir);
        circular(dir);
        real(project, dir);
        System.out.println();
        System.out.println(passes + " passed, " + failures + " failed");
        System.exit(failures == 0 ? 0 : 1);
    }

    static int byName(ReadSet rs, String name) {
        for (int i = 0; i < rs.size(); i++) if (rs.name(i).equals(name)) return i;
        return -1;
    }

    static void small(Path dir) throws Exception {
        Path gfa = dir.resolve("small.gfa");
        Files.writeString(gfa, NODES + PATHS);
        Pangenome pg = Loader.load(gfa, "ref", s -> { }).pg();
        check(pg.length() == 31 && pg.normalSites() == 2, "test graph: 31 bp backbone, 2 sites (" + pg.length() + ", " + pg.normalSites() + ")");
        Path gaf = dir.resolve("small.gaf");
        Files.writeString(gaf, String.join("\n",
                "r1\t16\t0\t16\t+\t>1>3>4\t21\t2\t18\t16\t16\t60\tcs:Z::16",
                // read along the other strand of the graph, with one substitution (ref c, read a, in walk orientation)
                "r2\t15\t0\t15\t+\t<6<5<4\t21\t0\t15\t14\t15\t60\tcs:Z::3*ca:11",
                "r4\t15\t*\t*\t*\t*\t*\t*\t*\t0\t0\t255",
                "r5\t10\t0\t10\t+\t>99\t10\t0\t10\t10\t10\t60\tcs:Z::10",
                "r6\t10\t2\t10\t+\t>4\t10\t0\t8\t8\t8\t0\tcs:Z::3-aa:1+gg:2\ttp:A:P",
                "r7\t10\t0\t10\t+\t>4\t10\t0\t10\t10\t10\t60\tcs:Z::10\ttp:A:S") + "\n");
        ReadSet rs = Loader.loadReads(pg, gaf, s -> { });
        check(rs.size() == 3 && rs.unmapped == 1 && rs.elsewhere == 1, "GAF: 3 placed, 1 unmapped, 1 on a node the graph lacks, 1 secondary skipped ("
                + rs.size() + ", " + rs.unmapped + ", " + rs.elsewhere + ")");
        int r1 = byName(rs, "r1"), r2 = byName(rs, "r2"), r6 = byName(rs, "r6");
        check(r1 >= 0 && rs.start(r1) == 2 && rs.end(r1) == 18, "r1 lies on 2..18 (" + rs.start(r1) + ".." + rs.end(r1) + ")");
        check(rs.callCount(r1) == 1 && rs.callSite(r1, 0) == 0 && pg.site(0).allele(rs.callAllele(r1, 0)).seq.equals("T"),
                "r1 takes the T allele at the first site");
        check(!rs.reverse(r1), "r1 is on the + strand");
        check(r2 >= 0 && rs.start(r2) == 17 && rs.end(r2) == 31, "r2 (read along the reverse strand) is turned round onto 17..31 (" + rs.start(r2) + ".." + rs.end(r2) + ")");
        check(rs.reverse(r2), "r2 is drawn on the − strand");
        check(rs.callCount(r2) == 1 && pg.site(rs.callSite(r2, 0)).allele(rs.callAllele(r2, 0)).seq.equals("A"), "r2 takes the inserted A at the second site");
        check(rs.diffCount(r2) == 1 && rs.diffPos(r2, 0) == 27 && rs.diffCode(r2, 0) == 'T', "r2's substitution lands on 27 as T (complemented)"
                + (rs.diffCount(r2) > 0 ? " (" + rs.diffPos(r2, 0) + " " + (char) rs.diffCode(r2, 0) + ")" : ""));
        check(rs.alt(3, 27) == 1, "the coverage counts r2's T at 27");
        boolean clip = false, del = false, ins = false;
        for (int k = 0; k < rs.diffCount(r6); k++) {
            byte c = rs.diffCode(r6, k);
            if (c == ReadSet.D_CLIP_LEFT && rs.diffLen(r6, k) == 2) clip = true;
            if (c == ReadSet.D_DEL && rs.diffPos(r6, k) == 14 && rs.diffLen(r6, k) == 2) del = true;
            if (c == ReadSet.D_INS && rs.diffPos(r6, k) == 17 && rs.diffLen(r6, k) == 2) ins = true;
        }
        check(clip && del && ins, "r6: clipped start (2), deletion at 14 (2 bp), insertion before 17 (2 bp)");
        check(rs.mapq(r6) == 0, "r6 has mapping quality 0");
        check(rs.depth(10) == 1 && rs.depth(17) == 3 && rs.depth(0) == 0, "coverage: 1 read at 10, 3 at 17, none at 0 ("
                + rs.depth(10) + ", " + rs.depth(17) + ", " + rs.depth(0) + ")");
        check(rs.support(0, pg.site(0).findBySequence("T")) == 1 && rs.siteReads(1) == 1, "allele support per site");
        BitSet ok1 = rs.compatible(r1);
        check(ok1.get(pg.hapIndex("alt")) && ok1.get(pg.hapIndex("alt2")) && !ok1.get(pg.hapIndex("ref")), "r1 fits alt and alt2, not ref");
        BitSet ok2 = rs.compatible(r2);
        check(ok2.cardinality() == 1 && ok2.get(pg.hapIndex("alt")), "r2 fits only alt");

        // a SAM file aligned to one of the genomes (alt2: 1 3 4 6), with a mismatch
        Path sam = dir.resolve("small.sam");
        Files.writeString(sam, "@HD\tVN:1.6\n@SQ\tSN:alt2\tLN:31\n"
                + "s1\t0\talt2\t9\t60\t6M\t*\t0\t0\tACTCAC\t*\n"
                + "s2\t16\talt2\t20\t60\t3M1D4M\t*\t0\t0\tGGTTGGG\t*\n"
                + "s3\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n");
        ReadSet ss = Loader.loadReads(pg, sam, s -> { });
        int s1 = byName(ss, "s1"), s2 = byName(ss, "s2");
        check(ss.size() == 2 && ss.unmapped == 1, "SAM: 2 placed, 1 unmapped");
        check(s1 >= 0 && ss.start(s1) == 8 && ss.end(s1) == 14, "s1 (on alt2 at 9) lies on backbone 8..14 (" + ss.start(s1) + ".." + ss.end(s1) + ")");
        check(ss.callCount(s1) == 1 && pg.site(0).allele(ss.callAllele(s1, 0)).seq.equals("T"), "s1 takes the T allele, as alt2 does");
        check(ss.diffCount(s1) == 1 && ss.diffPos(s1, 0) == 12 && ss.diffCode(s1, 0) == 'A', "s1's mismatch: A at backbone 12");
        check(s2 >= 0 && ss.reverse(s2) && ss.start(s2) == 19, "s2: − strand, starts at 19 (" + ss.start(s2) + ")");
        boolean sdel = false;
        for (int k = 0; k < ss.diffCount(s2); k++) if (ss.diffCode(s2, k) == ReadSet.D_DEL && ss.diffPos(s2, k) == 22) sdel = true;
        check(sdel, "s2's 1-base deletion lands at 22");
        Path sam2 = dir.resolve("other.sam");
        Files.writeString(sam2, "@SQ\tSN:chr1\tLN:1000\nx\t0\tchr1\t5\t60\t4M\t*\t0\t0\tACGT\t*\n");
        try {
            Loader.loadReads(pg, sam2, s -> { });
            check(false, "reads aligned to a genome not in the graph are refused");
        } catch (java.io.IOException e) {
            check(e.getMessage().contains("chr1"), "reads aligned to a genome not in the graph are refused: " + e.getMessage());
        }
        // all three files together: which genome fits best
        ReadSet.Builder b = new ReadSet.Builder(pg, "both");
        panographics.io.ReadFiles.read(gaf, b::nodeLength, b::add, s -> { });
        ReadSet both = b.finish();
        List<ReadSet.Fit> fits = both.fits();
        check(pg.hap(fits.get(0).hap()).name().equals("alt") && fits.get(0).conflict() == 0, "alt fits every read: best");
        check(pg.hap(fits.get(2).hap()).name().equals("ref"), "ref fits worst");
    }

    static void circular(Path dir) throws Exception {
        Path gfa = dir.resolve("circ.gfa");
        Files.writeString(gfa, NODES + PATHS + "L\t6\t+\t1\t+\t0M\n");
        Pangenome pg = Loader.load(gfa, "ref", s -> { }).pg();
        check(pg.hasWrapEdge(), "the test graph with a closing link is circular");
        Path gaf = dir.resolve("circ.gaf");
        Files.writeString(gaf, "w1\t10\t0\t10\t+\t>6>1\t20\t5\t15\t10\t10\t60\tcs:Z::10\n"
                + "w2\t6\t0\t6\t+\t>1\t10\t0\t6\t6\t6\t60\tcs:Z::6\n");
        ReadSet rs = Loader.loadReads(pg, gaf, s -> { });
        int w1 = byName(rs, "w1");
        check(w1 >= 0 && rs.start(w1) == 26 && rs.end(w1) == 36 && rs.wraps(w1), "a read across the origin lies on 26..36 and wraps ("
                + rs.start(w1) + ".." + rs.end(w1) + ")");
        check(rs.depth(30) == 1 && rs.depth(2) == 2 && rs.depth(5) == 1, "its coverage continues at the start (" + rs.depth(2) + " at 2)");
        check(rs.row(w1) != rs.row(byName(rs, "w2")), "it keeps its row free at the start, where its tail is drawn");
        Path sam = dir.resolve("circ.sam");
        Files.writeString(sam, "@SQ\tSN:ref\tLN:31\nc1\t0\tref\t28\t60\t6M\t*\t0\t0\tGGCCAC\t*\n");
        ReadSet ss = Loader.loadReads(pg, sam, s -> { });
        check(ss.size() == 1 && ss.start(0) == 27 && ss.end(0) == 33 && ss.diffCount(0) == 0, "a SAM read across the origin follows the genome round ("
                + (ss.size() > 0 ? ss.start(0) + ".." + ss.end(0) + ", " + ss.diffCount(0) + " diffs" : "none") + ")");
    }

    static void real(Path project, Path dir) throws Exception {
        Path db = project.resolve("circular_tmfiles/graph.giraffe.gbz");
        Path gam = project.resolve("examples/reads/HV4b.gam"), gaf = project.resolve("examples/reads/HV4b.gaf.gz"), bam = project.resolve("examples/reads/HV4b.bam");
        if (!Files.exists(db) || !Files.exists(gam)) {
            System.out.println("SKIP  real reads (circular_tmfiles or examples/reads missing)");
            return;
        }
        Pangenome pg = Loader.load(db, null, s -> { }).pg();
        ReadSet a = Loader.loadReads(pg, gam, s -> { });
        ReadSet b = Loader.loadReads(pg, gaf, s -> { });
        check(a.size() == 2326 && b.size() == 2326, "HV4b: all 2,326 reads placed from GAM and from gzipped GAF");
        Map<String, Integer> idx = new HashMap<>();
        for (int i = 0; i < b.size(); i++) idx.put(b.name(i), i);
        int same = 0, sameCalls = 0;
        for (int i = 0; i < a.size(); i++) {
            Integer j = idx.get(a.name(i));
            if (j == null) continue;
            if (a.start(i) == b.start(j) && a.end(i) == b.end(j) && a.reverse(i) == b.reverse(j)) same++;
            boolean eq = a.callCount(i) == b.callCount(j);
            for (int k = 0; eq && k < a.callCount(i); k++) eq = a.callSite(i, k) == b.callSite(j, k) && a.callAllele(i, k) == b.callAllele(j, k);
            if (eq) sameCalls++;
        }
        check(same == a.size() && sameCalls == a.size(), "GAM and GAF place every read the same way, with the same calls (" + same + ", " + sameCalls + ")");
        check(pg.hap(a.fits().get(0).hap()).name().equals("HV4b"), "the reads fit HV4b best (they were simulated from it)");
        if (Files.exists(bam)) {
            ReadSet c = Loader.loadReads(pg, bam, s -> { });
            check(c.size() == 2326 && pg.hap(c.fits().get(0).hap()).name().equals("HV4b"), "BAM (aligned to HV4b): 2,326 reads, HV4b fits best");
        }
        // the reads lane of the strip view: drawn, and a read can be found under the pointer
        Session ed = new Session(pg);
        ed.setReads(a, gam);
        GooTrack t = new GooTrack(ed);
        int W = 1400, H = 800;
        t.setSize(W, H);
        t.setBpp(0.5);
        t.setCenter(8000);
        BufferedImage img = new BufferedImage(W, H, BufferedImage.TYPE_INT_RGB);
        Graphics2D g = img.createGraphics();
        t.paintComponent(g);
        t.paintComponent(g);
        int found = -1;
        for (int y = (int) t.reads.pileTop(); y < t.reads.pileTop() + 40 && found < 0; y += 3)
            for (int x = 0; x < W && found < 0; x += 5) {
                GooTrack.Hit h = t.hitTest(x, y);
                if (h.kind() == GooTrack.HitKind.READ) found = h.site();
            }
        check(found >= 0 && a.start(found) <= t.pos(W) && a.end(found) >= t.pos(0), "a read in the pileup is found under the pointer");
        GooTrack.Hit cov = t.hitTest(W / 2.0, t.reads.covTop() + 20);
        check(cov.kind() == GooTrack.HitKind.COVERAGE && Math.abs(cov.pos() - t.pos(W / 2.0)) < 2, "the coverage hill answers with its position");
        check(t.matrixTop() > t.reads.pileTop(), "the rows of selected haplotypes move below the reads");
        t.chooseRead(found);
        check(ed.selected().size() == a.compatible(found).cardinality() || a.compatible(found).cardinality() == pg.hapCount(),
                "clicking a read selects the genomes it fits");
        WheelView wv = new WheelView(ed, t);
        wv.setSize(W, H);
        Path pdf = dir.resolve("wheel-reads.pdf");
        panographics.export.PdfExport.write(pdf, W, H, wv::paintView);
        check(Files.size(pdf) > 10_000, "the wheel with its coverage ring exports as PDF");
        g.dispose();
    }

    static void check(boolean ok, String msg) {
        if (ok) passes++;
        else failures++;
        System.out.println((ok ? "PASS  " : "FAIL  ") + msg);
    }
}

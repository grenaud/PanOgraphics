package panographics.io;

import java.io.IOException;
import java.io.OutputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPOutputStream;

import panographics.model.GraphSource;
import panographics.model.Pangenome;
import panographics.model.SiteBuilder;
import panographics.model.Tree;

/**
 * Self-test of the file I/O layer. Usage: {@code java panographics.io.IoSelfTest [projectDir] [scratchDir]}.
 * Prints PASS/FAIL lines and exits non-zero on any failure.
 */
public final class IoSelfTest {
    private static int failures, passes;
    private static Path project, scratch;

    public static void main(String[] args) throws Exception {
        project = Path.of(args.length > 0 ? args[0] : ".").toAbsolutePath();
        scratch = args.length > 1 ? Path.of(args[1]) : Files.createTempDirectory("iotest");
        Files.createDirectories(scratch);

        run("tree: small parse/write", IoSelfTest::treeSmall);
        run("tree: malformed input", IoSelfTest::treeErrors);
        run("tree: edits", IoSelfTest::treeEdits);
        run("tree: deep caterpillar", IoSelfTest::treeDeep);
        run("tree: haps.treefile round trip", IoSelfTest::treeFile);
        run("fasta", IoSelfTest::fasta);
        run("gfa: P lines, reverse steps, plain + gzip", IoSelfTest::gfaP);
        run("gfa: W lines and non-numeric names", IoSelfTest::gfaW);
        run("gfa: errors", IoSelfTest::gfaErrors);
        run("synthetic: indels, tails, partial paths -> GfaWriter -> GfaSource", IoSelfTest::synthetic);
        run("end to end: GBZ -> GFA -> GFA source", IoSelfTest::endToEnd);
        run("circular: wrapped paths, closing links, GFA round trip", IoSelfTest::circular);

        System.out.println();
        System.out.println(passes + " passed, " + failures + " failed");
        System.exit(failures == 0 ? 0 : 1);
    }

    interface Check { void run() throws Exception; }

    private static void run(String name, Check c) {
        long t0 = System.nanoTime();
        try {
            c.run();
            passes++;
            System.out.printf("PASS  %s (%.2f s)%n", name, (System.nanoTime() - t0) / 1e9);
        } catch (Throwable e) {
            failures++;
            System.out.println("FAIL  " + name + ": " + e);
            e.printStackTrace(System.out);
        }
    }

    private static void check(boolean ok, String msg) {
        if (!ok) throw new AssertionError(msg);
    }

    private static void eq(Object want, Object got, String what) {
        if (!java.util.Objects.equals(want, got)) throw new AssertionError(what + ": expected <" + want + "> got <" + got + ">");
    }

    private static List<String> names(List<Tree.Node> nodes) {
        List<String> out = new ArrayList<>();
        for (Tree.Node n : nodes) out.add(n.name);
        return out;
    }

    // ------------------------------------------------------------------ tree

    static void treeSmall() {
        Tree t = Tree.parse(" ( 'a b':1.5, [comment] ( C:2e-3 , 'it''s':0.25 )X:1 , D ) Root ; \n");
        eq(List.of("a b", "C", "it's", "D"), names(t.tips()), "tips");
        eq("Root", t.root().name, "root label");
        eq("X", t.root().children.get(1).name, "internal label");
        eq(0.002, t.tip("C").length, "length C");
        check(Double.isNaN(t.tip("D").length), "D has no length");
        String w = t.toNewick();
        eq("('a b':1.5,(C:0.002,'it''s':0.25)X:1.0,D)Root;\n", w, "newick");
        Tree u = Tree.parse(w);
        eq(w, u.toNewick(), "second round trip");
        eq(List.of("C", "it's"), names(t.tipsUnder(t.root().children.get(1))), "tipsUnder");
        Tree single = Tree.parse("A;");
        eq(List.of("A"), names(single.tips()), "single tip");
        eq("(,);\n", Tree.parse("(,);").toNewick(), "unnamed tips");
        eq("((A:1.0E-20,B:1.0E20));\n", Tree.parse("((A:1e-20,B:1e20))").toNewick(), "extreme lengths, no ';'");
        Tree c = t.copy();
        c.renameTip("C", "C2");
        eq("C", t.tip("C").name, "copy is deep");
        check(c.tip("C2") != null && c.tip("C") == null && t.tip("C2") == null, "copy index");
        check(c.tip("D").parent == c.root(), "copy parent links");
    }

    static void treeErrors() {
        String[] bad = {"", "   ", "(A,B", "(A,B));", "A,B;", "(A,B)C D;", "(A:1:2,B);", "(A:x,B);", "('A,B);",
                "(A[x,B);", "(A,B);C", "(A:,B);", "A(B);", "(A,B]);"};
        for (String s : bad) {
            try {
                Tree.parse(s);
                throw new AssertionError("accepted malformed Newick: " + s);
            } catch (IllegalArgumentException e) {
                check(e.getMessage() != null && (e.getMessage().contains("character") || e.getMessage().contains("empty")),
                        "message for " + s + ": " + e.getMessage());
            }
        }
    }

    static void treeEdits() {
        Tree t = Tree.parse("((A:1,B:2)X:3,(C:4,D:5)Y:6,E:7)R;");
        check(!t.renameTip("A", "B"), "rename to existing");
        check(!t.renameTip("Q", "Z"), "rename unknown");
        check(t.renameTip("A", "A1"), "rename");
        check(t.tip("A") == null && t.tip("A1") != null, "rename index");
        check(t.removeTip("B"), "remove B");
        eq("(A1:4.0,(C:4.0,D:5.0)Y:6.0,E:7.0)R;\n", t.toNewick(), "after removing B (splice X, 3+1)");
        check(!t.removeTip("B"), "remove twice");
        check(t.addSiblingTip("C2", "C"), "add sibling");
        check(!t.addSiblingTip("C2", "D"), "duplicate sibling name");
        check(!t.addSiblingTip("Z", "nope"), "unknown sibling");
        check(!t.addSiblingTip("Z", "Y"), "internal node is not a tip");
        eq("(A1:4.0,((C:0.0,C2:0.0):4.0,D:5.0)Y:6.0,E:7.0)R;\n", t.toNewick(), "after add sibling");
        t.addTipToRoot("F");
        t.addTipToRoot("F");
        eq(List.of("A1", "C", "C2", "D", "E", "F"), names(t.tips()), "tips after addTipToRoot");
        for (String n : List.of("A1", "E", "F")) check(t.removeTip(n), "remove " + n);
        // Root became unary: Y becomes the root, its length combined with the root's NaN gives NaN.
        eq("((C:0.0,C2:0.0):4.0,D:5.0)Y;\n", t.toNewick(), "root splice");
        check(t.removeTip("D"), "remove D");
        eq("(C:0.0,C2:0.0);\n", t.toNewick(), "root splice 2");
        check(t.removeTip("C"), "remove C");
        eq("C2;\n", t.toNewick(), "single tip left");
        check(t.removeTip("C2"), "remove last");
        check(t.root() == null && t.tips().isEmpty(), "empty tree");
        eq(";\n", t.toNewick(), "empty newick");
        t.addTipToRoot("N");
        eq("N;\n", t.toNewick(), "re-grow");
        t.addTipToRoot("M");
        eq("(N,M:0.0);\n", t.toNewick(), "root tip gets a new root");
        // A unary chain left by a parse is cleaned up when its tip goes.
        Tree u = Tree.parse("(((A)),B);");
        check(u.removeTip("A"), "remove in unary chain");
        eq("B;\n", u.toNewick(), "dangling internals removed");
        // Mixed NaN and finite lengths on splice keep the finite one.
        Tree v = Tree.parse("((A:1,B:2),C:3);");
        v.removeTip("B");
        eq("(A:1.0,C:3.0);\n", v.toNewick(), "NaN parent length");
        // Index stays current through all edits.
        for (Tree.Node n : t.tips()) check(t.tip(n.name) == n, "index " + n.name);
        eq(2, t.tipCount(), "tip count");
        // Duplicate tip names: accepted, the leftmost is indexed, the other takes over when it goes.
        Tree d = Tree.parse("((A:1,B:1):1,(A:2,C:1):1);");
        eq(java.util.Set.of("A"), d.duplicateTipNames(), "duplicates");
        eq(1.0, d.tip("A").length, "leftmost duplicate indexed");
        check(d.renameTip("A", "A1"), "rename duplicated");
        eq(2.0, d.tip("A").length, "other duplicate indexed after rename");
        check(d.duplicateTipNames().isEmpty(), "no duplicates left");
        Tree d2 = Tree.parse("((A:1,X:1),(A:2,C:1):1);");
        check(d2.removeTip("A"), "remove duplicated");
        eq(2.0, d2.tip("A").length, "other duplicate indexed after remove");
        eq("(X:1.0,(A:2.0,C:1.0):1.0);\n", d2.toNewick(), "splice with NaN parent length");
        eq(List.of("X", "A", "C"), names(d2.copy().tips()), "copy");
    }

    static void treeDeep() {
        int n = 200_000;
        StringBuilder sb = new StringBuilder();
        for (int i = 0; i < n; i++) sb.append('(');
        sb.append("T0");
        for (int i = 1; i <= n; i++) sb.append(",T").append(i).append(":0.5)");
        sb.append(';');
        Tree t = Tree.parse(sb.toString());
        eq(n + 1, t.tips().size(), "deep tips");
        Tree u = Tree.parse(t.copy().toNewick());
        eq(n + 1, u.tipCount(), "deep round trip");
        check(u.removeTip("T0"), "deep remove");
        eq(n, u.tips().size(), "deep remove count");
    }

    static void treeFile() throws IOException {
        String text = Files.readString(project.resolve("tmfiles/haps.treefile"));
        long t0 = System.nanoTime();
        Tree t = Tree.parse(text);
        long t1 = System.nanoTime();
        String w = t.toNewick();
        long t2 = System.nanoTime();
        Tree u = Tree.parse(w);
        List<Tree.Node> a = t.preorder(), b = u.preorder();
        eq(a.size(), b.size(), "node count");
        for (int i = 0; i < a.size(); i++) {
            Tree.Node x = a.get(i), y = b.get(i);
            eq(x.name, y.name, "name of node " + i);
            check(Double.compare(x.length, y.length) == 0, "length of node " + i + ": " + x.length + " vs " + y.length);
            eq(x.children.size(), y.children.size(), "children of node " + i);
        }
        eq(names(t.tips()), names(u.tips()), "tips in order");
        eq(w, u.toNewick(), "stable text");
        // Compare against the file token by token: same labels in the same order.
        eq(labels(text), labels(w), "labels as in the file");
        check(t.duplicateTipNames().size() <= 1, "duplicates " + t.duplicateTipNames());
        System.out.printf("      %d tips (%d distinct names, duplicated: %s), %d nodes; parse %.0f ms, write %.0f ms%n", t.tips().size(), t.tipCount(),
                t.duplicateTipNames(), a.size(),
                (t1 - t0) / 1e6, (t2 - t1) / 1e6);
    }

    private static List<String> labels(String s) {
        List<String> out = new ArrayList<>();
        for (String tok : s.split("[(),;\\s]+")) if (!tok.isEmpty()) out.add(tok.split(":")[0]);
        return out;
    }

    // ------------------------------------------------------------------ fasta

    static void fasta() throws IOException {
        String text = ">seq1 some description\nacgt\nNNac gt\n\n>seq2\r\nTTTT\r\n>empty\n";
        List<Fasta.Record> r = Fasta.parse(text);
        eq(List.of(new Fasta.Record("seq1", "ACGTNNACGT"), new Fasta.Record("seq2", "TTTT"), new Fasta.Record("empty", "")),
                r, "parse");
        Path p = scratch.resolve("t.fa.gz");
        try (OutputStream os = new GZIPOutputStream(Files.newOutputStream(p))) {
            os.write(text.getBytes(StandardCharsets.UTF_8));
        }
        eq(r, Fasta.read(p), "read gzip");
        Path q = scratch.resolve("t.fa");
        Files.writeString(q, text);
        eq(r, Fasta.read(q), "read plain");
        StringBuilder sb = new StringBuilder();
        String seq = "ACGT".repeat(40);
        Fasta.write(sb, "x", seq);
        String[] lines = sb.toString().split("\n");
        eq(4, lines.length, "wrapped lines");
        eq(70, lines[1].length(), "line width");
        eq(List.of(new Fasta.Record("x", seq)), Fasta.parse(sb.toString()), "write/parse");
        try {
            Fasta.parse("ACGT\n>x\nA\n");
            throw new AssertionError("accepted data before header");
        } catch (IllegalArgumentException expected) {
            // fine
        }
    }

    // ------------------------------------------------------------------ gfa

    static final String GFA_P = String.join("\n",
            "H\tVN:Z:1.0",
            "S\t11\tACG",
            "S\t12\tTT",
            "S\t13\tGCA\tLN:i:3",
            "L\t11\t+\t12\t+\t0M",
            "P\tpath one\t11+,12+,13+\t0M,0M",
            "# a comment",
            "P\trev\t13-,12-,11-\t*",
            "S\t14\tC",
            "P\tov\t11+,14+\t3M",
            "") + "\r\n";

    static void gfaP() throws IOException {
        Path plain = scratch.resolve("p.gfa");
        Files.writeString(plain, GFA_P);
        Path gz = scratch.resolve("p_gz_without_extension.gfa");
        try (OutputStream os = new GZIPOutputStream(Files.newOutputStream(gz))) {
            os.write(GFA_P.getBytes(StandardCharsets.UTF_8));
        }
        for (Path p : List.of(plain, gz)) {
            GfaSource s = new GfaSource(p);
            eq(p == gz, s.isGzip(), "gzip detection");
            eq(3, s.pathCount(), "paths");
            eq("path one", s.pathName(0), "name with space");
            eq(14, s.maxNodeId(), "max id");
            check(s.hasNode(13) && !s.hasNode(10) && !s.hasNode(0) && !s.hasNode(15), "hasNode");
            eq("GCA", new String(s.sequence(13), StandardCharsets.US_ASCII), "sequence");
            eq("13", s.segmentName(13), "numeric segment name");
            eq(Arrays.toString(new int[] {22, 24, 26}), Arrays.toString(s.walk(0)), "walk 0");
            eq(Arrays.toString(new int[] {27, 25, 23}), Arrays.toString(s.walk(1)), "walk 1 reverse");
            eq(Arrays.toString(new int[] {22, 28}), Arrays.toString(s.walk(2)), "walk 2 (after a later S line)");
            check(s.describe().contains("overlaps"), "overlap note: " + s.describe());
            List<String> seen = new ArrayList<>();
            s.forEachWalk((path, h, len) -> seen.add(path + ":" + Arrays.toString(Arrays.copyOf(h, len))));
            eq(List.of("0:[22, 24, 26]", "1:[27, 25, 23]", "2:[22, 28]"), seen, "forEachWalk");
        }
    }

    static void circular() throws IOException {
        int[][] cases = {{2, 4, 6, 2, 4}, {2, 4, 2, 6}, {2, 4, 6}, {2, 4, 6, 2}, {2}, {}, {2, 4, 2, 4, 2, 4}};
        int[] want = {3, 4, 3, 3, 1, 0, 2};
        for (int i = 0; i < cases.length; i++) {
            eq(want[i], panographics.model.CircularSource.unwrappedLength(cases[i], cases[i].length),
                    "unwrapped length of " + Arrays.toString(cases[i]));
        }
        String nodes = "H\tVN:Z:1.1\nS\t1\tACGT\nS\t2\tGG\nS\t3\tTT\nS\t4\tCA\n";
        // As TrailMix stores them: one turn plus the first two nodes again.
        Path wrapped = scratch.resolve("wrapped.gfa");
        Files.writeString(wrapped, nodes + "P\ta\t1+,2+,4+,1+,2+\t*\nP\tb\t1+,3+,4+,1+,3+\t*\n");
        // One turn per path, closed by a link (written as its reverse-complement twin).
        Path linked = scratch.resolve("linked.gfa");
        Files.writeString(linked, nodes + "L\t1\t-\t4\t-\t0M\nP\ta\t1+,2+,4+\t*\nP\tb\t1+,3+,4+\t*\n");
        Path linear = scratch.resolve("linear.gfa");
        Files.writeString(linear, nodes + "L\t1\t+\t2\t+\t0M\nP\ta\t1+,2+,4+\t*\nP\tb\t1+,3+,4+\t*\n");
        for (Path p : List.of(wrapped, linked, linear)) {
            Pangenome pg = SiteBuilder.build(new GfaSource(p), 0, x -> { });
            String f = p.getFileName().toString();
            eq(p != linear, pg.hasWrapEdge(), f + " circular");
            eq("[2, 4, 8]", Arrays.toString(pg.walk(0)), f + " walk a");
            eq("[2, 6, 8]", Arrays.toString(pg.walk(1)), f + " walk b");
            Path out = scratch.resolve("rt_" + f);
            GfaWriter.write(pg, out, null);
            GfaSource back = new GfaSource(out);
            eq(p != linear, back.hasLink(8, 2), f + " closing link written");
            Pangenome pg2 = SiteBuilder.build(back, 0, x -> { });
            eq(p != linear, pg2.hasWrapEdge(), f + " circular after round trip");
            eq("[2, 6, 8]", Arrays.toString(pg2.walk(1)), f + " walk b after round trip");
        }
        GfaSource l = new GfaSource(linked);
        check(l.hasLink(8, 2) && l.hasLink(3, 9) && !l.hasLink(2, 8) && !l.hasLink(2, 4), "hasLink orientation");
    }

    static void gfaW() throws IOException {
        String text = String.join("\n",
                "H\tVN:Z:1.1",
                "S\tchrM_a\tAC",
                "S\tb.2\tGG",
                "S\t007\tT",
                "W\tsampleX\t1\tchrM\t0\t5\t>chrM_a<b.2>007",
                "W\t_gbwt_ref\t0\trCRS\t0\t5\t>chrM_a>b.2",
                "W\tsampleY\t2\tchrM\t100\t105\t<007",
                "P\tp\tb.2+,007-\t*",
                "");
        Path p = scratch.resolve("w.gfa");
        Files.writeString(p, text);
        GfaSource s = new GfaSource(p);
        eq(4, s.pathCount(), "paths");
        eq("sampleX#1#chrM", s.pathName(0), "W name");
        eq("rCRS", s.pathName(1), "generic W name");
        eq("sampleY#2#chrM@100", s.pathName(2), "fragment W name");
        eq(3, s.maxNodeId(), "renumbered");
        eq("b.2", s.segmentName(2), "segment name");
        eq("007", s.segmentName(3), "leading-zero name is not numeric");
        eq(Arrays.toString(new int[] {2, 5, 6}), Arrays.toString(s.walk(0)), "walk 0");
        eq(Arrays.toString(new int[] {2, 4}), Arrays.toString(s.walk(1)), "walk 1");
        eq(Arrays.toString(new int[] {7}), Arrays.toString(s.walk(2)), "walk 2");
        eq(Arrays.toString(new int[] {4, 7}), Arrays.toString(s.walk(3)), "walk 3");
        check(s.describe().contains("renumbered"), s.describe());
    }

    static void gfaErrors() throws IOException {
        String[][] cases = {
                {"S\t1\t*\nP\tx\t1+\t*\n", "no sequence"},
                {"S\t1\tA\nP\tx\t2+\t*\n", "undefined segment"},
                {"S\t1\tA\nP\tx\t1\t*\n", "malformed step"},
                {"S\t1\tA\nS\t1\tC\n", "defined twice"},
                {"S\ta\tA\nW\ts\t1\tc\t0\n", "7 fields"},
        };
        int i = 0;
        for (String[] c : cases) {
            Path p = scratch.resolve("bad" + (i++) + ".gfa");
            Files.writeString(p, c[0]);
            try {
                GfaSource s = new GfaSource(p);
                for (int k = 0; k < s.pathCount(); k++) s.walk(k);
                throw new AssertionError("accepted: " + c[1]);
            } catch (IOException e) {
                check(e.getMessage().contains(c[1]), "message '" + e.getMessage() + "' should mention " + c[1]);
            }
        }
    }

    // ------------------------------------------------------------------ synthetic

    /**
     * A small graph exercising the site structure: SNP bubble, insertion (empty backbone allele), deletion (empty
     * alternative allele), adjacent sites sharing an anchor, paths that start late / end early (virtual anchors and
     * missing data), a path that leaves the backbone and never returns (tail), one that starts off the backbone,
     * a reverse-strand path and one that revisits a node.
     */
    static void synthetic() throws Exception {
        String gfa = String.join("\n",
                "S\t1\tAAAA", "S\t2\tC", "S\t3\tG", "S\t4\tTTTT", "S\t5\tGG", "S\t6\tCCCC", "S\t7\tA",
                "S\t8\tACGT", "S\t9\tT", "S\t10\tGATTACA", "S\t11\tCAT", "S\t12\tTAG", "S\t13\tTTT",
                "P\tbb\t1+,2+,4+,6+,7+,8+,9+\t*",
                "P\tsnp\t1+,3+,4+,6+,7+,8+,9+\t*",
                "P\tins\t1+,2+,4+,5+,6+,7+,8+,9+\t*",
                "P\tdel\t1+,2+,4+,6+,8+,9+\t*",
                "P\tsnp_del\t1+,3+,4+,6+,8+,9+\t*",
                "P\tlate\t4+,6+,7+,8+,9+\t*",
                "P\tearly_end\t1+,2+,4+,6+\t*",
                "P\ttail\t1+,2+,4+,10+,11+\t*",
                "P\ttail2\t1+,3+,4+,6+,12+\t*",
                "P\toff_start\t13+,1+,2+,4+,6+,7+,8+,9+\t*",
                "P\trevisit\t1+,2+,4+,6+,6+,7+,8+,9+\t*",
                "P\tmiddle\t2+,4+,6+\t*",
                "P\tnothing_in_common\t11+,12+\t*",
                "P\treverse\t9-,8-,7-,6-,4-,2-,1-\t*",
                "");
        Path in = scratch.resolve("synthetic.gfa");
        Files.writeString(in, gfa);
        GfaSource src = new GfaSource(in);
        Pangenome pg = SiteBuilder.build(src, SiteBuilder.chooseBackbone(src), m -> { });
        StringBuilder info = new StringBuilder();
        for (int i = 0; i < pg.siteCount(); i++) {
            panographics.model.Site st = pg.site(i);
            info.append(String.format(" [%d,%d%s:%d]", st.a(), st.b(), st.tail() ? " tail" : "", st.alleleCount()));
        }
        System.out.println("      synthetic sites:" + info);
        Path out = scratch.resolve("synthetic_out.gfa");
        GfaWriter.write(pg, out, null);
        long[] fast = GfaWriter.edges(pg), brute = GfaWriter.edgesFromWalks(pg);
        check(Arrays.equals(fast, brute), "edge sets differ: " + diff(fast, brute));
        checkLinks(out, fast);
        GfaSource back = new GfaSource(out);
        eq(pg.hapCount(), back.pathCount(), "paths");
        List<String> mismatched = new ArrayList<>();
        for (int h = 0; h < pg.hapCount(); h++) {
            String name = pg.hap(h).name();
            int p = -1;
            for (int q = 0; q < src.pathCount(); q++) if (src.pathName(q).equals(name)) p = q;
            String orig = spell(src, src.walk(p));
            eq(name, back.pathName(h), "written path order");
            String written = spell(back, back.walk(h));
            eq(pg.sequence(h), written, "written walk of " + name);
            if (!orig.equals(pg.sequence(h))) mismatched.add(name + (pg.hap(h).complete() ? "" : " (incomplete)"));
        }
        // Paths SiteBuilder cannot represent exactly must at least be flagged incomplete.
        for (String m : mismatched) check(m.endsWith("(incomplete)"), "model lost path " + m + " without flagging it");
        if (!mismatched.isEmpty()) System.out.println("      not exactly representable (flagged): " + mismatched);
        // Every S line is used by some walk or is on the backbone / a reference allele.
        for (int id = 1; id <= back.maxNodeId(); id++) {
            if (back.hasNode(id)) check(pg.nodes.has(id), "node " + id);
        }
    }

    // ------------------------------------------------------------------ end to end

    static void endToEnd() throws Exception {
        Path gbz = project.resolve("tmfiles/graph.giraffe.gbz");
        long t0 = System.nanoTime();
        GraphSource src = new GbzSource(gbz);
        Pangenome pg = SiteBuilder.build(src, SiteBuilder.chooseBackbone(src), m -> { });
        long t1 = System.nanoTime();
        System.out.printf("      GBZ -> Pangenome: %d haplotypes, %d sites (%d tail), %.1f s%n", pg.hapCount(),
                pg.siteCount(), pg.siteCount() - pg.normalSites(), (t1 - t0) / 1e9);

        // Edge set from the sites equals the brute-force one from all walks.
        long e0 = System.nanoTime();
        long[] fast = GfaWriter.edges(pg);
        long e1 = System.nanoTime();
        long[] brute = GfaWriter.edgesFromWalks(pg);
        long e2 = System.nanoTime();
        System.out.printf("      edges: %d from sites in %.0f ms, %d brute force in %.0f ms%n", fast.length,
                (e1 - e0) / 1e6, brute.length, (e2 - e1) / 1e6);
        check(Arrays.equals(fast, brute), "edge sets differ: " + diff(fast, brute));
        // Model sanity: allele counts agree with the per-haplotype codes.
        for (int i = 0; i < pg.siteCount(); i++) {
            panographics.model.Site st = pg.site(i);
            int[] cnt = new int[st.alleleCount()];
            for (int h = 0; h < pg.hapCount(); h++) if (st.code(h) >= 0) cnt[st.code(h)]++;
            for (int c = 0; c < cnt.length; c++) eq(cnt[c], st.allele(c).count(), "count of allele " + c + " at site " + i);
        }

        // Original sequences, straight from the source.
        String[] want = new String[src.pathCount()];
        String[] wantName = new String[src.pathCount()];
        src.forEachWalk((p, h, len) -> {
            StringBuilder sb = new StringBuilder();
            for (int k = 0; k < len; k++) {
                byte[] s = src.sequence(h[k] >>> 1);
                if ((h[k] & 1) == 0) for (byte b : s) sb.append((char) b);
                else for (int i = s.length - 1; i >= 0; i--) sb.append(panographics.model.NodeTable.complement((char) s[i]));
            }
            want[p] = sb.toString();
            wantName[p] = src.pathName(p).replaceAll("\\s", "_");
        });
        for (int h = 0; h < pg.hapCount(); h++) {
            int p = indexOf(wantName, pg.hap(h).name().replaceAll("\\s", "_"));
            check(p >= 0, "haplotype " + pg.hap(h).name() + " not in the source");
            check(want[p].equals(pg.sequence(h)), "model sequence of " + pg.hap(h).name() + " differs from the GBZ");
        }

        for (String fileName : List.of("roundtrip.gfa", "roundtrip.gfa.gz")) {
            Path out = scratch.resolve(fileName);
            int[] lastPct = {-1};
            boolean[] monotone = {true};
            long w0 = System.nanoTime();
            GfaWriter.write(pg, out, pct -> {
                if (pct < lastPct[0]) monotone[0] = false;
                lastPct[0] = pct;
            });
            long w1 = System.nanoTime();
            check(monotone[0] && lastPct[0] == 100, "progress ended at " + lastPct[0]);
            GfaSource gfa = new GfaSource(out);
            long r1 = System.nanoTime();
            int[] steps = {0};
            gfa.forEachWalk((p, h, len) -> steps[0] += len);
            long r2 = System.nanoTime();
            Pangenome pg2 = SiteBuilder.build(gfa, SiteBuilder.chooseBackbone(gfa), m -> { });
            long r3 = System.nanoTime();
            System.out.printf("      %s: %.1f MB; write %.2f s, GfaSource open %.2f s, stream all walks %.2f s (%d steps),"
                            + " SiteBuilder %.1f s%n", fileName, Files.size(out) / 1e6, (w1 - w0) / 1e9, (r1 - w1) / 1e9,
                    (r2 - r1) / 1e9, steps[0], (r3 - r2) / 1e9);
            eq(pg.hapCount(), gfa.pathCount(), "path count");
            eq(pg.hapCount(), pg2.hapCount(), "haplotype count after reload");
            for (int h = 0; h < pg2.hapCount(); h++) {
                String name = pg2.hap(h).name();
                int p = indexOf(wantName, name);
                check(p >= 0, "reloaded haplotype " + name + " not in the original");
                check(want[p].equals(pg2.sequence(h)), "sequence of " + name + " changed in " + fileName);
            }
            // Random access by path index agrees with streaming.
            for (int p : new int[] {0, 1, gfa.pathCount() / 2, gfa.pathCount() - 1}) {
                int[] w = gfa.walk(p);
                check(want[indexOf(wantName, gfa.pathName(p))].equals(spell(gfa, w)), "walk(" + p + ") in " + fileName);
            }
            // The file's L lines are exactly the edge set; every S line is referenced or is a backbone/ref node.
            checkLinks(out, fast);
            eq(GfaWriter.edges(pg2).length, GfaWriter.edgesFromWalks(pg2).length, "edge count after reload");
        }
    }

    private static void checkLinks(Path gfa, long[] edges) throws IOException {
        List<Long> got = new ArrayList<>();
        try (GfaSource.LineReader r = new GfaSource.LineReader(GfaSource.open(gfa), 1 << 20)) {
            while (r.readLine()) {
                if (r.buf[r.off] != 'L') continue;
                String[] f = new String(r.buf, r.off, r.len, StandardCharsets.US_ASCII).split("\t");
                int from = 2 * Integer.parseInt(f[1]) + (f[2].equals("-") ? 1 : 0);
                int to = 2 * Integer.parseInt(f[3]) + (f[4].equals("-") ? 1 : 0);
                eq("0M", f[5], "overlap");
                got.add(GfaWriter.canonical(from, to));
            }
        }
        eq(edges.length, got.size(), "L line count");
        long[] g = got.stream().mapToLong(Long::longValue).sorted().toArray();
        check(Arrays.equals(g, edges), "L lines differ from the edge set");
    }

    private static String spell(GraphSource s, int[] w) {
        StringBuilder sb = new StringBuilder();
        for (int h : w) {
            byte[] q = s.sequence(h >>> 1);
            if ((h & 1) == 0) for (byte b : q) sb.append((char) b);
            else for (int i = q.length - 1; i >= 0; i--) sb.append(panographics.model.NodeTable.complement((char) q[i]));
        }
        return sb.toString();
    }

    private static int indexOf(String[] a, String s) {
        for (int i = 0; i < a.length; i++) if (a[i].equals(s)) return i;
        return -1;
    }

    private static String diff(long[] a, long[] b) {
        java.util.TreeSet<Long> x = new java.util.TreeSet<>(), y = new java.util.TreeSet<>();
        for (long v : a) x.add(v);
        for (long v : b) y.add(v);
        java.util.TreeSet<Long> onlyA = new java.util.TreeSet<>(x), onlyB = new java.util.TreeSet<>(y);
        onlyA.removeAll(y);
        onlyB.removeAll(x);
        return "only from sites " + fmt(onlyA) + ", only from walks " + fmt(onlyB);
    }

    private static String fmt(java.util.Set<Long> s) {
        StringBuilder sb = new StringBuilder("[");
        int n = 0;
        for (long e : s) {
            if (n++ == 10) { sb.append(" ..."); break; }
            int f = (int) (e >>> 32), t = (int) e;
            sb.append(' ').append(f >>> 1).append((f & 1) == 0 ? '+' : '-').append("->").append(t >>> 1)
                    .append((t & 1) == 0 ? '+' : '-');
        }
        return sb.append(" ] (").append(s.size()).append(")").toString();
    }
}

package panographics.model;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;

/**
 * Self test for {@link Align}, {@link CoordMap} and {@link Notation}. Prints PASS/FAIL lines and exits non-zero on
 * failure. Real-data checks use {@code tmfiles/graph.giraffe.gbz} and {@code examples/rCRS.fa} (paths relative to
 * the working directory, or given as arguments: {@code [gbz] [rCRS.fa]}); they are skipped if the files are absent.
 */
public final class NotationSelfTest {
    private static int failures, passes;

    private static void check(boolean ok, String what) {
        if (ok) passes++; else failures++;
        System.out.println((ok ? "PASS " : "FAIL ") + what);
    }

    private static void eq(Object got, Object want, String what) {
        boolean ok = java.util.Objects.equals(got, want);
        check(ok, what + (ok ? "" : "  got <" + got + "> want <" + want + ">"));
    }

    public static void main(String[] args) throws Exception {
        alignUnits();
        fuzz();
        toyPangenome();
        parseUnits();
        Path gbz = Path.of(args.length > 0 ? args[0] : "tmfiles/graph.giraffe.gbz");
        Path rcrs = Path.of(args.length > 1 ? args[1] : "examples/rCRS.fa");
        if (Files.exists(gbz) && Files.exists(rcrs)) realData(gbz, rcrs);
        else System.out.println("SKIP real data (" + gbz + " or " + rcrs + " not found)");
        System.out.println(passes + " passed, " + failures + " failed");
        System.exit(failures == 0 ? 0 : 1);
    }

    // ------------------------------------------------------------------ helpers

    private static Mut sub(long p, String b) { return new Mut(Mut.Kind.SUB, p, b); }

    private static Mut del(long p) { return new Mut(Mut.Kind.DEL, p, ""); }

    private static Mut ins(long p, String b) { return new Mut(Mut.Kind.INS, p, b); }

    private static String rnd(Random r, int n, String alphabet) {
        StringBuilder sb = new StringBuilder(n);
        for (int i = 0; i < n; i++) sb.append(alphabet.charAt(r.nextInt(alphabet.length())));
        return sb.toString();
    }

    /** Random edits: substitutions, short indels, repeat-unit copies and N placeholders. */
    private static String mutate(Random r, String s, int edits) {
        StringBuilder sb = new StringBuilder(s);
        for (int e = 0; e < edits && sb.length() > 2; e++) {
            int p = r.nextInt(sb.length());
            switch (r.nextInt(6)) {
                case 0: sb.setCharAt(p, "ACGT".charAt(r.nextInt(4))); break;
                case 1: sb.deleteCharAt(p); break;
                case 2: sb.insert(p, rnd(r, 1 + r.nextInt(3), "ACGT")); break;
                case 3: { int l = 1 + r.nextInt(4); int q = Math.min(sb.length(), p + l); sb.insert(q, sb.substring(p, q)); break; }
                case 4: sb.insert(p, 'N'); break;
                default: sb.setCharAt(p, 'N');
            }
        }
        return sb.toString();
    }

    // ------------------------------------------------------------------ Align / diff units

    private static void alignUnits() {
        // homopolymer insertion goes to the 3' end of the run (rCRS 303-315 style: CCCCCCCTCCCCC + C -> 315.1C)
        eq(Notation.diff("ACCCCCCCTA", "ACCCCCCCCTA", 0), List.of(ins(7, "C")), "homopolymer insertion is rightmost");
        eq(Notation.diff("ACCCCCCCTA", "ACCCCCCCCCTA", 100), List.of(ins(107, "CC")), "two-base homopolymer insertion, offset");
        eq(Notation.diff("ACCCCCTA", "ACCCCTA", 0), List.of(del(5)), "homopolymer deletion is rightmost");
        eq(Notation.diff("GACACACAG", "GACACAG", 0), List.of(del(6), del(7)), "dinucleotide-repeat deletion is rightmost");
        String rep = "CCCCCTCTA";
        eq(Notation.diff("GA" + rep + rep + "GAG", "GA" + rep + "GAG", 8280),
                List.of(del(8291), del(8292), del(8293), del(8294), del(8295), del(8296), del(8297), del(8298), del(8299)),
                "9-bp repeat deletion is the 3' copy");
        eq(Notation.diff("ACATNACTT", "ACATACTT", 0), List.of(del(4)), "placeholder N becomes the deletion");
        eq(Notation.diff("ACATACTT", "ACATNACTT", 0), List.of(ins(3, "N")), "inserted N stays an insertion");
        eq(Notation.diff("AAANAAA", "AAAAAA", 0), List.of(del(3)), "N inside a homopolymer is the one deleted");
        eq(Notation.diff("ACGTACGT", "ACGAACGT", 0), List.of(sub(3, "A")), "substitution");
        eq(Notation.diff("ACNTA", "ACCTA", 0), List.of(sub(2, "C")), "N against a base is a substitution");
        eq(Notation.diff("ACGT", "ACGT", 0), List.of(), "identical: no muts");
        eq(Notation.diff("", "ACG", 5), List.of(ins(4, "ACG")), "empty ref: insertion before start");
        eq(Notation.diff("ACG", "", 5), List.of(del(5), del(6), del(7)), "empty alt: deletions");
        eq(Notation.apply("ACGT", 10, List.of(ins(9, "X"), sub(11, "G"), del(12), ins(13, "YZ"))), "XAGTYZ",
                "apply with insertions at both segment edges");
        eq(Notation.apply("ACGT", 10, List.of(sub(9, "G"), ins(14, "Q"), del(20))), "ACGT", "apply ignores muts outside");
    }

    private static void fuzz() {
        Random r = new Random(42);
        int bad = 0, badBand = 0, n = 3000;
        for (int t = 0; t < n; t++) {
            String a = rnd(r, r.nextInt(30), t % 3 == 0 ? "ACGTN" : t % 3 == 1 ? "AC" : "ACGT");
            String b = r.nextBoolean() ? mutate(r, a, 1 + r.nextInt(4)) : rnd(r, r.nextInt(30), "ACGTN");
            List<Mut> d = Notation.diff(a, b, 0);
            if (!Notation.apply(a, 0, d).equals(b)) { bad++; if (bad < 4) System.out.println("  fuzz: " + a + " -> " + b + " " + d); }
            if (!sorted(d)) bad++;
        }
        check(bad == 0, "diff/apply round trip on " + n + " random short pairs (" + bad + " bad)");
        // banded alignment: whole-genome sized, including a long indel that forces the band to widen
        for (int t = 0; t < 6; t++) {
            String a = rnd(r, 16_000 + r.nextInt(600), "ACGT");
            String b = mutate(r, a, 60);
            if (t >= 3) b = b.substring(0, 5000) + rnd(r, 150 * t, "ACGT") + b.substring(5000 + 40 * t);
            long t0 = System.nanoTime();
            List<Mut> d = Notation.diffGenome(a, b);
            long ms = (System.nanoTime() - t0) / 1_000_000;
            if (!Notation.apply(a, 0, d).equals(b)) badBand++;
            System.out.println("  diffGenome random " + a.length() + " vs " + b.length() + ": " + d.size() + " muts, " + ms + " ms");
        }
        check(badBand == 0, "diffGenome round trip on random 16 kb genomes incl. long indels");
        // banded and full alignment agree on cost
        int costDiff = 0;
        for (int t = 0; t < 30; t++) {
            String a = rnd(r, 1500 + r.nextInt(500), "ACGT");
            String b = mutate(r, a, 20);
            if (Align.align(a, b).cost() != Align.bandedResult(a, b).cost()) costDiff++;
        }
        check(costDiff == 0, "banded alignment finds the optimal cost (" + costDiff + " of 30 differ)");
    }

    private static boolean sorted(List<Mut> d) {
        for (int i = 1; i < d.size(); i++) if (d.get(i - 1).compareTo(d.get(i)) > 0) return false;
        return true;
    }

    // ------------------------------------------------------------------ toy pangenome

    /** An in-memory graph: one node per backbone base; each haplotype gets new nodes for its changes. */
    static final class ToySource implements GraphSource {
        final List<byte[]> seq = new ArrayList<>(List.of(new byte[0]));
        final List<int[]> paths = new ArrayList<>();
        final List<String> names = new ArrayList<>();
        final int bbLen;

        ToySource(String backbone) {
            bbLen = backbone.length();
            for (int i = 0; i < bbLen; i++) seq.add(new byte[] {(byte) backbone.charAt(i)});
            int[] w = new int[bbLen];
            for (int i = 0; i < bbLen; i++) w[i] = 2 * (i + 1);
            paths.add(w);
            names.add("backbone");
        }

        int node(String s) {
            seq.add(s.getBytes());
            return seq.size() - 1;
        }

        /** Adds a haplotype carrying {@code muts} (sorted) and returns its path index. */
        int add(String name, List<Mut> muts) {
            List<Integer> w = new ArrayList<>();
            int mi = 0;
            for (int p = -1; p < bbLen; p++) {
                if (p >= 0) {
                    Mut m = mi < muts.size() && muts.get(mi).pos() == p && muts.get(mi).kind() != Mut.Kind.INS ? muts.get(mi++) : null;
                    if (m == null) w.add(2 * (p + 1));
                    else if (m.kind() == Mut.Kind.SUB) w.add(2 * node(m.bases()));
                }
                if (mi < muts.size() && muts.get(mi).pos() == p && muts.get(mi).kind() == Mut.Kind.INS) w.add(2 * node(muts.get(mi++).bases()));
            }
            paths.add(w.stream().mapToInt(Integer::intValue).toArray());
            names.add(name);
            return paths.size() - 1;
        }

        @Override public int pathCount() { return paths.size(); }
        @Override public String pathName(int path) { return names.get(path); }
        @Override public int maxNodeId() { return seq.size() - 1; }
        @Override public boolean hasNode(int id) { return id > 0 && id < seq.size(); }
        @Override public byte[] sequence(int id) { return seq.get(id); }
        @Override public int[] walk(int path) { return paths.get(path); }
        @Override public void forEachWalk(WalkVisitor v) { for (int p = 0; p < paths.size(); p++) v.visit(p, paths.get(p), paths.get(p).length); }
        @Override public String describe() { return "toy"; }
    }

    private static void toyPangenome() throws IOException {
        // reference: 61 bases; backbone = reference with a placeholder N after ref 8 and two after ref 14
        String tail = "TATTAACCACTCACGGGAGCTCTCCATGCATTTGGTATTTT";
        String ref = "GATCACAGGTCTATCACCCT" + tail;
        String bb = "GATCACAGNGTCTATNNCACCCT" + tail;
        ToySource src = new ToySource(bb);
        List<List<Mut>> haps = List.of(
                List.of(sub(8, "C")),                                  // real insertion where the backbone has N
                List.of(del(8)),                                       // no insertion: N removed
                List.of(sub(2, "C"), ins(10, "T")),                    // insertion between real bases
                List.of(sub(15, "A"), ins(16, "GG")),                  // N group: substitution + insertion inside group
                List.of(ins(14, "CC")),                                // insertion right before the N group
                List.of(del(3), del(4), ins(22, "T"), ins(63, "GA")),  // deletions, insertions in a run and at the 3' end
                List.of(ins(-1, "AA"), sub(0, "T")));                  // insertion before the first base
        List<Integer> idx = new ArrayList<>();
        for (int i = 0; i < haps.size(); i++) idx.add(src.add("h" + i, haps.get(i)));
        Pangenome pg = SiteBuilder.build(src, 0, s -> {});
        CoordMap cm = CoordMap.align(bb, ref, "toyref");
        check(cm != null, "toy CoordMap built");
        if (cm == null) return;
        eq(cm.label(8), "8.1", "toy: placeholder N labeled 8.1");
        eq(cm.label(9), "9", "toy: base after the N labeled 9");
        eq(cm.label(15) + " " + cm.label(16), "14.1 14.2", "toy: N group labels");
        eq(cm.toBackbone(14, 2), 16L, "toy: toBackbone(14,2)");
        eq(cm.toBackbone(14, 3), -1L, "toy: toBackbone(14,3) absent");
        eq(cm.junctionAfter(14, 5), 16L, "toy: junctionAfter past the group end clamps to the group end");
        eq(cm.junctionAfter(0, 0), -1L, "toy: junctionAfter(0,0) is before the start");
        pg.setCoords(cm);
        for (int pass = 0; pass < 2; pass++) {
            String mode = pass == 0 ? "toy+coords" : "toy, backbone numbering";
            for (int i = 0; i < haps.size(); i++) {
                int h = pg.hapIndex("h" + i);
                String want = pg.sequence(h);
                check(want.equals(Notation.apply(bb, 0, haps.get(i))), mode + " h" + i + ": SiteBuilder spells the hap");
                String text = Notation.join(Notation.describe(pg, h));
                Notation.Parsed p = Notation.parse(pg, text);
                String got = Notation.apply(pg.backboneSeq(), 0, p.muts());
                check(got.equals(want) && p.problems().isEmpty(), mode + " h" + i + " round trip: " + text
                        + (got.equals(want) ? "" : "  got " + got + " want " + want) + (p.problems().isEmpty() ? "" : " " + p.problems()));
            }
            pg.setCoords(null);
        }
        pg.setCoords(cm);
        eq(Notation.join(Notation.describe(pg, pg.hapIndex("h0"))), "8.1C", "toy: SUB at placeholder N written 8.1C");
        eq(Notation.parse(pg, "8.1C").muts(), List.of(sub(8, "C")), "toy: 8.1C parses as SUB at the placeholder");
        eq(Notation.parse(pg, "9.1C").muts(), List.of(ins(9, "C")), "toy: 9.1C parses as INS after ref 9");
        eq(Notation.parse(pg, "8.2C").muts(), List.of(ins(8, "C")), "toy: 8.2C parses as INS after the placeholder");
        eq(Notation.parse(pg, "14.1A 14.2C 14.3G").muts(), List.of(sub(15, "A"), sub(16, "C"), ins(16, "G")),
                "toy: 14.1A 14.2C 14.3G = two SUBs + INS");
        eq(Notation.join(Notation.describe(pg, pg.hapIndex("h4"))), "14.1C 14.2C 14.3N 14.4N",
                "toy: insertion before an N group is rewritten onto the group");
        List<Notation.Token> t1 = Notation.describe(pg, pg.hapIndex("h1"));
        check(t1.size() == 1 && t1.get(0).nOnly() && t1.get(0).text().equals("8.1d"), "toy: deleting a placeholder N is an N-only token " + t1);
    }

    // ------------------------------------------------------------------ parse units

    private static void parseUnits() throws IOException {
        String bb = "GATCACAGGTCTATCACCCTATTAACCACTCACGGGAGCTCTCCATGCATTTGG";
        ToySource src = new ToySource(bb);
        src.add("h", List.of(sub(5, "T")));
        Pangenome pg = SiteBuilder.build(src, 0, s -> {});
        eq(Notation.parse(pg, "6T").muts(), List.of(sub(5, "T")), "parse 6T");
        eq(Notation.parse(pg, "c6t").muts(), List.of(sub(5, "T")), "parse c6t (case-insensitive, ref base)");
        eq(Notation.parse(pg, "6d, 7del;8-").muts(), List.of(del(5), del(6), del(7)), "parse d/del/- and separators");
        eq(Notation.parse(pg, "3-5d").muts(), List.of(del(2), del(3), del(4)), "parse range deletion");
        eq(Notation.parse(pg, "10.1CC").muts(), List.of(ins(9, "CC")), "parse 10.1CC expands");
        eq(Notation.parse(pg, "10.2A 10.1C").muts(), List.of(ins(9, "CA")), "parse insertion bases ordered by label");
        eq(Notation.parse(pg, "0.1A 54.1T").muts(), List.of(ins(-1, "A"), ins(53, "T")), "parse insertions at both ends");
        eq(Notation.parse(pg, "  # just a comment\n\n").muts(), List.of(), "parse comment only");

        String text = "6T 7Q, A8C;\t99999A 6G # 9X ignored\n12 13.1 x 4-2d 10AC 9G";
        Notation.Parsed p = Notation.parse(pg, text);
        List<Notation.Problem> pr = p.problems();
        for (Notation.Problem q : pr) System.out.println("  problem @" + q.offset() + "+" + q.length() + " \""
                + text.substring(q.offset(), q.offset() + q.length()) + "\": " + q.message());
        eq(p.muts(), List.of(sub(5, "T")), "parse with errors keeps only the good tokens");
        int[][] want = {
                {text.indexOf("7Q") + 1, 1},           // bad base
                {text.indexOf("A8C"), 3},              // wrong ref base (backbone has G)
                {text.indexOf("99999A"), 6},           // outside
                {text.indexOf("6G"), 2},               // two changes at 6
                {text.indexOf("12 "), 2},              // no change
                {text.indexOf("13.1"), 4},             // no change
                {text.indexOf(" x ") + 1, 1},          // unreadable
                {text.indexOf("4-2d"), 4},             // bad range
                {text.indexOf("10AC"), 4},             // multi-base substitution
                {text.indexOf("9G"), 2},               // already G
        };
        boolean ok = pr.size() == want.length;
        for (int i = 0; ok && i < want.length; i++) ok = pr.get(i).offset() == want[i][0] && pr.get(i).length() == want[i][1];
        check(ok, "parse problems: " + pr.size() + " with the expected offsets");
        Notation.Parsed junk = Notation.parse(pg, "\u0000 ... 1.2.3 -5 263G263 ..d 999999999999999999A 1-99999999999d");
        check(junk.muts().isEmpty() && junk.problems().size() == 8, "parse junk does not throw (" + junk.problems().size() + " problems)");
    }

    // ------------------------------------------------------------------ real data

    private static String readFasta(Path p) throws IOException {
        StringBuilder sb = new StringBuilder();
        for (String line : Files.readAllLines(p)) if (!line.startsWith(">")) sb.append(line.trim());
        return sb.toString();
    }

    private static void realData(Path gbz, Path rcrsPath) throws Exception {
        String rcrs = readFasta(rcrsPath).toUpperCase();
        long t0 = System.nanoTime();
        GraphSource src = new panographics.io.GbzSource(gbz);
        int bbPath = SiteBuilder.chooseBackbone(src);
        Pangenome pg = SiteBuilder.build(src, bbPath, s -> {});
        System.out.printf("  loaded %s, backbone %s, %d sites, %d haplotypes (%.1f s)%n", gbz.getFileName(),
                pg.backboneName(), pg.siteCount(), pg.hapCount(), (System.nanoTime() - t0) / 1e9);
        String bb = pg.backboneSeq();

        // CoordMap on the backbone (H2a2a1)
        t0 = System.nanoTime();
        CoordMap cm = CoordMap.align(bb, rcrs, "rCRS");
        double cmMs = (System.nanoTime() - t0) / 1e6;
        check(cm != null, String.format("CoordMap %s vs rCRS built in %.0f ms, identity %.4f", pg.backboneName(), cmMs,
                cm == null ? 0 : cm.identity()));
        if (cm == null) return;
        int nonNBad = 0, nIns = 0, nOnRef = 0;
        StringBuilder nLabels = new StringBuilder();
        for (int p = 0; p < bb.length(); p++) {
            char c = bb.charAt(p);
            if (c == 'N') {
                if (cm.insIndex(p) > 0) nIns++; else nOnRef++;
                if (nLabels.length() < 400) nLabels.append(cm.label(p)).append(' ');
            } else if (cm.insIndex(p) != 0 || rcrs.charAt(cm.refPos(p) - 1) != c) {
                nonNBad++;
                if (nonNBad < 5) System.out.println("  backbone " + p + " " + c + " labeled " + cm.label(p));
            }
        }
        System.out.println("  backbone N labels: " + nLabels.toString().trim());
        check(nonNBad == 0, "every non-N " + pg.backboneName() + " base maps to an identical rCRS base (" + nonNBad + " do not)");
        check(nIns > 0, pg.backboneName() + " placeholder N's get .k labels (" + nIns + " inserted, " + nOnRef + " on rCRS bases)");
        int bad3107 = 0;
        for (int r = 1; r <= rcrs.length(); r++) {
            long p = cm.toBackbone(r, 0);
            if (p >= 0 && cm.refPos(p) != r) bad3107++;
            if (p >= 0 && !cm.label(p).equals(Integer.toString(r))) bad3107++;
        }
        check(bad3107 == 0, "toBackbone / label consistent for every rCRS position");
        System.out.println("  rCRS 3107 on backbone: " + cm.toBackbone(3107, 0) + "; 315.1 -> " + cm.toBackbone(315, 1)
                + "; junctionAfter(315,0) = " + cm.junctionAfter(315, 0) + " (label " + cm.label(cm.junctionAfter(315, 0)) + ")");

        // CoordMap on mt-MRCA
        int mrca = pg.hapIndex("mt-MRCA");
        if (mrca >= 0) {
            String ms = pg.sequence(mrca);
            t0 = System.nanoTime();
            CoordMap cm2 = CoordMap.align(ms, rcrs, "rCRS");
            double ms2 = (System.nanoTime() - t0) / 1e6;
            check(cm2 != null && cm2.identity() > 0.99, String.format("CoordMap mt-MRCA vs rCRS in %.0f ms, identity %.4f",
                    ms2, cm2 == null ? 0 : cm2.identity()));
            if (cm2 != null) {
                StringBuilder sb = new StringBuilder();
                int mism = 0, ins = 0;
                for (int p = 0; p < ms.length(); p++) {
                    char c = ms.charAt(p);
                    if (cm2.insIndex(p) > 0) { if (c != 'N') { ins++; sb.append(cm2.label(p)).append(c).append(' '); } }
                    else if (rcrs.charAt(cm2.refPos(p) - 1) != c) { mism++; sb.append(cm2.label(p)).append(c).append(' '); }
                }
                System.out.println("  mt-MRCA vs rCRS (non-N mapped differences " + mism + ", non-N inserted " + ins + "): " + sb.toString().trim());
                check(mism < 120, "mt-MRCA labels sensible (" + mism + " mismatched mapped bases)");
            }
        }

        // pick haplotypes: all with a tail or unusual length, plus a spread of others
        int H = pg.hapCount();
        int[] lens = new int[H];
        java.util.Map<Integer, Integer> lenCount = new java.util.HashMap<>();
        for (int h = 0; h < H; h++) { lens[h] = pg.sequence(h).length(); lenCount.merge(lens[h], 1, Integer::sum); }
        List<Integer> chosen = new ArrayList<>();
        int tails = 0, unusual = 0;
        for (int h = 0; h < H; h++) {
            boolean tail = pg.departure(h) >= 0, odd = lenCount.get(lens[h]) < 100;
            if (tail) tails++;
            if (odd) unusual++;
            if (tail || odd || h % 6 == 0) chosen.add(h);
        }
        System.out.println("  round-trip set: " + chosen.size() + " haplotypes (" + tails + " with tails, " + unusual + " of unusual length)");

        // describe -> parse -> apply, with rCRS numbering, on every haplotype
        pg.setCoords(cm);
        List<Integer> all = new ArrayList<>();
        for (int h = 0; h < H; h++) all.add(h);
        roundTrip(pg, all, "rCRS numbering");
        // and with backbone numbering on a subset
        pg.setCoords(null);
        List<Integer> sub = new ArrayList<>();
        for (int i = 0; i < chosen.size(); i += 3) sub.add(chosen.get(i));
        roundTrip(pg, sub, "backbone numbering");
        pg.setCoords(cm);

        // diffGenome -> apply
        int bad = 0;
        long tt = 0, maxT = 0;
        for (int h : chosen) {
            String seq = pg.sequence(h);
            long a = System.nanoTime();
            List<Mut> d = Notation.diffGenome(bb, seq);
            long e = System.nanoTime() - a;
            tt += e; maxT = Math.max(maxT, e);
            if (!Notation.apply(bb, 0, d).equals(seq)) {
                bad++;
                if (bad < 4) System.out.println("  diffGenome mismatch for " + pg.hap(h).name());
            }
        }
        check(bad == 0, String.format("diffGenome round trip on %d genomes: %.2f ms/genome average, %.1f ms max",
                chosen.size(), tt / 1e6 / chosen.size(), maxT / 1e6));

        // N-only statistics over every haplotype
        long tokens = 0, nOnly = 0;
        int[] perHap = new int[H];
        t0 = System.nanoTime();
        for (int h = 0; h < H; h++) {
            for (Notation.Token t : Notation.describe(pg, h)) {
                tokens++;
                if (t.nOnly()) { nOnly++; perHap[h]++; }
            }
        }
        double descMs = (System.nanoTime() - t0) / 1e6 / H;
        int[] sorted = perHap.clone();
        Arrays.sort(sorted);
        System.out.printf("  describe over all %d haplotypes: %.3f ms each; tokens %.1f per hap, N-only %.1f per hap (median %d, max %d)%n",
                H, descMs, tokens / (double) H, nOnly / (double) H, sorted[H / 2], sorted[H - 1]);
        int h0 = pg.hapIndex("J2a1a1a1");
        if (h0 >= 0) {
            StringBuilder sb = new StringBuilder();
            for (Notation.Token t : Notation.describe(pg, h0)) sb.append(t.nOnly() ? "(" + t.text() + ")" : t.text()).append(' ');
            System.out.println("  J2a1a1a1 (N-only in parentheses): " + sb.toString().trim());
        }
    }

    private static void roundTrip(Pangenome pg, List<Integer> haps, String mode) {
        String bb = pg.backboneSeq();
        int bad = 0, problems = 0;
        long tDesc = 0, tParse = 0, maxT = 0;
        for (int h : haps) {
            String want = pg.sequence(h);
            long a = System.nanoTime();
            String text = Notation.join(Notation.describe(pg, h));
            long b = System.nanoTime();
            Notation.Parsed p = Notation.parse(pg, text);
            long c = System.nanoTime();
            tDesc += b - a;
            tParse += c - b;
            maxT = Math.max(maxT, c - a);
            String got = Notation.apply(bb, 0, p.muts());
            if (!p.problems().isEmpty()) problems++;
            if (!got.equals(want)) {
                bad++;
                if (bad < 4) {
                    System.out.println("  mismatch " + pg.hap(h).name() + " (" + mode + "): " + (text.length() > 300 ? text.substring(0, 300) + "..." : text));
                    int i = 0;
                    while (i < Math.min(got.length(), want.length()) && got.charAt(i) == want.charAt(i)) i++;
                    System.out.println("    first difference at " + i + ": got ..." + got.substring(Math.max(0, i - 10), Math.min(got.length(), i + 20))
                            + " want ..." + want.substring(Math.max(0, i - 10), Math.min(want.length(), i + 20)));
                }
            }
        }
        check(bad == 0 && problems == 0, String.format(
                "describe/parse/apply round trip (%s) on %d haplotypes: %d mismatches, %d with problems; %.3f ms describe + %.3f ms parse per hap, %.1f ms max",
                mode, haps.size(), bad, problems, tDesc / 1e6 / haps.size(), tParse / 1e6 / haps.size(), maxT / 1e6));
    }
}

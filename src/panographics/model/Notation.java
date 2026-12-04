package panographics.model;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Mutation lists in PhyloTree / HaploGrep style: {@code 263G} (substitution), {@code 523d} (deletion),
 * {@code 315.1C} (insertion, one label per inserted base), with indels at their 3'-most equivalent position.
 *
 * <p>Labels come from {@link Pangenome#label}, i.e. from the {@link CoordMap} when one is set. A backbone base
 * that is itself an insertion relative to the reference (say a placeholder {@code N} labeled {@code 191.1}) is
 * changed with {@code 191.1C}; {@link #parse} therefore reads a label that exists on the backbone as a change of
 * that base and any other {@code r.k} label as an insertion. {@link #describe} writes its output so that this
 * reading reproduces the haplotype exactly.
 */
public final class Notation {
    /**
     * One mutation as text. {@code nOnly} marks changes that only involve {@code N} (a base becoming {@code N}, an
     * {@code N} deleted, or only {@code N}s inserted), which are usually alignment placeholders.
     */
    public record Token(String text, Mut mut, boolean nOnly) {
        public Token(String text, Mut mut) { this(text, mut, false); }
    }

    public record Problem(int offset, int length, String message) {}

    public record Parsed(List<Mut> muts, List<Problem> problems) {}

    /** Backbone bases added on each side of a deviating site before aligning it. */
    private static final int FLANK = 10;

    private Notation() {}

    // ------------------------------------------------------------------ describing

    /** Tokens for every site where haplotype {@code hap} deviates from the backbone, sorted by position. */
    public static List<Token> describe(Pangenome pg, int hap) {
        String bb = pg.backboneSeq();
        List<Mut> muts = forLabels(pg, bb, hapMuts(pg, hap, bb));
        List<Token> out = new ArrayList<>(muts.size());
        for (Mut m : muts) out.add(new Token(token(pg, m), m, nOnly(m, bb)));
        return out;
    }

    /** Tokens joined by single spaces. */
    public static String join(List<Token> tokens) {
        StringBuilder sb = new StringBuilder();
        for (Token t : tokens) {
            if (sb.length() > 0) sb.append(' ');
            sb.append(t.text());
        }
        return sb.toString();
    }

    /**
     * Muts turning the backbone {@code bb} into haplotype {@code hap}: each deviating site's backbone segment is
     * aligned to the haplotype's allele, the pieces are joined into one whole-genome edit script, and indels are
     * then moved to their rightmost position in genome context (possibly across site boundaries).
     */
    static List<Mut> hapMuts(Pangenome pg, int hap, String bb) {
        int[] dev = pg.deviations(hap);
        long[][] spans = new long[dev.length][];
        int ns = 0;
        for (int s : dev) {
            int c = pg.site(s).code(hap);
            if (c < 0) continue; // missing: no tokens
            spans[ns++] = new long[] {pg.siteStart(s), pg.siteEnd(s), s};
        }
        spans = Arrays.copyOf(spans, ns);
        Arrays.sort(spans, (x, y) -> x[0] != y[0] ? Long.compare(x[0], y[0]) : Long.compare(x[1], y[1]));
        StringBuilder hs = new StringBuilder(bb.length() + 64);
        ByteList ops = new ByteList(bb.length() + 64);
        int cur = 0, L = bb.length();
        // windows: sites widened by FLANK backbone bases on each side (so an indel at a site edge can be placed
        // as well as in a whole-genome alignment), merged when they touch
        for (int a = 0; a < ns; ) {
            int wStart = (int) Math.max(cur, spans[a][0] - FLANK);
            int wEnd = (int) Math.min(L, spans[a][1] + FLANK);
            int b = a;
            StringBuilder alt = new StringBuilder();
            int pos = wStart;
            while (true) {
                int start = (int) spans[b][0], end = (int) spans[b][1];
                if (start < pos) throw new IllegalStateException("overlapping deviation sites at backbone " + start);
                Site site = pg.site((int) spans[b][2]);
                alt.append(bb, pos, start).append(site.allele(site.code(hap)).seq);
                pos = end;
                wEnd = (int) Math.max(wEnd, Math.min(L, end + FLANK));
                if (b + 1 < ns && spans[b + 1][0] - FLANK <= wEnd && spans[b + 1][0] >= pos) b++;
                else break;
            }
            alt.append(bb, pos, wEnd);
            for (int k = cur; k < wStart; k++) ops.add(Align.M);
            hs.append(bb, cur, wStart);
            ops.addAll(Align.global(bb.substring(wStart, wEnd), alt));
            hs.append(alt);
            cur = wEnd;
            a = b + 1;
        }
        for (int k = cur; k < L; k++) ops.add(Align.M);
        hs.append(bb, cur, L);
        Align.normalize(bb, hs, ops.a, ops.n);
        return toMuts(bb, hs, ops.a, ops.n, 0);
    }

    /** Muts turning {@code ref} (a backbone segment starting at {@code refStart}) into {@code alt}; normalized, sorted. */
    public static List<Mut> diff(String ref, String alt, long refStart) {
        byte[] ops = Align.global(ref, alt);
        return toMuts(ref, alt, ops, ops.length, refStart);
    }

    /** Muts turning a whole backbone into a whole genome (banded alignment); normalized, sorted. */
    public static List<Mut> diffGenome(String backbone, String genome) {
        byte[] ops = Align.banded(backbone, genome);
        return toMuts(backbone, genome, ops, ops.length, 0);
    }

    static List<Mut> toMuts(CharSequence a, CharSequence b, byte[] ops, int len, long start) {
        List<Mut> out = new ArrayList<>();
        int i = 0, j = 0, c = 0;
        while (c < len) {
            byte op = ops[c];
            if (op == Align.M) {
                if (a.charAt(i) != b.charAt(j)) out.add(new Mut(Mut.Kind.SUB, start + i, String.valueOf(b.charAt(j))));
                i++; j++; c++;
            } else if (op == Align.D) {
                out.add(new Mut(Mut.Kind.DEL, start + i, ""));
                i++; c++;
            } else {
                int run = 0;
                while (c + run < len && ops[c + run] == Align.I) run++;
                out.add(new Mut(Mut.Kind.INS, start + i - 1, b.subSequence(j, j + run).toString()));
                j += run; c += run;
            }
        }
        return out;
    }

    /**
     * Rewrites insertions whose labels would name an existing backbone base: an insertion just before a run of
     * backbone bases that are themselves insertions relative to the reference (labels {@code r.1}, {@code r.2}, …)
     * becomes substitutions/deletions of that run plus an insertion after its end. The result spells the same
     * genome and every insertion label is free on the backbone, so {@link #parse} reads the text back exactly.
     */
    public static List<Mut> forLabels(Pangenome pg, List<Mut> muts) {
        return forLabels(pg, pg.backboneSeq(), muts);
    }

    static List<Mut> forLabels(Pangenome pg, String bb, List<Mut> muts) {
        CoordMap cm = pg.coords();
        if (cm == null) return muts;
        int len = bb.length();
        boolean any = false;
        for (Mut m : muts) {
            if (m.kind() == Mut.Kind.INS && m.pos() + 1 < len && cm.insIndex(m.pos() + 1) > 0) { any = true; break; }
        }
        if (!any) return muts;
        List<Mut> out = new ArrayList<>(muts.size() + 4);
        int idx = 0;
        while (idx < muts.size()) {
            Mut m = muts.get(idx);
            if (!(m.kind() == Mut.Kind.INS && m.pos() + 1 < len && cm.insIndex(m.pos() + 1) > 0)) {
                out.add(m);
                idx++;
                continue;
            }
            long p = m.pos();
            long q = p + 1;
            while (q + 1 < len && cm.insIndex(q + 1) > 0) q++;
            // render everything at junction p, bases p+1..q and the junctions after them
            long hiKey = 2 * q + 2;
            StringBuilder s = new StringBuilder();
            Map<Long, String> at = new HashMap<>();
            Map<Long, Boolean> del = new HashMap<>();
            while (idx < muts.size() && muts.get(idx).sortKey() <= hiKey) {
                Mut x = muts.get(idx++);
                if (x.kind() == Mut.Kind.INS) at.merge(x.pos(), x.bases(), String::concat);
                else if (x.kind() == Mut.Kind.DEL) del.put(x.pos(), true);
                else at.put(-x.pos() - 2, x.bases()); // substitution, keyed apart from junctions
            }
            if (at.containsKey(p)) s.append(at.get(p));
            for (long x = p + 1; x <= q; x++) {
                if (!del.containsKey(x)) {
                    String sub = at.get(-x - 2);
                    s.append(sub != null ? sub : String.valueOf(bb.charAt((int) x)));
                }
                if (at.containsKey(x)) s.append(at.get(x));
            }
            int span = (int) (q - p);
            for (int t = 0; t < span; t++) {
                long x = p + 1 + t;
                if (t < s.length()) {
                    if (s.charAt(t) != bb.charAt((int) x)) out.add(new Mut(Mut.Kind.SUB, x, String.valueOf(s.charAt(t))));
                } else {
                    out.add(new Mut(Mut.Kind.DEL, x, ""));
                }
            }
            if (s.length() > span) out.add(new Mut(Mut.Kind.INS, q, s.substring(span)));
        }
        return out;
    }

    private static boolean isN(char c) { return c == 'N' || c == 'n'; }

    private static boolean nOnly(Mut m, String bb) {
        switch (m.kind()) {
            case SUB: return isN(m.bases().charAt(0));
            case DEL: return m.pos() >= 0 && m.pos() < bb.length() && isN(bb.charAt((int) m.pos()));
            default:
                for (int i = 0; i < m.bases().length(); i++) if (!isN(m.bases().charAt(i))) return false;
                return !m.bases().isEmpty();
        }
    }

    /** Text for one mutation; an insertion of several bases gives one space-separated label per base. */
    public static String token(Pangenome pg, Mut m) {
        switch (m.kind()) {
            case SUB: return pg.label(m.pos()) + m.bases();
            case DEL: return pg.label(m.pos()) + "d";
            default: {
                CoordMap cm = pg.coords();
                long p = m.pos();
                String head;
                int k0;
                if (cm != null) { head = cm.refPos(p) + "."; k0 = cm.insIndex(p); }
                else { head = (p + 1) + "."; k0 = 0; }
                StringBuilder sb = new StringBuilder();
                for (int i = 0; i < m.bases().length(); i++) {
                    if (i > 0) sb.append(' ');
                    sb.append(head).append(k0 + i + 1).append(m.bases().charAt(i));
                }
                return sb.toString();
            }
        }
    }

    // ------------------------------------------------------------------ parsing

    private static final Pattern TOKEN = Pattern.compile(
            "([ACGTN]?)(\\d+)(?:\\.(\\d+))?(?:-(\\d+))?(.*)", Pattern.CASE_INSENSITIVE);
    /** Accepted base letters: nucleotides, N and IUPAC ambiguity codes except D (which means deletion). */
    private static final String BASES = "ACGTNRYKMSWBHV";

    private record Ins(long junction, long labelKey, char base, int order) {}

    /**
     * Reads a mutation list. Tokens are separated by whitespace, commas or semicolons; {@code #} starts a comment.
     * Forms: {@code 263G}, {@code A263G}, {@code 263d} / {@code 263del} / {@code 263-}, {@code 315.1C},
     * {@code 309.1CC}, {@code 8281-8289d}. A token with a problem contributes no mutations. Never throws.
     */
    public static Parsed parse(Pangenome pg, String text) {
        List<Problem> problems = new ArrayList<>();
        List<Mut> muts = new ArrayList<>();
        if (text == null) return new Parsed(muts, problems);
        String bb;
        CoordMap cm;
        try {
            bb = pg.backboneSeq();
            cm = pg.coords();
        } catch (RuntimeException e) {
            problems.add(new Problem(0, text.length(), "No genome is loaded."));
            return new Parsed(muts, problems);
        }
        Map<Long, Integer> usedBase = new HashMap<>();            // backbone pos -> token offset
        Map<String, Integer> usedIns = new HashMap<>();           // junction:labelKey -> token offset
        List<Ins> ins = new ArrayList<>();
        int n = text.length(), i = 0, order = 0;
        while (i < n) {
            char ch = text.charAt(i);
            if (ch == '#') {
                while (i < n && text.charAt(i) != '\n') i++;
                continue;
            }
            if (Character.isWhitespace(ch) || ch == ',' || ch == ';') { i++; continue; }
            int start = i;
            while (i < n) {
                char c = text.charAt(i);
                if (Character.isWhitespace(c) || c == ',' || c == ';' || c == '#') break;
                i++;
            }
            String tok = text.substring(start, i);
            try {
                order = parseToken(pg, bb, cm, tok, start, problems, muts, ins, usedBase, usedIns, order);
            } catch (RuntimeException e) {
                problems.add(new Problem(start, tok.length(), "Cannot read \"" + tok + "\"."));
            }
        }
        // merge insertions at the same junction, ordered by label
        ins.sort((x, y) -> x.junction != y.junction ? Long.compare(x.junction, y.junction)
                : x.labelKey != y.labelKey ? Long.compare(x.labelKey, y.labelKey) : Integer.compare(x.order, y.order));
        for (int k = 0; k < ins.size(); ) {
            int e = k;
            StringBuilder sb = new StringBuilder();
            while (e < ins.size() && ins.get(e).junction == ins.get(k).junction) sb.append(ins.get(e++).base);
            muts.add(new Mut(Mut.Kind.INS, ins.get(k).junction, sb.toString()));
            k = e;
        }
        muts.sort(null);
        return new Parsed(muts, problems);
    }

    private static long labelKey(long r, long k) { return r << 32 | k; }

    private static String labelText(long r, long k) { return k == 0 ? Long.toString(r) : r + "." + k; }

    private static int parseToken(Pangenome pg, String bb, CoordMap cm, String tok, int off, List<Problem> problems,
                                  List<Mut> muts, List<Ins> insOut, Map<Long, Integer> usedBase,
                                  Map<String, Integer> usedIns, int order) {
        int len = tok.length();
        Matcher mt = TOKEN.matcher(tok);
        if (!mt.matches()) {
            problems.add(new Problem(off, len, "Cannot read \"" + tok + "\"; expected something like 263G, 523d or 315.1C."));
            return order;
        }
        String prefix = mt.group(1).toUpperCase();
        String rs = mt.group(2), ks = mt.group(3), r2s = mt.group(4);
        String suffix = mt.group(5).toUpperCase();
        if (rs.length() > 9 || (ks != null && ks.length() > 6) || (r2s != null && r2s.length() > 9)) {
            problems.add(new Problem(off, len, "Position in \"" + tok + "\" is too large."));
            return order;
        }
        long r = Long.parseLong(rs), k = ks == null ? 0 : Long.parseLong(ks);
        long maxR = cm != null ? cm.referenceLength() : bb.length();
        String numbering = cm != null ? cm.name() : pg.backboneName();
        if (r > maxR || (r == 0 && k == 0)) {
            problems.add(new Problem(off, len, "Position " + labelText(r, k) + " is outside 1-" + maxR + " ("
                    + numbering + ")."));
            return order;
        }
        boolean isDel = suffix.equals("D") || suffix.equals("DEL") || suffix.equals("-");
        if (suffix.isEmpty()) {
            problems.add(new Problem(off, len, "\"" + tok + "\" says no change; add a base (263G) or d for a deletion (263d)."));
            return order;
        }
        if (!isDel) {
            for (int c = 0; c < suffix.length(); c++) {
                if (BASES.indexOf(suffix.charAt(c)) < 0) {
                    int at = off + len - suffix.length() + c;
                    problems.add(new Problem(at, 1, "'" + tok.charAt(len - suffix.length() + c)
                            + "' is not a base; use A, C, G, T, N (or an IUPAC code), or d for a deletion."));
                    return order;
                }
            }
        }
        if (r2s != null) {
            long r2 = Long.parseLong(r2s);
            if (!isDel) {
                problems.add(new Problem(off, len, "Ranges are only for deletions, like 8281-8289d."));
                return order;
            }
            if (k != 0 || !prefix.isEmpty()) {
                problems.add(new Problem(off, len, "Write a deleted range as plain positions, like 8281-8289d."));
                return order;
            }
            if (r2 < r || r2 > maxR) {
                problems.add(new Problem(off, len, "Range " + r + "-" + r2 + " is not a valid stretch of 1-" + maxR + "."));
                return order;
            }
            long from, to;
            if (cm != null) {
                from = cm.junctionAfter((int) r - 1, Integer.MAX_VALUE) + 1;
                to = cm.junctionAfter((int) r2, 0);
            } else {
                from = r - 1;
                to = r2 - 1;
            }
            if (from > to) {
                problems.add(new Problem(off, len, "None of " + r + "-" + r2 + " is on the backbone; nothing to delete."));
                return order;
            }
            for (long p = from; p <= to; p++) {
                if (usedBase.containsKey(p)) {
                    problems.add(new Problem(off, len, "Two changes at " + pg.label(p) + "."));
                    return order;
                }
            }
            for (long p = from; p <= to; p++) {
                usedBase.put(p, off);
                muts.add(new Mut(Mut.Kind.DEL, p, ""));
            }
            return order;
        }
        // single label r.k (k may be 0)
        if (isDel) {
            long p = onBackbone(cm, bb, r, k);
            if (p < 0) {
                problems.add(new Problem(off, len, labelText(r, k) + " is not on the backbone; nothing to delete."));
                return order;
            }
            if (!checkPrefix(prefix, bb, p, r, k, off, len, problems)) return order;
            if (usedBase.containsKey(p)) {
                problems.add(new Problem(off, len, "Two changes at " + labelText(r, k) + "."));
                return order;
            }
            usedBase.put(p, off);
            muts.add(new Mut(Mut.Kind.DEL, p, ""));
            return order;
        }
        // bases: substitution(s) of existing labels, insertions for the others
        List<Mut> subs = new ArrayList<>();
        List<Ins> ins = new ArrayList<>();
        for (int t = 0; t < suffix.length(); t++) {
            long kt = k + t;
            char base = suffix.charAt(t);
            long p = onBackbone(cm, bb, r, kt);
            if (p >= 0) {
                if (k == 0 && suffix.length() > 1) {
                    problems.add(new Problem(off, len, "A substitution changes one base; write an insertion as "
                            + r + ".1" + suffix + "."));
                    return order;
                }
                if (t == 0 && !checkPrefix(prefix, bb, p, r, kt, off, len, problems)) return order;
                if (Character.toUpperCase(bb.charAt((int) p)) == base) {
                    if (suffix.length() == 1) {
                        problems.add(new Problem(off, len, labelText(r, kt) + " is already " + base + " on the backbone."));
                        return order;
                    }
                    continue;
                }
                if (usedBase.containsKey(p)) {
                    problems.add(new Problem(off, len, "Two changes at " + labelText(r, kt) + "."));
                    return order;
                }
                subs.add(new Mut(Mut.Kind.SUB, p, String.valueOf(base)));
            } else {
                if (k == 0 && suffix.length() > 1) {
                    problems.add(new Problem(off, len, "A substitution changes one base; write an insertion as "
                            + r + ".1" + suffix + "."));
                    return order;
                }
                if (t == 0 && !prefix.isEmpty()) {
                    problems.add(new Problem(off, len, "There is no backbone base at " + labelText(r, kt)
                            + " to compare with " + prefix + "."));
                    return order;
                }
                long j = junction(cm, bb, r, Math.max(0, kt - 1));
                String key = j + ":" + labelKey(r, kt);
                if (usedIns.containsKey(key)) {
                    problems.add(new Problem(off, len, "Two changes at " + labelText(r, kt) + "."));
                    return order;
                }
                ins.add(new Ins(j, labelKey(r, kt), base, order + t));
            }
        }
        for (Mut m : subs) {
            usedBase.put(m.pos(), off);
            muts.add(m);
        }
        for (Ins x : ins) {
            usedIns.put(x.junction + ":" + x.labelKey, off);
            insOut.add(x);
        }
        return order + suffix.length();
    }

    private static boolean checkPrefix(String prefix, String bb, long p, long r, long k, int off, int len,
                                       List<Problem> problems) {
        if (prefix.isEmpty()) return true;
        char have = Character.toUpperCase(bb.charAt((int) p));
        if (have != prefix.charAt(0)) {
            problems.add(new Problem(off, len, "The backbone has " + have + " at " + labelText(r, k) + ", not "
                    + prefix + "."));
            return false;
        }
        return true;
    }

    /** Backbone position labeled {@code r.k}, or -1. */
    private static long onBackbone(CoordMap cm, String bb, long r, long k) {
        if (cm != null) return cm.toBackbone((int) r, (int) k);
        return k == 0 && r >= 1 && r <= bb.length() ? r - 1 : -1;
    }

    /** Junction (insert after this backbone position) for a new base labeled {@code r.(k+1)}. */
    private static long junction(CoordMap cm, String bb, long r, long k) {
        if (cm != null) return cm.junctionAfter((int) r, (int) Math.min(k, Integer.MAX_VALUE));
        return Math.min(r, bb.length()) - 1;
    }

    // ------------------------------------------------------------------ applying

    /**
     * Applies the muts that touch {@code segment} (backbone positions {@code [segStart, segStart + length)}):
     * substitutions and deletions inside it, insertions whose junction {@code pos + 1} lies in
     * {@code [segStart, segStart + length]}. Muts are taken in sorted order; conflicting extras are ignored.
     */
    public static String apply(String segment, long segStart, List<Mut> muts) {
        List<Mut> sorted = muts;
        for (int i = 1; i < muts.size(); i++) {
            if (muts.get(i - 1).compareTo(muts.get(i)) > 0) {
                sorted = new ArrayList<>(muts);
                sorted.sort(null);
                break;
            }
        }
        int len = segment.length();
        long end = segStart + len;
        StringBuilder out = new StringBuilder(len + 16);
        int cur = 0;
        for (Mut m : sorted) {
            if (m.kind() == Mut.Kind.INS) {
                long j = m.pos() + 1;
                if (j < segStart || j > end) continue;
                int at = (int) (j - segStart);
                if (at < cur) continue;
                out.append(segment, cur, at).append(m.bases());
                cur = at;
            } else {
                if (m.pos() < segStart || m.pos() >= end) continue;
                int at = (int) (m.pos() - segStart);
                if (at < cur) continue;
                out.append(segment, cur, at);
                if (m.kind() == Mut.Kind.SUB) out.append(m.bases());
                cur = at + 1;
            }
        }
        out.append(segment, cur, len);
        return out.toString();
    }

    // ------------------------------------------------------------------ helpers

    private static final class ByteList {
        byte[] a;
        int n;

        ByteList(int cap) { a = new byte[Math.max(16, cap)]; }

        void add(byte b) {
            if (n == a.length) a = Arrays.copyOf(a, n * 2);
            a[n++] = b;
        }

        void addAll(byte[] b) {
            if (n + b.length > a.length) a = Arrays.copyOf(a, Math.max(n * 2, n + b.length));
            System.arraycopy(b, 0, a, n, b.length);
            n += b.length;
        }
    }
}

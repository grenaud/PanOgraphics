package panographics.model;

/**
 * Global affine-gap alignment of two DNA strings, returning an edit script.
 *
 * <p>The script is a byte per alignment column: {@link #M} (a base of {@code a} against a base of {@code b},
 * identical or not), {@link #D} (a base of {@code a} with nothing in {@code b}) or {@link #I} (a base of {@code b}
 * with nothing in {@code a}). Indels are normalized to their rightmost (3'-most) equivalent position.
 *
 * <p>Scoring (costs, minimized): identical bases 0, any other pair 4 ({@code N} against a base is a mismatch, not
 * a wildcard; {@code N} against {@code N} is identical); a gap costs 6 to open plus 1 per base, but a gap base
 * opposite an {@code N} costs only 1 and opens for 1, so placeholder {@code N}s become indels instead of shifting
 * real bases. Bases compare case-insensitively for scoring; the edit script itself stays exact.
 */
public final class Align {
    public static final byte M = 0, I = 1, D = 2;

    static final int MISMATCH = 4, OPEN = 6, EXTEND = 1, OPEN_N = 1, EXTEND_N = 1;
    private static final int INF = Integer.MAX_VALUE / 4;
    /** Above this many cells, {@link #global} switches to a band around the length difference. */
    private static final long FULL_LIMIT = 16_000_000L;
    private static final int MIN_MARGIN = 32;

    private Align() {}

    /** An edit script with the cost of the alignment it describes. */
    public record Result(byte[] ops, int cost) {
        /** Number of identical columns (exact comparison). */
        public int matches(CharSequence a, CharSequence b) {
            int i = 0, j = 0, n = 0;
            for (byte op : ops) {
                if (op == M) { if (a.charAt(i) == b.charAt(j)) n++; i++; j++; }
                else if (op == D) i++;
                else j++;
            }
            return n;
        }
    }

    /** Edit script turning {@code a} into {@code b}; exact for small inputs, banded for very large ones. */
    public static byte[] global(CharSequence a, CharSequence b) {
        return align(a, b).ops;
    }

    /** As {@link #global} but with the cost. */
    public static Result align(CharSequence a, CharSequence b) {
        int n = a.length(), m = b.length();
        if ((long) (n + 1) * (m + 1) <= FULL_LIMIT) return run(a, b, -n, m, false);
        return bandedResult(a, b);
    }

    /** Banded edit script for long, similar sequences such as two whole mitogenomes. */
    public static byte[] banded(CharSequence a, CharSequence b) {
        return bandedResult(a, b).ops;
    }

    /**
     * Banded alignment: diagonals {@code j - i} from the length difference widened by a margin on both sides. If
     * the optimal path touches the band edge, the margin is doubled and the alignment repeated.
     */
    public static Result bandedResult(CharSequence a, CharSequence b) {
        int n = a.length(), m = b.length();
        int margin = Math.max(MIN_MARGIN, (Math.max(n, m) >> 8));
        while (true) {
            int lo = Math.min(0, m - n) - margin, hi = Math.max(0, m - n) + margin;
            boolean full = lo <= -n && hi >= m;
            Result r = run(a, b, Math.max(lo, -n), Math.min(hi, m), !full);
            if (r != null) return r;
            margin *= 2;
        }
    }

    // ------------------------------------------------------------------ dynamic programming

    private static int sub(char x, char y) {
        if (x == y) return 0;
        return Character.toUpperCase(x) == Character.toUpperCase(y) ? 0 : MISMATCH;
    }

    private static boolean isN(char c) { return c == 'N' || c == 'n'; }

    private static int open(char c) { return isN(c) ? OPEN_N + EXTEND_N : OPEN + EXTEND; }

    private static int ext(char c) { return isN(c) ? EXTEND_N : EXTEND; }

    /**
     * Gotoh alignment restricted to diagonals {@code dLo <= j - i <= dHi}. Returns null when {@code checkEdge} is set
     * and the traceback runs along a band edge that is not a matrix edge (the caller then widens the band).
     */
    private static Result run(CharSequence a, CharSequence b, int dLo, int dHi, boolean checkEdge) {
        int n = a.length(), m = b.length();
        char[] x = new char[n], y = new char[m];
        for (int i = 0; i < n; i++) x[i] = a.charAt(i);
        for (int j = 0; j < m; j++) y[j] = b.charAt(j);

        // row i covers j in [rowLo(i), rowHi(i)]
        long[] rowOff = new long[n + 2];
        for (int i = 0; i <= n; i++) {
            int lo = Math.max(0, i + dLo), hi = Math.min(m, i + dHi);
            rowOff[i + 1] = rowOff[i] + Math.max(0, hi - lo + 1);
        }
        if (rowOff[n + 1] > Integer.MAX_VALUE - 16) throw new IllegalArgumentException("alignment too large");
        // traceback per cell: bits 0-1 predecessor of H, bits 2-3 of D, bits 4-5 of I (0 = H, 1 = D, 2 = I)
        byte[] tb = new byte[(int) rowOff[n + 1]];

        int[] hP = new int[m + 1], dP = new int[m + 1], iP = new int[m + 1];
        int[] hC = new int[m + 1], dC = new int[m + 1], iC = new int[m + 1];
        java.util.Arrays.fill(hP, INF);
        java.util.Arrays.fill(dP, INF);
        java.util.Arrays.fill(iP, INF);
        // row 0
        {
            int hi0 = Math.min(m, dHi);
            hP[0] = 0;
            int cost = 0;
            for (int j = 1; j <= hi0; j++) {
                cost += j == 1 ? open(y[0]) : ext(y[j - 1]);
                iP[j] = cost;
                tb[(int) rowOff[0] + j] = (byte) ((j == 1 ? 0 : 2) << 4);
            }
        }
        int prevLo = 0, prevHi = Math.min(m, dHi);
        for (int i = 1; i <= n; i++) {
            int lo = Math.max(0, i + dLo), hi = Math.min(m, i + dHi);
            int base = (int) rowOff[i] - lo;
            char xi = x[i - 1];
            int openX = open(xi), extX = ext(xi);
            // clear current row just outside the band
            if (lo > 0) { hC[lo - 1] = INF; dC[lo - 1] = INF; iC[lo - 1] = INF; }
            for (int j = lo; j <= hi; j++) {
                int bits = 0;
                // H: diagonal
                int h = INF;
                if (j > 0 && j - 1 >= prevLo && j - 1 <= prevHi) {
                    int ph = hP[j - 1], pd = dP[j - 1], pi = iP[j - 1];
                    int best = ph, from = 0;
                    if (pd < best) { best = pd; from = 1; }
                    if (pi < best) { best = pi; from = 2; }
                    if (best < INF) { h = best + sub(xi, y[j - 1]); bits |= from; }
                }
                // D: a[i-1] against a gap, from row i-1 same j
                int d = INF;
                if (j >= prevLo && j <= prevHi) {
                    int ph = hP[j], pd = dP[j], pi = iP[j];
                    int best = pd == INF ? INF : pd + extX, from = 1;
                    if (ph < INF && ph + openX <= best) { best = ph + openX; from = 0; }
                    if (pi < INF && pi + openX < best) { best = pi + openX; from = 2; }
                    d = best;
                    bits |= from << 2;
                }
                // I: b[j-1] against a gap, from row i, j-1
                int ins = INF;
                if (j > lo) {
                    char yj = y[j - 1];
                    int ch = hC[j - 1], cd = dC[j - 1], ci = iC[j - 1];
                    int best = ci == INF ? INF : ci + ext(yj), from = 2;
                    int op = open(yj);
                    if (ch < INF && ch + op <= best) { best = ch + op; from = 0; }
                    if (cd < INF && cd + op < best) { best = cd + op; from = 1; }
                    ins = best;
                    bits |= from << 4;
                }
                hC[j] = h; dC[j] = d; iC[j] = ins;
                tb[base + j] = (byte) bits;
            }
            if (hi < m) { hC[hi + 1] = INF; dC[hi + 1] = INF; iC[hi + 1] = INF; }
            int[] t;
            t = hP; hP = hC; hC = t;
            t = dP; dP = dC; dC = t;
            t = iP; iP = iC; iC = t;
            // reset stale entries of the new current row in the previous band range
            for (int j = prevLo; j <= prevHi; j++) { hC[j] = INF; dC[j] = INF; iC[j] = INF; }
            prevLo = lo;
            prevHi = hi;
        }
        if (m < prevLo || m > prevHi) throw new IllegalStateException("band does not reach the end cell");
        int state, cost;
        {
            int h = hP[m], d = dP[m], ins = iP[m];
            state = 0; cost = h;
            if (d < cost) { cost = d; state = 1; }
            if (ins < cost) { cost = ins; state = 2; }
        }
        // traceback
        byte[] ops = new byte[n + m];
        int k = ops.length, i = n, j = m;
        while (i > 0 || j > 0) {
            if (checkEdge && ((j - i == dLo && dLo > -n) || (j - i == dHi && dHi < m))) return null;
            int bits = tb[(int) rowOff[i] + j - Math.max(0, i + dLo)];
            if (state == 0) {
                ops[--k] = M;
                state = bits & 3;
                i--; j--;
            } else if (state == 1) {
                ops[--k] = D;
                state = (bits >> 2) & 3;
                i--;
            } else {
                ops[--k] = I;
                state = (bits >> 4) & 3;
                j--;
            }
        }
        byte[] out = java.util.Arrays.copyOfRange(ops, k, ops.length);
        normalize(a, b, out);
        return new Result(out, cost);
    }

    // ------------------------------------------------------------------ normalization

    /**
     * Moves every indel of an edit script to its rightmost equivalent position (in place). A run of gap columns
     * moves right past identical match columns while the base leaving the run equals the base entering it, merging
     * with an adjacent gap run of the same kind. The script still turns {@code a} into {@code b}.
     */
    public static void normalize(CharSequence a, CharSequence b, byte[] ops) {
        normalize(a, b, ops, ops.length);
    }

    public static void normalize(CharSequence a, CharSequence b, byte[] ops, int len) {
        int c = 0, i = 0, j = 0;
        while (c < len) {
            byte op = ops[c];
            if (op == M) { c++; i++; j++; continue; }
            int run = 1;
            while (c + run < len && ops[c + run] == op) run++;
            while (true) {
                int e = c + run;
                if (e >= len) break;
                if (ops[e] == op) { // merged with the next run of the same kind
                    while (c + run < len && ops[c + run] == op) run++;
                    continue;
                }
                if (ops[e] != M) break;
                boolean ok;
                if (op == D) ok = a.charAt(i + run) == b.charAt(j) && a.charAt(i) == a.charAt(i + run);
                else ok = a.charAt(i) == b.charAt(j + run) && b.charAt(j) == b.charAt(j + run);
                if (!ok) break;
                ops[c] = M;
                ops[e] = op;
                c++; i++; j++;
            }
            if (op == D) i += run; else j += run;
            c += run;
        }
    }

    /** Checks that an edit script is consistent with the lengths of {@code a} and {@code b}. */
    public static boolean valid(byte[] ops, int n, int m) {
        int i = 0, j = 0;
        for (byte op : ops) {
            if (op == M) { i++; j++; } else if (op == D) i++; else if (op == I) j++; else return false;
        }
        return i == n && j == m;
    }
}

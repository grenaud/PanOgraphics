package panographics.model;

import java.util.Arrays;

/**
 * One read as an aligner wrote it, before it is placed on a pangenome. It is either a walk through the graph (GAM,
 * GAF) or a stretch of one named genome (SAM, BAM, or GAF with a named path); {@link ReadSet} turns both into
 * positions along the backbone.
 *
 * <p>Differences from the graph (or the named genome) are kept as a list of edits in the coordinates of the
 * alignment: positions along the concatenated walk for a graph alignment, along the genome for a linear one.
 */
public final class ReadAln {
    /** A substituted base; {@code base} is the read's base. */
    public static final byte SUB = 0;
    /** Bases in the read but not in the graph, inserted before {@code pos}. */
    public static final byte INS = 1;
    /** Bases of the graph that the read skips, starting at {@code pos}. */
    public static final byte DEL = 2;
    /** Read bases that were left unaligned at either end (soft clips); {@code pos} is the alignment's start or end. */
    public static final byte CLIP = 3;

    public String name = "";
    public int readLength;
    /** Mapping quality, or -1 if unknown. */
    public int mapq = -1;
    public int score = Integer.MIN_VALUE;
    public float identity = Float.NaN;
    /** The read was reverse-complemented to align (SAM flag 16, GAF strand '-'). */
    public boolean reverse;
    public boolean unmapped;

    // graph form
    /** Handles of the walk ({@code 2 * node + reverse}), or null for a linear alignment. */
    public int[] path;
    /** Aligned stretch of the concatenated walk, {@code [pathStart, pathEnd)}. */
    public int pathStart, pathEnd;

    // linear form
    /** Name of the genome the read was aligned to (SAM, BAM), or null for a graph alignment. */
    public String ref;
    public long refPos;
    /** CIGAR as in BAM: {@code len << 4 | op} with ops {@code MIDNSHP=X} numbered 0..8. */
    public int[] cigar;
    /** Read bases (for finding mismatches when the file does not list them), or null. */
    public byte[] seq;

    // differences
    int nd;
    int[] dPos = new int[4], dLen = new int[4];
    byte[] dKind = new byte[4], dBase = new byte[4];

    public void diff(byte kind, int pos, int len, byte base) {
        if (nd == dPos.length) {
            int n = nd * 2;
            dPos = Arrays.copyOf(dPos, n);
            dLen = Arrays.copyOf(dLen, n);
            dKind = Arrays.copyOf(dKind, n);
            dBase = Arrays.copyOf(dBase, n);
        }
        dPos[nd] = pos;
        dLen[nd] = len;
        dKind[nd] = kind;
        dBase[nd] = base;
        nd++;
    }

    public int diffCount() { return nd; }

    public byte diffKind(int i) { return dKind[i]; }

    public int diffPos(int i) { return dPos[i]; }

    public int diffLen(int i) { return dLen[i]; }

    public byte diffBase(int i) { return dBase[i]; }

    public void clearDiffs() { nd = 0; }

    /**
     * Turns a graph alignment around so that it reads in the other direction along the graph: the walk is reversed
     * and every handle flipped, and the edits are moved to match. {@code total} is the summed length of the walk.
     */
    void flip(int total) {
        int n = path.length;
        int[] p = new int[n];
        for (int i = 0; i < n; i++) p[i] = path[n - 1 - i] ^ 1;
        path = p;
        int s = pathStart;
        pathStart = total - pathEnd;
        pathEnd = total - s;
        for (int i = 0; i < nd; i++) {
            switch (dKind[i]) {
                case SUB: dPos[i] = total - 1 - dPos[i]; dBase[i] = complement(dBase[i]); break;
                case DEL: dPos[i] = total - (dPos[i] + dLen[i]); break;
                default: dPos[i] = total - dPos[i]; break; // INS before pos -> before the mirrored pos; CLIP at an end
            }
        }
        // keep edits in walk order
        Integer[] order = new Integer[nd];
        for (int i = 0; i < nd; i++) order[i] = i;
        Arrays.sort(order, (a, b) -> Integer.compare(dPos[a], dPos[b]));
        int[] np = new int[nd], nl = new int[nd];
        byte[] nk = new byte[nd], nb = new byte[nd];
        for (int i = 0; i < nd; i++) {
            int o = order[i];
            np[i] = dPos[o];
            nl[i] = dLen[o];
            nk[i] = dKind[o];
            nb[i] = dBase[o];
        }
        System.arraycopy(np, 0, dPos, 0, nd);
        System.arraycopy(nl, 0, dLen, 0, nd);
        System.arraycopy(nk, 0, dKind, 0, nd);
        System.arraycopy(nb, 0, dBase, 0, nd);
        reverse = !reverse;
    }

    static byte complement(byte b) {
        switch (b) {
            case 'A': return 'T';
            case 'C': return 'G';
            case 'G': return 'C';
            case 'T': return 'A';
            case 'a': return 't';
            case 'c': return 'g';
            case 'g': return 'c';
            case 't': return 'a';
            default: return b;
        }
    }
}

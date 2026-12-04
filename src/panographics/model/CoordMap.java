package panographics.model;

/**
 * Maps backbone positions to a reference numbering such as rCRS.
 *
 * <p>Every backbone base gets a <b>key</b> {@code (refPos, insIndex)}: {@code refPos} is the 1-based number of the
 * last reference base at or before it in the alignment (0 before the first one; reference bases deleted in the
 * backbone count too), {@code insIndex} is 0 if the base is aligned to that reference base and {@code k} if it is
 * the {@code k}-th backbone base inserted after it. Keys strictly increase along the backbone, so the label
 * {@code "263"} or {@code "315.1"} identifies one backbone base.
 */
public final class CoordMap {
    private final String name;
    private final int refLen;
    private final double identity;
    /** Packed key per backbone position: {@code refPos << 32 | insIndex}. */
    private final long[] key;

    private CoordMap(String name, int refLen, double identity, long[] key) {
        this.name = name;
        this.refLen = refLen;
        this.identity = identity;
        this.key = key;
    }

    /**
     * Aligns the backbone to the reference (banded, whole genome). Returns null if the two are too divergent:
     * lengths differing by more than 10% or identity (identical columns over the longer length) below 0.9.
     */
    public static CoordMap align(String backbone, String reference, String referenceName) {
        int n = backbone.length(), m = reference.length();
        if (n == 0 || m == 0) return null;
        if (Math.abs(n - m) > 0.1 * Math.max(n, m)) return null;
        Align.Result r = Align.bandedResult(backbone, reference);
        double identity = r.matches(backbone, reference) / (double) Math.max(n, m);
        if (identity < 0.9) return null;
        return fromOps(r.ops(), n, m, referenceName, identity);
    }

    /** Builds a map from an edit script turning the backbone ({@code n} bases) into the reference. */
    static CoordMap fromOps(byte[] ops, int n, int m, String name, double identity) {
        long[] key = new long[n];
        int i = 0, ref = 0, ins = 0;
        for (byte op : ops) {
            if (op == Align.M) { ref++; ins = 0; key[i++] = pack(ref, 0); }
            else if (op == Align.D) key[i++] = pack(ref, ++ins); // backbone base without a reference base
            else { ref++; ins = 0; }                              // reference base absent from the backbone
        }
        if (i != n || ref != m) throw new IllegalStateException("edit script does not match the sequences");
        return new CoordMap(name, m, identity, key);
    }

    private static long pack(long refPos, long insIndex) { return refPos << 32 | insIndex; }

    public String name() { return name; }

    /** Identical columns over the longer of the two lengths. */
    public double identity() { return identity; }

    public int referenceLength() { return refLen; }

    public int backboneLength() { return key.length; }

    /** Display label, e.g. {@code "263"} or {@code "315.1"}. Positions past either end are extrapolated. */
    public String label(long backbonePos) {
        int r = refPos(backbonePos), k = insIndex(backbonePos);
        return k == 0 ? Integer.toString(r) : r + "." + k;
    }

    public int refPos(long backbonePos) {
        if (backbonePos < 0) return 0;
        if (backbonePos >= key.length) return refLen;
        return (int) (key[(int) backbonePos] >>> 32);
    }

    public int insIndex(long backbonePos) {
        if (backbonePos < 0) return 0;
        if (backbonePos >= key.length) {
            long last = key.length == 0 ? 0 : key[key.length - 1];
            int base = (last >>> 32) == refLen ? (int) last : 0;
            return base + (int) (backbonePos - key.length + 1);
        }
        return (int) key[(int) backbonePos];
    }

    /** Backbone position labeled {@code refPos.insIndex}, or -1 if no backbone base has that label. */
    public long toBackbone(int refPos, int insIndex) {
        if (refPos < 0 || insIndex < 0) return -1;
        int p = java.util.Arrays.binarySearch(key, pack(refPos, insIndex));
        return p >= 0 ? p : -1;
    }

    /**
     * Backbone position {@code p} such that a new insertion labeled {@code refPos.(insIndex+1)} belongs between
     * {@code p} and {@code p + 1}: the last backbone base whose label is at or before {@code refPos.insIndex}
     * (-1 if none).
     */
    public long junctionAfter(int refPos, int insIndex) {
        if (refPos < 0) return -1;
        long k = pack(refPos, Math.max(0, insIndex));
        int p = java.util.Arrays.binarySearch(key, k);
        if (p >= 0) return p;
        return -p - 2;
    }
}

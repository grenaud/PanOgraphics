package panographics.model;

/**
 * One difference from the backbone, in backbone coordinates (0-based).
 * SUB replaces the base at {@code pos} with {@code bases} (one base); DEL removes the base at {@code pos};
 * INS inserts {@code bases} between backbone positions {@code pos} and {@code pos + 1} ({@code pos} may be -1).
 */
public record Mut(Kind kind, long pos, String bases) implements Comparable<Mut> {
    public enum Kind { SUB, DEL, INS }

    /** Junction or base this mutation sits on, for sorting: bases at x sort as 2x+1, the junction after x as 2x+2. */
    public long sortKey() { return kind == Kind.INS ? 2 * pos + 2 : 2 * pos + 1; }

    @Override public int compareTo(Mut o) { return Long.compare(sortKey(), o.sortKey()); }
}

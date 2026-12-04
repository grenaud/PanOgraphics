package panographics.model;

/** One way through a {@link Site}: an immutable node walk, its spelled sequence and how many haplotypes carry it. */
public final class Allele {
    public final int[] walk;
    public final String seq;
    /** Number of haplotypes carrying this allele; kept current by the model. */
    int count;

    public Allele(int[] walk, String seq) {
        this.walk = walk;
        this.seq = seq;
    }

    public int count() { return count; }

    public int length() { return seq.length(); }
}

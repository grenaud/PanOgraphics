package panographics.model;

/** One haplotype path of the pangenome (one genome). */
public final class Haplotype {
    String name;
    /** False if the path could not be split cleanly into backbone + site alleles when it was read. */
    boolean complete = true;

    public Haplotype(String name) { this.name = name; }

    public String name() { return name; }

    public boolean complete() { return complete; }

    @Override public String toString() { return name; }
}

package panographics.io;

/** Structured GBWT path name: sample, contig, haplotype (phase) and fragment offset. */
public record PathName(String sample, String contig, int phase, int fragment) {
    /** Reference samples written by vg for generic paths use this sample name. */
    public static final String GENERIC_SAMPLE = "_gbwt_ref";

    public boolean isGeneric() {
        return GENERIC_SAMPLE.equals(sample);
    }

    /** Conventional PanSN-like display name: {@code sample#phase#contig[@fragment]}; generic paths show the contig only. */
    @Override
    public String toString() {
        if (isGeneric()) return contig;
        return sample + "#" + phase + "#" + contig + (fragment != 0 ? "@" + fragment : "");
    }
}

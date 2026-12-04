package panographics.model;

import java.util.ArrayList;
import java.util.List;

/**
 * A variable region of the pangenome: the stretch of backbone strictly between anchor nodes {@code a} and
 * {@code b} (indexes into the backbone; {@code -1} and {@code backboneLength} are virtual anchors at the ends),
 * the alleles seen there, and which allele each haplotype carries.
 */
public final class Site {
    public static final int MISSING = -1;
    /** Code of a haplotype that left the backbone for good at an earlier {@link #tail() tail} site. */
    public static final int SKIPPED = -2;
    static final byte MISSING_BYTE = (byte) 0xff, SKIPPED_BYTE = (byte) 0xfe;
    public static final int MAX_ALLELES = 254;

    final int a, b;
    /**
     * A tail site holds haplotypes that leave the backbone after anchor {@code a} and never come back. Its allele 0
     * ("stay") is the backbone suffix and means "continue along the backbone"; carriers of any other allele end
     * with that allele and are {@link #SKIPPED} at every later site.
     */
    final boolean tail;
    final List<Allele> alleles;
    /** Allele index per haplotype, {@code (byte) 0xff} for missing. Capacity may exceed the haplotype count. */
    byte[] code;
    /** Index of the allele that spells the backbone. */
    int ref;
    int flags;

    public static final int FLAG_COMPLEX = 1;

    Site(int a, int b, List<Allele> alleles, byte[] code, int ref, boolean tail) {
        this.a = a;
        this.b = b;
        this.tail = tail;
        this.alleles = alleles;
        this.code = code;
        this.ref = ref;
    }

    public int a() { return a; }

    public int b() { return b; }

    public boolean tail() { return tail; }

    public int alleleCount() { return alleles.size(); }

    public Allele allele(int i) { return alleles.get(i); }

    public List<Allele> alleles() { return java.util.Collections.unmodifiableList(alleles); }

    public int ref() { return ref; }

    public Allele refAllele() { return alleles.get(ref); }

    public int flags() { return flags; }

    /** Allele index carried by haplotype {@code h}, or {@link #MISSING} or {@link #SKIPPED}. */
    public int code(int h) {
        int c = code[h] & 0xff;
        return c == 0xff ? MISSING : c == 0xfe ? SKIPPED : c;
    }

    /** Number of distinct alleles with at least one carrier. */
    public int usedAlleles() {
        int n = 0;
        for (Allele al : alleles) if (al.count > 0) n++;
        return n;
    }

    /** Haplotypes that carry allele {@code i}. */
    public List<Integer> carriers(int i, int hapCount) {
        List<Integer> out = new ArrayList<>();
        for (int h = 0; h < hapCount; h++) if ((code[h] & 0xff) == i) out.add(h);
        return out;
    }

    /** Finds an allele spelling {@code seq}, preferring the most carried one; -1 if none. */
    public int findBySequence(String seq) {
        int best = -1;
        for (int i = 0; i < alleles.size(); i++) {
            Allele al = alleles.get(i);
            if (al.seq.equals(seq) && (best < 0 || al.count > alleles.get(best).count || i == ref)) {
                best = i;
                if (i == ref) break;
            }
        }
        return best;
    }
}

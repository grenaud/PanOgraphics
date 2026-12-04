package panographics.ui;

import panographics.model.Notation;
import panographics.model.Pangenome;

/** HaploGrep's HSD format: {@code SampleID  Range  Haplogroup  Polymorphisms...}, tab-separated. */
final class Hsd {
    private Hsd() {}

    static String write(Pangenome p, int[] haps) {
        StringBuilder sb = new StringBuilder("SampleID\tRange\tHaplogroup\tPolymorphisms\n");
        String range = p.coords() != null ? "1-" + p.coords().referenceLength() + ";" : "1-" + p.length() + ";";
        for (int h : haps) {
            sb.append(p.hap(h).name().replaceAll("\\s+", "_")).append('\t').append(range).append("\t?");
            for (Notation.Token t : Notation.describe(p, h)) {
                if (t.nOnly()) continue; // placeholders of the graph, not variants
                for (String part : t.text().split(" ")) sb.append('\t').append(part);
            }
            sb.append('\n');
        }
        return sb.toString();
    }
}

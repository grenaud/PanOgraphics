package panographics.ui;

import panographics.model.CoordMap;
import panographics.model.Pangenome;

import java.awt.Color;
import java.util.ArrayList;
import java.util.List;

/**
 * Human mitochondrial genome annotation on rCRS (GenBank NC_012920.1) coordinates, mapped onto the backbone when
 * the numbering is rCRS.
 */
final class Genes {
    enum Kind { CONTROL, RRNA, TRNA, PROTEIN }

    /** A feature on the reference, 1-based inclusive; {@code minus} for the light (L) strand. */
    record Feature(String name, int start, int end, Kind kind, boolean minus) {}

    /** A feature mapped onto backbone positions [from, to). */
    record Placed(Feature f, long from, long to) {}

    static final List<Feature> RCRS = List.of(
            new Feature("D-loop", 16024, 16569, Kind.CONTROL, false),
            new Feature("D-loop", 1, 576, Kind.CONTROL, false),
            new Feature("F", 577, 647, Kind.TRNA, false),
            new Feature("12S rRNA", 648, 1601, Kind.RRNA, false),
            new Feature("V", 1602, 1670, Kind.TRNA, false),
            new Feature("16S rRNA", 1671, 3229, Kind.RRNA, false),
            new Feature("L1", 3230, 3304, Kind.TRNA, false),
            new Feature("ND1", 3307, 4262, Kind.PROTEIN, false),
            new Feature("I", 4263, 4331, Kind.TRNA, false),
            new Feature("Q", 4329, 4400, Kind.TRNA, true),
            new Feature("M", 4402, 4469, Kind.TRNA, false),
            new Feature("ND2", 4470, 5511, Kind.PROTEIN, false),
            new Feature("W", 5512, 5579, Kind.TRNA, false),
            new Feature("A", 5587, 5655, Kind.TRNA, true),
            new Feature("N", 5657, 5729, Kind.TRNA, true),
            new Feature("C", 5761, 5826, Kind.TRNA, true),
            new Feature("Y", 5826, 5891, Kind.TRNA, true),
            new Feature("COX1", 5904, 7445, Kind.PROTEIN, false),
            new Feature("S1", 7446, 7514, Kind.TRNA, true),
            new Feature("D", 7518, 7585, Kind.TRNA, false),
            new Feature("COX2", 7586, 8269, Kind.PROTEIN, false),
            new Feature("K", 8295, 8364, Kind.TRNA, false),
            new Feature("ATP8", 8366, 8572, Kind.PROTEIN, false),
            new Feature("ATP6", 8527, 9207, Kind.PROTEIN, false),
            new Feature("COX3", 9207, 9990, Kind.PROTEIN, false),
            new Feature("G", 9991, 10058, Kind.TRNA, false),
            new Feature("ND3", 10059, 10404, Kind.PROTEIN, false),
            new Feature("R", 10405, 10469, Kind.TRNA, false),
            new Feature("ND4L", 10470, 10766, Kind.PROTEIN, false),
            new Feature("ND4", 10760, 12137, Kind.PROTEIN, false),
            new Feature("H", 12138, 12206, Kind.TRNA, false),
            new Feature("S2", 12207, 12265, Kind.TRNA, false),
            new Feature("L2", 12266, 12336, Kind.TRNA, false),
            new Feature("ND5", 12337, 14148, Kind.PROTEIN, false),
            new Feature("ND6", 14149, 14673, Kind.PROTEIN, true),
            new Feature("E", 14674, 14742, Kind.TRNA, true),
            new Feature("CYTB", 14747, 15887, Kind.PROTEIN, false),
            new Feature("T", 15888, 15953, Kind.TRNA, false),
            new Feature("P", 15956, 16023, Kind.TRNA, true));

    static Color color(Feature f) {
        switch (f.kind()) {
            case CONTROL: return new Color(0xB8B2D6);
            case RRNA: return new Color(0x58B4AE);
            case TRNA: return new Color(0x9A94B8);
            default:
                switch (f.name()) {
                    case "ND1": case "ND2": case "ND3": case "ND4": case "ND4L": case "ND5": case "ND6":
                        return new Color(0xF4A261);
                    case "COX1": case "COX2": case "COX3": return new Color(0xFF6B9A);
                    case "ATP6": case "ATP8": return new Color(0xFFD166);
                    default: return new Color(0x9D8CFF);
                }
        }
    }

    /** Features placed on the backbone, or an empty list when the numbering is not rCRS. */
    static List<Placed> place(Pangenome pg) {
        List<Placed> out = new ArrayList<>();
        CoordMap c = pg.coords();
        if (c == null || c.referenceLength() != 16569) return out;
        for (Feature f : RCRS) {
            long a = toBackbone(c, f.start(), true), b = toBackbone(c, f.end(), false);
            if (a < 0 || b < 0 || b < a) continue;
            out.add(new Placed(f, a, b + 1));
        }
        return out;
    }

    /** Backbone position of a reference base, moving inward when that base is deleted in the backbone. */
    private static long toBackbone(CoordMap c, int ref, boolean forward) {
        for (int i = 0; i < 50; i++) {
            int r = forward ? ref + i : ref - i;
            if (r < 1 || r > c.referenceLength()) break;
            long p = c.toBackbone(r, 0);
            if (p >= 0) return p;
        }
        return -1;
    }

    /** Name of the feature at backbone position {@code pos}, preferring genes over tRNAs. */
    static String at(List<Placed> placed, long pos) {
        String best = null;
        for (Placed p : placed) if (pos >= p.from() && pos < p.to()) {
            if (best == null || p.f().kind() != Kind.TRNA) best = p.f().kind() == Kind.TRNA ? "tRNA-" + p.f().name() : p.f().name();
        }
        return best;
    }
}

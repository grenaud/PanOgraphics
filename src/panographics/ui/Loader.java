package panographics.ui;

import panographics.io.Fasta;
import panographics.io.GbzSource;
import panographics.io.GfaSource;
import panographics.model.*;

import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.DirectoryStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.function.Consumer;

/**
 * Opens a pangenome (GBZ or GFA) and the files that usually travel with it: a Newick tree and bedGraph tracks in
 * the same folder. Human mitogenomes get rCRS numbering automatically.
 */
public final class Loader {
    private Loader() {}

    /**
     * What was opened. {@code pieces} is null for an ordinary graph; for a graph made of separate pieces (one per
     * taxon in euka's database, say) it lists them, and {@code pg} is the piece numbered {@code piece}.
     */
    public record Result(Pangenome pg, List<Track> tracks, List<String> notes, Pieces pieces, int piece) {}

    /** The separate pieces of a graph, and what is needed to open any of them later. */
    public static final class Pieces {
        final Path file;
        final GraphSource src;
        final List<Components.Part> parts;
        final List<String> names;

        Pieces(Path file, GraphSource src, List<Components.Part> parts, List<String> names) {
            this.file = file;
            this.src = src;
            this.parts = parts;
            this.names = names;
        }

        public int size() { return parts.size(); }

        public String name(int i) { return names.get(i); }

        public int genomes(int i) { return parts.get(i).paths().length; }

        /** How many of these nodes lie in each piece (by the pieces' node ranges). */
        public int[] countByPiece(int[] nodes) {
            int[] out = new int[parts.size()];
            Integer[] order = new Integer[parts.size()];
            for (int i = 0; i < order.length; i++) order[i] = i;
            java.util.Arrays.sort(order, (a, b) -> Integer.compare(parts.get(a).minNode(), parts.get(b).minNode()));
            int[] lo = new int[order.length];
            for (int i = 0; i < order.length; i++) lo[i] = parts.get(order[i]).minNode();
            for (int id : nodes) {
                int j = java.util.Arrays.binarySearch(lo, id);
                if (j < 0) j = -j - 2;
                // ranges can overlap: look back for one that holds the node (all of them if need be)
                boolean found = false;
                for (int t = j; t >= 0 && !found; t--) {
                    Components.Part p = parts.get(order[t]);
                    if (id >= p.minNode() && id <= p.maxNode()) { out[order[t]]++; found = true; }
                }
            }
            return out;
        }

        /** Index of the piece called {@code name}, or holding a path called {@code name}; -1 if none. */
        public int indexOf(String name) {
            for (int i = 0; i < names.size(); i++) if (names.get(i).equalsIgnoreCase(name)) return i;
            for (int i = 0; i < parts.size(); i++) for (int p : parts.get(i).paths()) if (src.pathName(p).equals(name)) return i;
            return -1;
        }
    }

    /** Reads aligned reads (GAM, GAF, BAM or SAM) and places them on {@code pg}. */
    public static ReadSet loadReads(Pangenome pg, Path file, Consumer<String> log) throws IOException {
        log.accept("reading reads from " + file.getFileName() + "…");
        ReadSet.Builder b = new ReadSet.Builder(pg, file.getFileName().toString());
        panographics.io.ReadFiles.Summary sum;
        try {
            sum = panographics.io.ReadFiles.read(file, b::nodeLength, b::add, log);
        } catch (IllegalStateException | NumberFormatException | IndexOutOfBoundsException e) {
            throw new IOException(file.getFileName() + " could not be read: " + e.getMessage(), e);
        }
        if (sum.records() == 0) throw new IOException(file.getFileName() + " holds no alignments");
        ReadSet rs = b.finish();
        if (rs.size() == 0 && rs.elsewhere == 0) {
            String why = b.unknownRefs.isEmpty() ? "none of them could be placed on this graph"
                    : "they were aligned to " + String.join(", ", b.unknownRefs.keySet()) + ", which is not a genome of this graph";
            throw new IOException(String.format("%s: %,d alignments, but %s", file.getFileName(), sum.records(), why));
        }
        log.accept(sum.format() + ": " + rs.describe());
        return rs;
    }

    public static GraphSource open(Path file) throws IOException {
        byte[] head = new byte[4];
        try (InputStream in = Files.newInputStream(file)) {
            int n = in.read(head);
            if (n == 4 && head[0] == 'G' && head[1] == 'B' && head[2] == 'Z' && head[3] == ' ') return new GbzSource(file);
        }
        return new GfaSource(file);
    }

    public static Result load(Path file, String backbone, Consumer<String> log) throws IOException {
        return load(file, backbone, null, log);
    }

    /**
     * Opens {@code file}. For a graph of separate pieces, {@code piece} (a piece name or the name of one of its
     * paths) says which one to show first; by default the piece holding {@code backbone}, else the first.
     */
    public static Result load(Path file, String backbone, String piece, Consumer<String> log) throws IOException {
        log.accept("reading " + file.getFileName() + "…");
        GraphSource raw = open(file);
        if (raw.pathCount() == 0) throw new IOException(file.getFileName() + " has no paths (haplotypes); there is nothing to show");
        GraphSource src = CircularSource.of(raw);
        if (piece == null) {
            int bb = backbone != null ? pathIndex(src, backbone) : SiteBuilder.chooseBackbone(src);
            try {
                log.accept("splitting " + src.pathCount() + " paths into sites along " + src.pathName(bb) + "…");
                Pangenome pg = SiteBuilder.build(src, bb, log, true);
                pg.setSource(src.describe());
                return finish(file, pg, null, -1);
            } catch (SiteBuilder.Detached d) {
                log.accept(d.paths + " paths never meet " + src.pathName(bb) + "; looking for separate pieces…");
            }
        }
        List<Components.Part> parts = Components.find(raw, log);
        if (parts.size() == 1) { // one piece after all, joined through other paths: show it as before
            int bb = backbone != null ? pathIndex(src, backbone) : SiteBuilder.chooseBackbone(src);
            Pangenome pg = SiteBuilder.build(src, bb, log, false);
            pg.setSource(src.describe());
            return finish(file, pg, null, -1);
        }
        List<String> names = pieceNames(file, raw, parts);
        Integer[] order = new Integer[parts.size()];
        for (int i = 0; i < order.length; i++) order[i] = i;
        java.util.Arrays.sort(order, (x, y) -> String.CASE_INSENSITIVE_ORDER.compare(names.get(x), names.get(y)));
        List<Components.Part> sortedParts = new ArrayList<>();
        List<String> sortedNames = new ArrayList<>();
        for (int i : order) {
            sortedParts.add(parts.get(i));
            sortedNames.add(names.get(i));
        }
        Pieces pieces = new Pieces(file, raw, sortedParts, sortedNames);
        int idx = 0;
        String want = piece != null ? piece : backbone;
        if (want != null) {
            idx = pieces.indexOf(want);
            if (idx < 0) throw new IOException("no piece and no path called " + want);
        }
        return openPiece(pieces, idx, backbone, log);
    }

    /** Builds one piece of a graph of separate pieces (off the event thread: it reads the piece's paths). */
    public static Result openPiece(Pieces pieces, int idx, String backbone, Consumer<String> log) throws IOException {
        Components.Part part = pieces.parts.get(idx);
        log.accept("opening " + pieces.name(idx) + " (" + part.paths().length + " genomes)…");
        SubSource sub = new SubSource(pieces.src, part.paths(), pieces.name(idx));
        int bb = -1;
        if (backbone != null) for (int p = 0; p < sub.pathCount(); p++) if (sub.pathName(p).equals(backbone)) bb = p;
        if (bb < 0) bb = SiteBuilder.chooseBackbone(sub);
        Pangenome pg = SiteBuilder.build(sub, bb, log, false);
        pg.setSource(sub.describe());
        return finish(pieces.file, pg, pieces, idx);
    }

    private static int pathIndex(GraphSource src, String name) throws IOException {
        for (int p = 0; p < src.pathCount(); p++) if (src.pathName(p).equals(name)) return p;
        throw new IOException("there is no path called " + name);
    }

    /**
     * Names for the pieces: from a euka-style {@code .clade} file next to the graph (lines {@code index name value
     * genomes firstNode lastNode}) when one covers a piece's nodes, otherwise after the piece's first path.
     */
    static List<String> pieceNames(Path file, GraphSource src, List<Components.Part> parts) {
        List<long[]> ranges = new ArrayList<>();
        List<String> cladeNames = new ArrayList<>();
        Path dir = file.toAbsolutePath().getParent();
        if (dir != null) try (DirectoryStream<Path> ds = Files.newDirectoryStream(dir, "*.clade")) {
            for (Path p : ds) for (String line : Files.readAllLines(p, StandardCharsets.UTF_8)) {
                String[] f = line.trim().split("\\s+");
                if (f.length < 6) continue;
                try {
                    ranges.add(new long[]{Long.parseLong(f[f.length - 2]), Long.parseLong(f[f.length - 1])});
                    cladeNames.add(f[1]);
                } catch (NumberFormatException ignored) {}
            }
        } catch (IOException ignored) {}
        List<String> out = new ArrayList<>();
        java.util.Map<String, Integer> seen = new java.util.HashMap<>();
        for (Components.Part part : parts) {
            String name = null;
            for (int i = 0; i < ranges.size() && name == null; i++)
                if (ranges.get(i)[0] <= part.minNode() && part.minNode() <= ranges.get(i)[1]) name = cladeNames.get(i);
            if (name == null) {
                name = src.pathName(part.paths()[0]);
                if (name.length() > 40) name = name.substring(0, 39) + "…";
            }
            int n = seen.merge(name, 1, Integer::sum);
            out.add(n == 1 ? name : name + " (" + n + ")");
        }
        return out;
    }

    /** Adds what travels with a graph: rCRS numbering for human mitogenomes, a tree and tracks from its folder. */
    private static Result finish(Path file, Pangenome pg, Pieces pieces, int piece) {
        List<String> notes = new ArrayList<>();
        if (pieces != null) notes.add(pieces.size() + " separate pieces; showing " + pieces.name(piece));
        CoordMap c = rcrsFor(pg);
        if (c != null) {
            pg.setCoords(c);
            notes.add("positions use rCRS numbering (" + String.format("%.2f", c.identity() * 100) + "% identical to the backbone)");
        }
        Path dir = file.toAbsolutePath().getParent();
        Path treeFile = sibling(dir, file, new String[]{".nwk", ".newick", ".treefile", ".tree"});
        if (treeFile != null) {
            try {
                Tree t = Tree.parse(Files.readString(treeFile, StandardCharsets.UTF_8));
                TreeLink.Result r = TreeLink.link(pg, t);
                pg.setTree(t);
                notes.add("tree " + treeFile.getFileName() + ": " + r.summary());
            } catch (IOException | IllegalArgumentException e) {
                notes.add("could not read the tree " + treeFile.getFileName() + ": " + e.getMessage());
            }
        }
        List<Track> tracks = new ArrayList<>();
        if (pieces == null && dir != null) {
            try (DirectoryStream<Path> ds = Files.newDirectoryStream(dir, "*.{bedgraph,bedGraph,bg}")) {
                for (Path p : ds) tracks.add(Track.read(p));
            } catch (IOException ignored) {}
            if (Files.isRegularFile(dir.resolve("mappability.tsv"))) {
                try {
                    tracks.add(Track.read(dir.resolve("mappability.tsv")));
                } catch (IOException e) {
                    notes.add("could not read mappability.tsv: " + e.getMessage());
                }
            }
        }
        for (Track t : tracks) notes.add("track " + t.name);
        return new Result(pg, tracks, notes, pieces, piece);
    }

    /** A tree file next to {@code file}: same base name first, otherwise the only tree file in the folder. */
    static Path sibling(Path dir, Path file, String[] exts) {
        if (dir == null) return null;
        String base = file.getFileName().toString().replaceFirst("\\.(gbz|gfa|gfa\\.gz)$", "");
        for (String e : exts) if (Files.isRegularFile(dir.resolve(base + e))) return dir.resolve(base + e);
        List<Path> found = new ArrayList<>();
        try (DirectoryStream<Path> ds = Files.newDirectoryStream(dir)) {
            for (Path p : ds) for (String e : exts) if (p.getFileName().toString().endsWith(e)) found.add(p);
        } catch (IOException ignored) {}
        return found.size() == 1 ? found.get(0) : null;
    }

    /** The bundled rCRS (NC_012920.1). */
    public static String rcrs() {
        try (InputStream in = Loader.class.getResourceAsStream("/panographics/rCRS.fa")) {
            if (in == null) return null;
            return Fasta.parse(new String(in.readAllBytes(), StandardCharsets.US_ASCII)).get(0).seq();
        } catch (IOException e) {
            return null;
        }
    }

    /** rCRS numbering for a human mitogenome backbone, or null when the backbone is something else. */
    public static CoordMap rcrsFor(Pangenome pg) {
        String r = rcrs();
        if (r == null) return null;
        long L = pg.length();
        if (L < r.length() * 0.9 || L > r.length() * 1.1) return null;
        return CoordMap.align(pg.backboneSeq(), r, "rCRS");
    }

    /** Backbone position for a label such as {@code 263} or {@code 315.1}; -1 if unknown. */
    public static long parseLabel(Pangenome pg, String s) {
        s = s.trim().replace(",", "");
        if (!s.matches("\\d+(\\.\\d+)?")) return -1;
        String[] parts = s.split("\\.");
        int r = Integer.parseInt(parts[0]);
        int k = parts.length > 1 ? Integer.parseInt(parts[1]) : 0;
        CoordMap c = pg.coords();
        if (c == null) return k == 0 && r >= 1 && r <= pg.length() ? r - 1 : -1;
        long p = c.toBackbone(r, k);
        if (p < 0) p = Math.max(0, c.junctionAfter(r, Math.max(0, k - 1)));
        return p;
    }
}

package panographics.io;

import panographics.model.GraphSource;

import java.io.IOException;
import java.nio.file.Path;

/** A GBZ file (vg / gbwtgraph) as a {@link GraphSource}. Only GBZ version 1 (GBWT v5) is supported. */
public final class GbzSource implements GraphSource {
    private final GbzGraph g;
    private final Path file;

    public GbzSource(Path file) throws IOException {
        this.file = file;
        this.g = GbzGraph.read(file);
        if (g.maxNodeId() > Integer.MAX_VALUE / 2 - 1) throw new IOException("node ids too large");
    }

    @Override public int pathCount() { return g.pathCount(); }

    @Override public String pathName(int path) { return g.pathName(path).toString(); }

    @Override public int maxNodeId() { return (int) g.maxNodeId(); }

    @Override public boolean hasNode(int nodeId) { return g.hasNode(nodeId); }

    @Override public byte[] sequence(int nodeId) { return g.sequence(2L * nodeId); }

    @Override
    public int[] walk(int path) {
        long[] w = g.walk(path);
        int[] out = new int[w.length];
        for (int i = 0; i < w.length; i++) out[i] = (int) w[i];
        return out;
    }

    @Override
    public void forEachWalk(WalkVisitor visitor) {
        int[] buf = new int[1024];
        for (int p = 0; p < g.pathCount(); p++) {
            long[] w = g.walk(p);
            if (buf.length < w.length) buf = new int[w.length * 2];
            for (int i = 0; i < w.length; i++) buf[i] = (int) w[i];
            visitor.visit(p, buf, w.length);
        }
    }

    @Override
    public String describe() {
        return file.getFileName() + " (GBZ, " + g.nodeCount() + " nodes, " + g.pathCount() + " paths)";
    }
}

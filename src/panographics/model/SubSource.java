package panographics.model;

import java.io.IOException;
import java.util.BitSet;

/** Some of the paths of a source (one {@link Components.Part}), with only the nodes those paths use. */
public final class SubSource implements GraphSource {
    private final GraphSource in;
    private final int[] paths;
    private final BitSet nodes = new BitSet();
    private final int maxNode;
    private final String label;
    /** The walks, kept when the source cannot fetch one path cheaply (a gzipped GFA); else null. */
    private final int[][] walks;

    /** Reads the paths once to learn which nodes they use. */
    public SubSource(GraphSource in, int[] paths, String label) throws IOException {
        this.in = in;
        this.paths = paths.clone();
        this.label = label;
        if (in.randomAccess()) walks = null;
        else { // one pass over the whole file instead of one per path
            walks = new int[this.paths.length][];
            java.util.Map<Integer, Integer> slot = new java.util.HashMap<>();
            for (int i = 0; i < this.paths.length; i++) slot.put(this.paths[i], i);
            in.forEachWalk((p, w, len) -> {
                Integer i = slot.get(p);
                if (i != null) walks[i] = java.util.Arrays.copyOf(w, len);
            });
        }
        int max = 0;
        for (int i = 0; i < this.paths.length; i++) {
            for (int h : walk(i)) {
                nodes.set(h >>> 1);
                max = Math.max(max, h >>> 1);
            }
        }
        this.maxNode = max;
    }

    @Override public int pathCount() { return paths.length; }

    @Override public String pathName(int path) { return in.pathName(paths[path]); }

    @Override public int maxNodeId() { return maxNode; }

    @Override public boolean hasNode(int nodeId) { return nodeId > 0 && nodes.get(nodeId) && in.hasNode(nodeId); }

    @Override public byte[] sequence(int nodeId) { return in.sequence(nodeId); }

    @Override public int[] walk(int path) throws IOException { return walks != null ? walks[path] : in.walk(paths[path]); }

    @Override
    public void forEachWalk(WalkVisitor visitor) throws IOException {
        for (int i = 0; i < paths.length; i++) {
            int[] w = walk(i);
            visitor.visit(i, w, w.length);
        }
    }

    @Override public boolean hasLink(int from, int to) { return in.hasLink(from, to); }

    @Override public String describe() { return label + " · " + in.describe(); }
}

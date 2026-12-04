package panographics.model;

import java.io.IOException;

/**
 * A pangenome graph as read from a file: node labels plus haplotype paths, delivered in passes so that large
 * inputs never need every walk in memory at once. A <b>handle</b> is {@code 2 * nodeId + (reverse ? 1 : 0)}.
 */
public interface GraphSource {
    int pathCount();

    String pathName(int path);

    /** Largest node id; ids are positive. */
    int maxNodeId();

    /** True if the node exists. */
    boolean hasNode(int nodeId);

    /** Forward-strand label of a node. */
    byte[] sequence(int nodeId);

    /** The handles of one path (may cost a pass over the input for streamed formats). */
    int[] walk(int path) throws IOException;

    /** Visits every path in order {@code 0..pathCount()-1}. The array may be reused between calls. */
    void forEachWalk(WalkVisitor visitor) throws IOException;

    /** Short description of the input, for the status bar. */
    String describe();

    /**
     * True if the input lists the edge {@code from -> to} (or its reverse-complement twin) on its own, apart from
     * the paths, as GFA {@code L} lines do. Formats without separate edges return false.
     */
    default boolean hasLink(int from, int to) { return false; }

    /** True if {@link #walk} is cheap for any single path (false when it has to reread a compressed file). */
    default boolean randomAccess() { return true; }

    /** True if the input says outright that the genome is circular. */
    default boolean circular() { return false; }

    interface WalkVisitor {
        void visit(int path, int[] handles, int length);
    }
}

package panographics.model;

import java.io.IOException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.function.Consumer;

/**
 * The connected pieces of a graph that holds several unrelated pangenomes (for example euka's database: one piece
 * per taxon). Two paths are in the same piece when they share a node, directly or through other paths. Each piece
 * is viewed on its own, with its own backbone, through a {@link SubSource}.
 */
public final class Components {
    /** One piece: its paths (indexes into the whole source, ascending) and the range of node ids they use. */
    public record Part(int[] paths, int minNode, int maxNode, long steps) {}

    private Components() {}

    /** Finds the pieces in one pass over every walk. Pieces are ordered by their first path. */
    public static List<Part> find(GraphSource src, Consumer<String> log) throws IOException {
        int P = src.pathCount();
        int[] parent = new int[P];
        for (int i = 0; i < P; i++) parent[i] = i;
        int[] owner = new int[src.maxNodeId() + 1]; // path + 1 that first used each node; 0 = none yet
        int[] lo = new int[P], hi = new int[P];
        long[] steps = new long[P];
        Arrays.fill(lo, Integer.MAX_VALUE);
        int[] done = {0};
        src.forEachWalk((p, w, len) -> {
            for (int i = 0; i < len; i++) {
                int node = w[i] >>> 1;
                int o = owner[node];
                if (o == 0) owner[node] = p + 1;
                else union(parent, o - 1, p);
                if (node < lo[p]) lo[p] = node;
                if (node > hi[p]) hi[p] = node;
            }
            steps[p] = len;
            if (++done[0] % 500 == 0) log.accept("finding separate pieces: " + done[0] + " of " + P + " paths");
        });
        int[] partOf = new int[P];
        Arrays.fill(partOf, -1);
        List<List<Integer>> members = new ArrayList<>();
        for (int p = 0; p < P; p++) {
            int r = find(parent, p);
            if (partOf[r] < 0) {
                partOf[r] = members.size();
                members.add(new ArrayList<>());
            }
            members.get(partOf[r]).add(p);
        }
        List<Part> out = new ArrayList<>(members.size());
        for (List<Integer> m : members) {
            int[] paths = m.stream().mapToInt(Integer::intValue).toArray();
            int a = Integer.MAX_VALUE, b = 0;
            long st = 0;
            for (int p : paths) {
                a = Math.min(a, lo[p]);
                b = Math.max(b, hi[p]);
                st += steps[p];
            }
            out.add(new Part(paths, a == Integer.MAX_VALUE ? 0 : a, b, st));
        }
        return out;
    }

    private static int find(int[] parent, int x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    }

    private static void union(int[] parent, int a, int b) {
        int ra = find(parent, a), rb = find(parent, b);
        if (ra != rb) parent[Math.max(ra, rb)] = Math.min(ra, rb);
    }
}

package panographics.io;

import java.io.IOException;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.Map;

/** Reads the simple-sds GBZ container: header, tags, bidirectional GBWT, then the GBWTGraph labels. */
final class GbzReader {
    private static final int GBZ_TAG = 0x205A4247;
    private static final int GBWTGRAPH_TAG = 0x6B3764AF;

    private GbzReader() {}

    static GbzGraph read(Path file) throws IOException {
        try (SdsInput in = new SdsInput(file)) {
            long w0 = in.readLong();
            if ((int) w0 != GBZ_TAG) throw new IOException(file + " is not a GBZ file");
            int version = (int) (w0 >>> 32);
            in.readLong(); // flags, unused
            if (version != 1) {
                throw new UnsupportedOperationException("GBZ version " + version
                        + " uses zstd-compressed structures; only version 1 is supported so far");
            }
            Map<String, String> tags = tags(Sds.StringArray.read(in));

            GbwtIndex gbwt = GbwtIndex.read(in);

            long g0 = in.readLong();
            if ((int) g0 != GBWTGRAPH_TAG) throw new IOException("bad GBWTGraph header");
            int graphVersion = (int) (g0 >>> 32);
            if (graphVersion != 3) {
                throw new UnsupportedOperationException("GBWTGraph version " + graphVersion + " is not supported yet");
            }
            long nodes = in.readLong();
            long flags = in.readLong();
            if ((flags & 2) == 0) throw new IOException("GBWTGraph is not in simple-sds format");

            Sds.StringArray sequences = Sds.StringArray.read(in);
            Sds.StringArray segments = Sds.StringArray.read(in);   // node-to-segment translation
            Sds.SparseVector.read(in);
            if (((flags & 1) != 0) != (segments.size() > 0)) throw new IOException("GBWTGraph translation flag mismatch");
            if ((flags & 1) != 0) {
                throw new UnsupportedOperationException("GBZ files with segment-name translation are not supported yet");
            }

            GbzGraph graph = new GbzGraph(gbwt, sequences, tags);
            if (graph.nodeCount() != nodes) {
                throw new IOException("GBWTGraph declares " + nodes + " nodes but the GBWT contains " + graph.nodeCount());
            }
            return graph;
        }
    }

    private static Map<String, String> tags(Sds.StringArray a) {
        Map<String, String> m = new LinkedHashMap<>();
        for (int i = 0; i + 1 < a.size(); i += 2) m.put(a.get(i).toLowerCase(), a.get(i + 1));
        return m;
    }
}

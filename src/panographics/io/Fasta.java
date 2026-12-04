package panographics.io;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

/** Minimal FASTA reading and writing. */
public final class Fasta {
    private Fasta() {}

    /** One sequence: the first word of the header line and the uppercased sequence without whitespace. */
    public record Record(String name, String seq) {}

    /** Reads a FASTA file, plain or gzip-compressed (detected by content). */
    public static List<Record> read(Path file) throws IOException {
        List<Record> out = new ArrayList<>();
        String name = null;
        StringBuilder seq = new StringBuilder();
        try (GfaSource.LineReader r = new GfaSource.LineReader(GfaSource.open(file), 1 << 20)) {
            while (r.readLine()) {
                String line = new String(r.buf, r.off, r.len, StandardCharsets.UTF_8);
                try {
                    name = take(line, name, seq, out);
                } catch (IllegalArgumentException e) {
                    throw new IOException(file + ": line " + r.lineNo + ": " + e.getMessage());
                }
            }
        }
        if (name != null) out.add(new Record(name, seq.toString()));
        return out;
    }

    /** Parses FASTA text. */
    public static List<Record> parse(String text) {
        List<Record> out = new ArrayList<>();
        String name = null;
        StringBuilder seq = new StringBuilder();
        int lineNo = 0;
        for (int i = 0; i <= text.length(); ) {
            int nl = text.indexOf('\n', i);
            if (nl < 0) nl = text.length();
            lineNo++;
            try {
                name = take(text.substring(i, nl), name, seq, out);
            } catch (IllegalArgumentException e) {
                throw new IllegalArgumentException("FASTA line " + lineNo + ": " + e.getMessage());
            }
            i = nl + 1;
        }
        if (name != null) out.add(new Record(name, seq.toString()));
        return out;
    }

    /** Handles one line; returns the current record name. */
    private static String take(String line, String name, StringBuilder seq, List<Record> out) {
        if (line.startsWith(">")) {
            if (name != null) out.add(new Record(name, seq.toString()));
            seq.setLength(0);
            String h = line.substring(1).strip();
            int sp = 0;
            while (sp < h.length() && !Character.isWhitespace(h.charAt(sp))) sp++;
            return h.substring(0, sp);
        }
        if (line.startsWith(";")) return name; // old-style comment
        for (int k = 0; k < line.length(); k++) {
            char c = line.charAt(k);
            if (Character.isWhitespace(c)) continue;
            if (name == null) throw new IllegalArgumentException("sequence data before the first '>' header");
            seq.append(Character.toUpperCase(c));
        }
        return name;
    }

    /** Writes one record, wrapping the sequence at 70 columns. */
    public static void write(Appendable out, String name, String seq) {
        try {
            out.append('>').append(name).append('\n');
            for (int i = 0; i < seq.length(); i += 70) {
                out.append(seq, i, Math.min(seq.length(), i + 70)).append('\n');
            }
        } catch (IOException e) {
            throw new UncheckedIOException(e);
        }
    }
}

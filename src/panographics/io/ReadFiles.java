package panographics.io;

import panographics.model.ReadAln;

import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.DataInputStream;
import java.io.EOFException;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.function.Consumer;
import java.util.function.IntUnaryOperator;
import java.util.zip.GZIPInputStream;

/**
 * Reads aligned reads from the files aligners write: GAM (vg's binary format, as written by {@code vg giraffe}), GAF
 * (its text twin), BAM and SAM. Compressed files (gzip or BGZF) are read as they are. The format is recognized from
 * the content, not the name.
 */
public final class ReadFiles {
    private ReadFiles() {}

    public enum Format { GAM, GAF, BAM, SAM }

    /** What was read, apart from the reads themselves. */
    public record Summary(Format format, long records, long secondary, String reference) {}

    /**
     * Reads every alignment in {@code file} and hands each to {@code sink} (a fresh object every time).
     * {@code nodeLength} gives a node's length, or -1 for a node the graph does not have.
     */
    public static Summary read(Path file, IntUnaryOperator nodeLength, Consumer<ReadAln> sink, Consumer<String> log) throws IOException {
        try (InputStream raw = new BufferedInputStream(Files.newInputStream(file), 1 << 16)) {
            raw.mark(4);
            int a = raw.read(), b = raw.read();
            raw.reset();
            InputStream in = a == 0x1f && b == 0x8b ? new BufferedInputStream(new GZIPInputStream(raw, 1 << 16), 1 << 16) : raw;
            in.mark(64);
            byte[] head = new byte[16];
            int n = in.readNBytes(head, 0, head.length);
            in.reset();
            if (n >= 4 && head[0] == 'B' && head[1] == 'A' && head[2] == 'M' && head[3] == 1) return bam(in, sink, log);
            if (looksLikeGam(head, n) || file.getFileName().toString().toLowerCase().matches(".*\\.gam(\\.gz)?$")) return gam(in, nodeLength, sink, log);
            return text(in, file, sink, log);
        }
    }

    private static boolean looksLikeGam(byte[] h, int n) {
        // a group: varint message count, then the type tag as a message: varint 3, "GAM"
        int p = 0;
        while (p < n && (h[p] & 0x80) != 0) p++;
        p++;
        return p + 4 <= n && h[p] == 3 && h[p + 1] == 'G' && h[p + 2] == 'A' && h[p + 3] == 'M';
    }

    private static void progress(Consumer<String> log, long n) {
        if (n % 200_000 == 0) log.accept(String.format("  %,d reads read…", n));
    }

    // ------------------------------------------------------------------ GAM

    private static Summary gam(InputStream in, IntUnaryOperator nodeLength, Consumer<ReadAln> sink, Consumer<String> log) throws IOException {
        long count = 0;
        byte[] buf = new byte[1 << 12];
        while (true) {
            long group = varint(in, true);
            if (group < 0) break;
            boolean skipGroup = false;
            for (long i = 0; i < group; i++) {
                long len = varint(in, false);
                if (len > (1 << 28)) throw new IOException("GAM record too large (" + len + " bytes); is this really a GAM file?");
                if (buf.length < len) buf = new byte[(int) Math.max(len, buf.length * 2L)];
                readFully(in, buf, (int) len);
                if (skipGroup) continue;
                if (i == 0 && isTag(buf, (int) len)) {
                    // each group starts with a type tag; groups of other types (such as PARAMS_JSON) are skipped
                    skipGroup = !(len == 3 && buf[0] == 'G' && buf[1] == 'A' && buf[2] == 'M');
                    continue;
                }
                sink.accept(decodeAlignment(buf, (int) len, nodeLength));
                progress(log, ++count);
            }
        }
        return new Summary(Format.GAM, count, 0, null);
    }

    /** A type tag: a short name in capitals (an alignment record starts with a protobuf key instead). */
    private static boolean isTag(byte[] b, int len) {
        if (len == 0 || len > 32) return false;
        for (int i = 0; i < len; i++) {
            byte c = b[i];
            if (!(c >= 'A' && c <= 'Z' || c >= '0' && c <= '9' || c == '_')) return false;
        }
        return true;
    }

    private static long varint(InputStream in, boolean eofOk) throws IOException {
        long r = 0;
        for (int shift = 0, i = 0; ; shift += 7, i++) {
            int c = in.read();
            if (c < 0) {
                if (eofOk && i == 0) return -1;
                throw new EOFException("the GAM file ends in the middle of a record");
            }
            r |= (long) (c & 0x7f) << shift;
            if (c < 0x80) return r;
            if (shift > 56) throw new IOException("bad varint in GAM file");
        }
    }

    private static void readFully(InputStream in, byte[] b, int n) throws IOException {
        int off = 0;
        while (off < n) {
            int r = in.read(b, off, n - off);
            if (r < 0) throw new EOFException("the GAM file ends in the middle of a record");
            off += r;
        }
    }

    /** Decodes vg's {@code Alignment} message (fields: 1 sequence, 2 path, 3 name, 5 mapping quality, 6 score, 16 identity). */
    static ReadAln decodeAlignment(byte[] b, int len, IntUnaryOperator nodeLength) {
        ReadAln r = new ReadAln();
        Proto c = new Proto(b, 0, len);
        int pathFrom = -1, pathTo = -1;
        while (c.more()) {
            long k = c.varint();
            int f = (int) (k >>> 3), wt = (int) (k & 7);
            if (f == 1 && wt == 2) { int n = c.length(); r.readLength = n; c.p += n; }
            else if (f == 2 && wt == 2) { int n = c.length(); pathFrom = c.p; pathTo = c.p + n; c.p += n; }
            else if (f == 3 && wt == 2) r.name = c.string();
            else if (f == 5 && wt == 0) r.mapq = (int) c.varint();
            else if (f == 6 && wt == 0) r.score = (int) c.varint();
            else if (f == 16 && wt == 1) r.identity = (float) c.fixed64Double();
            else c.skip(wt);
        }
        if (pathFrom < 0) {
            r.unmapped = true;
            return r;
        }
        decodePath(r, b, pathFrom, pathTo, nodeLength);
        if (r.path.length == 0) r.unmapped = true;
        return r;
    }

    private static void decodePath(ReadAln r, byte[] b, int from, int to, IntUnaryOperator nodeLength) {
        Proto c = new Proto(b, from, to - from);
        int[] handles = new int[16];
        int n = 0;
        long stepStart = 0, pos = 0;
        boolean first = true;
        while (c.more()) {
            long k = c.varint();
            int f = (int) (k >>> 3), wt = (int) (k & 7);
            if (f != 2 || wt != 2) { c.skip(wt); continue; }
            int mlen = c.length();
            Proto m = new Proto(b, c.p, mlen);
            c.p += mlen;
            long node = 0, offset = 0;
            boolean rev = false;
            int editsFrom = -1, editsTo = -1;
            // first pass: position; edits are applied once the position is known
            while (m.more()) {
                long mk = m.varint();
                int mf = (int) (mk >>> 3), mwt = (int) (mk & 7);
                if (mf == 1 && mwt == 2) {
                    int plen = m.length();
                    Proto p = new Proto(b, m.p, plen);
                    m.p += plen;
                    while (p.more()) {
                        long pk = p.varint();
                        int pf = (int) (pk >>> 3), pwt = (int) (pk & 7);
                        if (pf == 1 && pwt == 0) node = p.varint();
                        else if (pf == 2 && pwt == 0) offset = p.varint();
                        else if (pf == 4 && pwt == 0) rev = p.varint() != 0;
                        else p.skip(pwt);
                    }
                } else if (mf == 2 && mwt == 2) {
                    int elen = m.length();
                    if (editsFrom < 0) editsFrom = m.p - lengthBytes(elen) - 1;
                    m.p += elen;
                    editsTo = m.p;
                } else m.skip(mwt);
            }
            if (n == handles.length) handles = java.util.Arrays.copyOf(handles, n * 2);
            handles[n++] = (int) (2 * node + (rev ? 1 : 0));
            pos = stepStart + offset;
            if (first) {
                r.pathStart = (int) pos;
                first = false;
            }
            long consumed = 0;
            if (editsFrom >= 0) {
                Proto e = new Proto(b, editsFrom, editsTo - editsFrom);
                while (e.more()) {
                    long ek = e.varint();
                    int ewt = (int) (ek & 7);
                    if ((ek >>> 3) != 2 || ewt != 2) { e.skip(ewt); continue; }
                    int elen = e.length();
                    Proto d = new Proto(b, e.p, elen);
                    e.p += elen;
                    int fl = 0, tl = 0, sFrom = -1, sLen = 0;
                    while (d.more()) {
                        long dk = d.varint();
                        int df = (int) (dk >>> 3), dwt = (int) (dk & 7);
                        if (df == 1 && dwt == 0) fl = (int) d.varint();
                        else if (df == 2 && dwt == 0) tl = (int) d.varint();
                        else if (df == 3 && dwt == 2) { sLen = d.length(); sFrom = d.p; d.p += sLen; }
                        else d.skip(dwt);
                    }
                    int at = (int) (pos + consumed);
                    if (fl == tl && sLen == 0) { /* match */ }
                    else if (fl == tl) { for (int i = 0; i < fl; i++) r.diff(ReadAln.SUB, at + i, 1, b[sFrom + i]); }
                    else if (fl == 0) r.diff(ReadAln.INS, at, tl, (byte) 0);
                    else if (tl == 0) r.diff(ReadAln.DEL, at, fl, (byte) 0);
                    else { // a substitution of unequal length: substitute what lines up, then insert or delete the rest
                        int m2 = Math.min(fl, tl);
                        for (int i = 0; i < m2 && sFrom >= 0; i++) r.diff(ReadAln.SUB, at + i, 1, b[sFrom + i]);
                        if (tl > fl) r.diff(ReadAln.INS, at + m2, tl - fl, (byte) 0);
                        else r.diff(ReadAln.DEL, at + m2, fl - tl, (byte) 0);
                    }
                    consumed += fl;
                }
            }
            int nl = nodeLength.applyAsInt((int) node);
            stepStart += nl >= 0 ? nl : offset + consumed;
            pos = pos + consumed;
        }
        r.path = java.util.Arrays.copyOf(handles, n);
        r.pathEnd = (int) pos;
        markClips(r);
    }

    private static int lengthBytes(int v) {
        int n = 1;
        while ((v >>>= 7) != 0) n++;
        return n;
    }

    /** Insertions at the very start or end of an alignment are unaligned read ends (soft clips). */
    private static void markClips(ReadAln r) {
        // edits are in walk order; leading insertions sit at pathStart, trailing ones at pathEnd
        ReadAln tmp = new ReadAln();
        boolean seenAligned = false;
        int lastAligned = -1;
        for (int i = 0; i < r.diffCount(); i++) if (r.diffKind(i) != ReadAln.INS) lastAligned = i;
        for (int i = 0; i < r.diffCount(); i++) {
            byte k = r.diffKind(i);
            boolean clip = k == ReadAln.INS && ((!seenAligned && r.diffPos(i) == r.pathStart) || (i > lastAligned && r.diffPos(i) == r.pathEnd));
            if (k != ReadAln.INS) seenAligned = true;
            tmp.diff(clip ? ReadAln.CLIP : k, r.diffPos(i), r.diffLen(i), r.diffBase(i));
        }
        copyDiffs(tmp, r);
    }

    private static void copyDiffs(ReadAln from, ReadAln to) {
        to.clearDiffs();
        for (int i = 0; i < from.diffCount(); i++) to.diff(from.diffKind(i), from.diffPos(i), from.diffLen(i), from.diffBase(i));
    }

    /** Minimal protobuf wire-format cursor. */
    static final class Proto {
        final byte[] b;
        int p;
        final int end;

        Proto(byte[] b, int off, int len) {
            this.b = b;
            this.p = off;
            this.end = off + len;
        }

        boolean more() { return p < end; }

        long varint() {
            long r = 0;
            for (int shift = 0; ; shift += 7) {
                if (p >= end) throw new IllegalStateException("truncated GAM record");
                byte c = b[p++];
                r |= (long) (c & 0x7f) << shift;
                if (c >= 0) return r;
                if (shift > 56) throw new IllegalStateException("bad varint in GAM record");
            }
        }

        int length() {
            long n = varint();
            if (n < 0 || n > end - p) throw new IllegalStateException("GAM field overruns its record");
            return (int) n;
        }

        String string() {
            int n = length();
            String s = new String(b, p, n, StandardCharsets.UTF_8);
            p += n;
            return s;
        }

        double fixed64Double() {
            long v = 0;
            for (int i = 7; i >= 0; i--) v = (v << 8) | (b[p + i] & 0xffL);
            p += 8;
            return Double.longBitsToDouble(v);
        }

        void skip(int wt) {
            switch (wt) {
                case 0: varint(); break;
                case 1: p += 8; break;
                case 2: { int n = length(); p += n; break; }
                case 5: p += 4; break;
                default: throw new IllegalStateException("unsupported protobuf wire type " + wt);
            }
            if (p > end) throw new IllegalStateException("GAM field overruns its record");
        }
    }

    // ------------------------------------------------------------------ GAF and SAM (text)

    private static Summary text(InputStream in, Path file, Consumer<ReadAln> sink, Consumer<String> log) throws IOException {
        BufferedReader r = new BufferedReader(new InputStreamReader(in, StandardCharsets.UTF_8), 1 << 16);
        String line;
        Format fmt = null;
        long count = 0, secondary = 0;
        String ref = null;
        int ln = 0;
        while ((line = r.readLine()) != null) {
            ln++;
            if (line.isEmpty() || line.charAt(0) == '@' || line.charAt(0) == '#') continue;
            String[] f = line.split("\t", -1);
            if (fmt == null) {
                if (f.length >= 12 && (f[4].equals("+") || f[4].equals("-")) && f[5].length() > 0) fmt = Format.GAF;
                else if (f.length >= 11) fmt = Format.SAM;
                else throw new IOException(file.getFileName() + " is not GAM, GAF, BAM or SAM (line " + ln + " has " + f.length + " columns)");
            }
            ReadAln a;
            try {
                a = fmt == Format.GAF ? gafLine(f) : samLine(f);
            } catch (RuntimeException e) {
                throw new IOException(file.getFileName() + " line " + ln + ": " + e.getMessage());
            }
            if (a == null) { secondary++; continue; }
            if (a.ref != null && ref == null) ref = a.ref;
            sink.accept(a);
            progress(log, ++count);
        }
        return new Summary(fmt == null ? Format.GAF : fmt, count, secondary, ref);
    }

    /** One GAF line; null for a secondary alignment. */
    static ReadAln gafLine(String[] f) {
        if (f.length < 12) throw new IllegalArgumentException("a GAF line has at least 12 columns");
        ReadAln r = new ReadAln();
        r.name = f[0];
        r.readLength = Integer.parseInt(f[1]);
        int qs = f[2].equals("*") ? 0 : Integer.parseInt(f[2]);
        int qe = f[3].equals("*") ? 0 : Integer.parseInt(f[3]);
        String cs = null;
        for (int i = 12; i < f.length; i++) {
            String t = f[i];
            if (t.startsWith("tp:A:") && t.length() > 5 && t.charAt(5) == 'S') return null;
            if (t.startsWith("AS:i:")) r.score = Integer.parseInt(t.substring(5));
            else if (t.startsWith("dv:f:")) r.identity = 1 - Float.parseFloat(t.substring(5));
            else if (t.startsWith("id:f:")) r.identity = Float.parseFloat(t.substring(5));
            else if (t.startsWith("cs:Z:")) cs = t.substring(5);
        }
        String path = f[5];
        if (path.equals("*") || f[7].equals("*")) {
            r.unmapped = true;
            return r;
        }
        int mq = Integer.parseInt(f[11]);
        r.mapq = mq == 255 ? -1 : mq;
        r.reverse = f[4].equals("-");
        int ps = Integer.parseInt(f[7]), pe = Integer.parseInt(f[8]);
        if (path.charAt(0) == '>' || path.charAt(0) == '<') {
            int[] h = new int[8];
            int n = 0;
            for (int i = 0; i < path.length(); ) {
                boolean rev = path.charAt(i) == '<';
                int j = i + 1;
                long id = 0;
                while (j < path.length() && path.charAt(j) != '>' && path.charAt(j) != '<') {
                    char c = path.charAt(j++);
                    if (c < '0' || c > '9') throw new IllegalArgumentException("node names in GAF paths must be numbers (got " + path + ")");
                    id = id * 10 + (c - '0');
                }
                if (n == h.length) h = java.util.Arrays.copyOf(h, n * 2);
                h[n++] = (int) (2 * id + (rev ? 1 : 0));
                i = j;
            }
            r.path = java.util.Arrays.copyOf(h, n);
            r.pathStart = ps;
            r.pathEnd = pe;
        } else { // a named path: a linear alignment along that genome
            r.ref = path;
            r.refPos = ps;
            r.pathStart = ps;
            r.pathEnd = pe;
        }
        // query coordinates are on the read as sequenced: for a '-' alignment its start is the path's end
        int clipAtStart = r.reverse ? r.readLength - qe : qs, clipAtEnd = r.reverse ? qs : r.readLength - qe;
        if (clipAtStart > 0) r.diff(ReadAln.CLIP, ps, clipAtStart, (byte) 0);
        if (cs != null) parseCs(r, cs, ps);
        if (clipAtEnd > 0) r.diff(ReadAln.CLIP, pe, clipAtEnd, (byte) 0);
        return r;
    }

    /** The {@code cs} difference string (minimap2 style), applied from position {@code pos}. */
    static void parseCs(ReadAln r, String cs, int pos) {
        int i = 0, n = cs.length();
        while (i < n) {
            char op = cs.charAt(i++);
            int j = i;
            switch (op) {
                case ':': {
                    int v = 0;
                    while (j < n && Character.isDigit(cs.charAt(j))) v = v * 10 + (cs.charAt(j++) - '0');
                    pos += v;
                    break;
                }
                case '=': {
                    while (j < n && Character.isLetter(cs.charAt(j))) j++;
                    pos += j - i;
                    break;
                }
                case '*': {
                    if (i + 1 >= n) throw new IllegalArgumentException("cut-off cs tag");
                    r.diff(ReadAln.SUB, pos, 1, (byte) Character.toUpperCase(cs.charAt(i + 1)));
                    pos++;
                    j = i + 2;
                    break;
                }
                case '+': {
                    while (j < n && Character.isLetter(cs.charAt(j))) j++;
                    r.diff(ReadAln.INS, pos, j - i, (byte) 0);
                    break;
                }
                case '-': {
                    while (j < n && Character.isLetter(cs.charAt(j))) j++;
                    r.diff(ReadAln.DEL, pos, j - i, (byte) 0);
                    pos += j - i;
                    break;
                }
                case '~': { // an intron: skip the reference stretch
                    j = i + 2;
                    int v = 0;
                    while (j < n && Character.isDigit(cs.charAt(j))) v = v * 10 + (cs.charAt(j++) - '0');
                    pos += v;
                    j += 2;
                    break;
                }
                default: throw new IllegalArgumentException("unexpected '" + op + "' in cs tag");
            }
            i = j;
        }
    }

    /** One SAM line; null for a secondary or supplementary alignment. */
    static ReadAln samLine(String[] f) {
        ReadAln r = new ReadAln();
        r.name = f[0];
        int flag = Integer.parseInt(f[1]);
        if ((flag & 0x900) != 0) return null;
        r.reverse = (flag & 16) != 0;
        r.seq = f[9].equals("*") ? null : f[9].getBytes(StandardCharsets.US_ASCII);
        r.readLength = r.seq == null ? 0 : r.seq.length;
        if ((flag & 4) != 0 || f[2].equals("*") || f[5].equals("*")) {
            r.unmapped = true;
            return r;
        }
        r.ref = f[2];
        r.refPos = Long.parseLong(f[3]) - 1;
        int mq = Integer.parseInt(f[4]);
        r.mapq = mq == 255 ? -1 : mq;
        r.cigar = parseCigar(f[5]);
        if (r.readLength == 0) r.readLength = queryLength(r.cigar);
        for (int i = 11; i < f.length; i++) if (f[i].startsWith("AS:i:")) r.score = Integer.parseInt(f[i].substring(5));
        return r;
    }

    static final String CIGAR_OPS = "MIDNSHP=X";

    static int[] parseCigar(String s) {
        int[] out = new int[8];
        int n = 0, v = 0;
        for (int i = 0; i < s.length(); i++) {
            char c = s.charAt(i);
            if (c >= '0' && c <= '9') { v = v * 10 + (c - '0'); continue; }
            int op = CIGAR_OPS.indexOf(c);
            if (op < 0) throw new IllegalArgumentException("bad CIGAR " + s);
            if (n == out.length) out = java.util.Arrays.copyOf(out, n * 2);
            out[n++] = v << 4 | op;
            v = 0;
        }
        return java.util.Arrays.copyOf(out, n);
    }

    static int queryLength(int[] cigar) {
        int n = 0;
        for (int c : cigar) {
            int op = c & 15;
            if (op == 0 || op == 1 || op == 4 || op == 7 || op == 8) n += c >>> 4;
        }
        return n;
    }

    // ------------------------------------------------------------------ BAM

    private static Summary bam(InputStream in0, Consumer<ReadAln> sink, Consumer<String> log) throws IOException {
        DataInputStream in = new DataInputStream(in0);
        byte[] magic = new byte[4];
        in.readFully(magic);
        int lText = le32(in);
        in.skipNBytes(lText);
        int nRef = le32(in);
        String[] refs = new String[nRef];
        for (int i = 0; i < nRef; i++) {
            int l = le32(in);
            byte[] nm = new byte[l];
            in.readFully(nm);
            refs[i] = new String(nm, 0, Math.max(0, l - 1), StandardCharsets.US_ASCII);
            le32(in); // length
        }
        long count = 0, secondary = 0;
        byte[] buf = new byte[1024];
        final String SEQ = "=ACMGRSVTWYHKDBN";
        while (true) {
            int b0 = in.read();
            if (b0 < 0) break;
            int size = b0 | in.read() << 8 | in.read() << 16 | in.read() << 24;
            if (size < 32 || size > (1 << 26)) throw new IOException("bad BAM record size " + size);
            if (buf.length < size) buf = new byte[Math.max(size, buf.length * 2)];
            in.readFully(buf, 0, size);
            int refId = i32(buf, 0), pos = i32(buf, 4);
            int lName = buf[8] & 0xff, mapq = buf[9] & 0xff;
            int nCig = u16(buf, 12), flag = u16(buf, 14);
            int lSeq = i32(buf, 16);
            if ((flag & 0x900) != 0) { secondary++; continue; }
            ReadAln r = new ReadAln();
            int p = 32;
            r.name = new String(buf, p, Math.max(0, lName - 1), StandardCharsets.US_ASCII);
            p += lName;
            int[] cig = new int[nCig];
            for (int i = 0; i < nCig; i++, p += 4) cig[i] = i32(buf, p);
            byte[] seq = new byte[lSeq];
            for (int i = 0; i < lSeq; i++) {
                int v = buf[p + (i >> 1)] & 0xff;
                seq[i] = (byte) SEQ.charAt((i & 1) == 0 ? v >> 4 : v & 15);
            }
            p += (lSeq + 1) / 2 + lSeq;
            // tags: only AS is used
            while (p + 3 <= size) {
                char t0 = (char) buf[p], t1 = (char) buf[p + 1], ty = (char) buf[p + 2];
                p += 3;
                int skip = tagSize(ty, buf, p, size);
                if (t0 == 'A' && t1 == 'S') r.score = tagInt(ty, buf, p);
                if (skip < 0) break;
                p += skip;
            }
            r.reverse = (flag & 16) != 0;
            r.seq = lSeq > 0 ? seq : null;
            r.readLength = lSeq > 0 ? lSeq : queryLength(cig);
            if ((flag & 4) != 0 || refId < 0 || nCig == 0) r.unmapped = true;
            else {
                r.ref = refs[refId];
                r.refPos = pos;
                r.cigar = cig;
                r.mapq = mapq == 255 ? -1 : mapq;
            }
            sink.accept(r);
            progress(log, ++count);
        }
        return new Summary(Format.BAM, count, secondary, nRef > 0 ? refs[0] : null);
    }

    private static int tagSize(char ty, byte[] b, int p, int size) {
        switch (ty) {
            case 'A': case 'c': case 'C': return 1;
            case 's': case 'S': return 2;
            case 'i': case 'I': case 'f': return 4;
            case 'Z': case 'H': { int q = p; while (q < size && b[q] != 0) q++; return q - p + 1; }
            case 'B': {
                char sub = (char) b[p];
                int n = i32(b, p + 1);
                int w = sub == 'c' || sub == 'C' ? 1 : sub == 's' || sub == 'S' ? 2 : 4;
                return 5 + n * w;
            }
            default: return -1;
        }
    }

    private static int tagInt(char ty, byte[] b, int p) {
        switch (ty) {
            case 'c': return b[p];
            case 'C': return b[p] & 0xff;
            case 's': return (short) u16(b, p);
            case 'S': return u16(b, p);
            case 'i': case 'I': return i32(b, p);
            default: return Integer.MIN_VALUE;
        }
    }

    private static int le32(DataInputStream in) throws IOException {
        int a = in.read(), b = in.read(), c = in.read(), d = in.read();
        if ((a | b | c | d) < 0) throw new EOFException("the BAM file ends early");
        return a | b << 8 | c << 16 | d << 24;
    }

    private static int i32(byte[] b, int p) {
        return (b[p] & 0xff) | (b[p + 1] & 0xff) << 8 | (b[p + 2] & 0xff) << 16 | (b[p + 3] & 0xff) << 24;
    }

    private static int u16(byte[] b, int p) {
        return (b[p] & 0xff) | (b[p + 1] & 0xff) << 8;
    }
}

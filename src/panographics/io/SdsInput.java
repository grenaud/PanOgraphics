package panographics.io;

import java.io.Closeable;
import java.io.EOFException;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;

/**
 * Sequential reader for the simple-sds serialization format: a file is an array of
 * little-endian unsigned 64-bit <em>elements</em>, and byte vectors are padded to a multiple of 8 bytes.
 */
final class SdsInput implements Closeable {
    private final FileChannel ch;
    private final ByteBuffer buf = ByteBuffer.allocateDirect(1 << 20).order(ByteOrder.LITTLE_ENDIAN);
    private long consumed; // elements consumed so far, for diagnostics

    SdsInput(Path path) throws IOException {
        ch = FileChannel.open(path, StandardOpenOption.READ);
        buf.limit(0);
    }

    long position() {
        return consumed;
    }

    long readLong() throws IOException {
        if (buf.remaining() < 8) refill(8);
        consumed++;
        return buf.getLong();
    }

    /** Reads an element that must fit a non-negative {@code int}. */
    int readInt() throws IOException {
        long v = readLong();
        if (v < 0 || v > Integer.MAX_VALUE) throw new IOException("value out of range at element " + consumed + ": " + v);
        return (int) v;
    }

    long[] readLongs(long n) throws IOException {
        if (n < 0 || n > Integer.MAX_VALUE) throw new IOException("vector too large: " + n);
        long[] r = new long[(int) n];
        for (int i = 0; i < r.length; i++) r[i] = readLong();
        return r;
    }

    void skipElements(long n) throws IOException {
        for (long i = 0; i < n; i++) readLong();
    }

    /** Reads {@code n} bytes followed by the padding that rounds the vector up to whole elements. */
    byte[] readPaddedBytes(long n) throws IOException {
        if (n < 0 || n > Integer.MAX_VALUE - 8) throw new IOException("byte vector too large: " + n);
        byte[] r = new byte[(int) n];
        int off = 0;
        while (off < r.length) {
            if (!buf.hasRemaining()) refill(1);
            int k = Math.min(buf.remaining(), r.length - off);
            buf.get(r, off, k);
            off += k;
        }
        int pad = (int) ((8 - (n & 7)) & 7);
        for (int i = 0; i < pad; i++) {
            if (!buf.hasRemaining()) refill(1);
            buf.get();
        }
        consumed += (n + 7) / 8;
        return r;
    }

    private void refill(int need) throws IOException {
        buf.compact();
        while (buf.position() < need) {
            if (ch.read(buf) < 0) {
                if (buf.position() >= need) break;
                throw new EOFException("unexpected end of file after element " + consumed);
            }
        }
        buf.flip();
    }

    @Override
    public void close() throws IOException {
        ch.close();
    }
}

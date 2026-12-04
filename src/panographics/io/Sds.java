package panographics.io;

import java.io.IOException;
import java.nio.charset.StandardCharsets;

/** The simple-sds data structures needed to read GBWT / GBZ files. */
final class Sds {
    private Sds() {}

    /** Bit-packed integer vector: length, width, then a raw bitvector. */
    record IntVector(int width, long length, long[] words) {
        static IntVector read(SdsInput in) throws IOException {
            long length = in.readLong();
            int width = in.readInt();
            if (width < 1 || width > 64) throw new IOException("bad integer vector width " + width);
            in.readLong(); // raw bitvector bit length (derivable)
            long[] words = in.readLongs(in.readLong());
            if ((double) length * width > words.length * 64.0 + 0.5) throw new IOException("integer vector shorter than declared");
            return new IntVector(width, length, words);
        }

        long get(long i) {
            long bit = i * width;
            int w = (int) (bit >>> 6);
            int s = (int) (bit & 63);
            long v = words[w] >>> s;
            if (s + width > 64) v |= words[w + 1] << (64 - s);
            return width == 64 ? v : v & ((1L << width) - 1);
        }
    }

    /**
     * Elias-Fano sparse bitvector, decoded eagerly into the sorted positions of its set bits.
     * (Fine for node counts into the tens of millions; a lazy select can replace it if needed.)
     */
    record SparseVector(long universe, long[] ones) {
        static SparseVector read(SdsInput in) throws IOException {
            long universe = in.readLong();
            // high part: BitVector = ones, raw vector, three optional support structures
            long highOnes = in.readLong();
            in.readLong(); // raw bit length
            long[] high = in.readLongs(in.readLong());
            for (int i = 0; i < 3; i++) in.skipElements(in.readLong());
            IntVector low = IntVector.read(in);
            if (low.length() != highOnes) throw new IOException("sparse vector low/high size mismatch");
            long[] out = new long[(int) highOnes];
            int k = 0;
            for (int wi = 0; wi < high.length && k < out.length; wi++) {
                long word = high[wi];
                while (word != 0 && k < out.length) {
                    long p = (long) wi * 64 + Long.numberOfTrailingZeros(word);
                    out[k] = low.get(k) + ((p - k) << low.width());
                    k++;
                    word &= word - 1;
                }
            }
            if (k != out.length) throw new IOException("sparse vector truncated");
            return new SparseVector(universe, out);
        }
    }

    /** Concatenated strings with an alphabet-compacted body (the GBWT {@code StringArray}). */
    static final class StringArray {
        private final byte[] chars;
        private final long[] starts;

        private StringArray(byte[] chars, long[] starts) {
            this.chars = chars;
            this.starts = starts;
        }

        static StringArray read(SdsInput in) throws IOException {
            SparseVector index = SparseVector.read(in);
            byte[] alphabet = in.readPaddedBytes(in.readLong());
            IntVector body = IntVector.read(in);
            if (body.length() > Integer.MAX_VALUE - 8) throw new IOException("string array too large");
            byte[] chars = new byte[(int) body.length()];
            for (int i = 0; i < chars.length; i++) {
                long c = body.get(i);
                if (c >= alphabet.length) throw new IOException("string array symbol outside alphabet");
                chars[i] = alphabet[(int) c];
            }
            return new StringArray(chars, index.ones());
        }

        int size() {
            return starts.length;
        }

        int start(int i) {
            return (int) starts[i];
        }

        int end(int i) {
            return i + 1 < starts.length ? (int) starts[i + 1] : chars.length;
        }

        int length(int i) {
            return end(i) - start(i);
        }

        byte[] bytes() {
            return chars;
        }

        String get(int i) {
            return new String(chars, start(i), length(i), StandardCharsets.UTF_8);
        }
    }

    /** Names plus the permutation that sorts them (only the names are needed here). */
    record Dictionary(StringArray strings) {
        static Dictionary read(SdsInput in) throws IOException {
            StringArray s = StringArray.read(in);
            IntVector.read(in); // sorted_ids
            return new Dictionary(s);
        }
    }
}

package panographics.model;

import java.util.Arrays;

/** A small open-addressing map from non-negative int keys to int values (missing keys give -1). */
final class IntIntMap {
    private int[] keys, vals;
    private int size, mask;

    IntIntMap(int expected) {
        int cap = Integer.highestOneBit(Math.max(4, expected * 2 - 1)) << 1;
        keys = new int[cap];
        vals = new int[cap];
        Arrays.fill(keys, -1);
        mask = cap - 1;
    }

    private static int mix(int k) {
        int h = k * 0x9E3779B9;
        return h ^ (h >>> 16);
    }

    int get(int k) {
        for (int i = mix(k) & mask; ; i = (i + 1) & mask) {
            int kk = keys[i];
            if (kk == k) return vals[i];
            if (kk == -1) return -1;
        }
    }

    /** Stores {@code v} under {@code k} unless {@code k} is already there. */
    void putIfAbsent(int k, int v) {
        if ((size + 1) * 2 > keys.length) grow();
        for (int i = mix(k) & mask; ; i = (i + 1) & mask) {
            int kk = keys[i];
            if (kk == k) return;
            if (kk == -1) {
                keys[i] = k;
                vals[i] = v;
                size++;
                return;
            }
        }
    }

    private void grow() {
        int[] ok = keys, ov = vals;
        keys = new int[ok.length * 2];
        vals = new int[ok.length * 2];
        Arrays.fill(keys, -1);
        mask = keys.length - 1;
        size = 0;
        for (int i = 0; i < ok.length; i++) if (ok[i] != -1) putIfAbsent(ok[i], ov[i]);
    }
}

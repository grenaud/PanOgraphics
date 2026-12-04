package panographics.model;

import java.util.Arrays;

/** Node labels by id. Ids are positive. */
public final class NodeTable {
    private byte[][] seq;
    private int maxId;

    public NodeTable(int capacity) {
        seq = new byte[Math.max(16, capacity + 1)][];
    }

    public int maxId() { return maxId; }

    public boolean has(int id) { return id > 0 && id < seq.length && seq[id] != null; }

    public void put(int id, byte[] s) {
        if (id <= 0) throw new IllegalArgumentException("node id must be positive: " + id);
        if (id >= seq.length) seq = Arrays.copyOf(seq, Math.max(id + 1, seq.length * 2));
        seq[id] = s;
        maxId = Math.max(maxId, id);
    }


    public int length(int id) { return seq[id].length; }

    public byte[] forward(int id) { return seq[id]; }

    /** Appends the label of a handle, in its orientation, to {@code sb}. */
    public void append(int handle, StringBuilder sb) {
        byte[] s = seq[handle >>> 1];
        if ((handle & 1) == 0) for (byte b : s) sb.append((char) b);
        else for (int i = s.length - 1; i >= 0; i--) sb.append(complement((char) s[i]));
    }

    public int walkLength(int[] walk) {
        int n = 0;
        for (int h : walk) n += seq[h >>> 1].length;
        return n;
    }

    public String spell(int[] walk) {
        StringBuilder sb = new StringBuilder();
        for (int h : walk) append(h, sb);
        return sb.toString();
    }

    public static char complement(char c) {
        switch (c) {
            case 'A': return 'T';
            case 'C': return 'G';
            case 'G': return 'C';
            case 'T': return 'A';
            case 'a': return 't';
            case 'c': return 'g';
            case 'g': return 'c';
            case 't': return 'a';
            default: return c;
        }
    }
}

package panographics.ui;

import panographics.model.*;

import javax.swing.*;
import javax.swing.border.EmptyBorder;
import java.awt.*;

/**
 * The focus haplotype as a list of mutations from the backbone (HaploGrep style: {@code 263G 315.1C 523d}), read
 * only; the text can be selected and copied.
 */
public final class MutationsPane extends JPanel {
    private final Session ed;
    private final JTextArea area = new JTextArea();
    private final JLabel status = new JLabel(" "), tip = new JLabel();
    private final javax.swing.Timer refreshTimer;

    public MutationsPane(Session ed) {
        super(new BorderLayout());
        this.ed = ed;
        area.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 13));
        area.setLineWrap(true);
        area.setWrapStyleWord(true);
        area.setEditable(false);
        area.setBorder(new EmptyBorder(8, 10, 8, 10));
        area.setBackground(new Color(0x1E1B2E));
        area.setForeground(new Color(0xEDE7FF));
        area.setCaretColor(Color.WHITE);
        area.setSelectionColor(new Color(0x5B4F99));
        JScrollPane sp = new JScrollPane(area);
        sp.setBorder(null);
        add(sp, BorderLayout.CENTER);
        status.setBorder(new EmptyBorder(6, 10, 6, 10));
        status.setFont(status.getFont().deriveFont(12f));
        status.setForeground(Theme.PANEL_HEAD);
        add(status, BorderLayout.SOUTH);
        tip.setBorder(new EmptyBorder(6, 10, 6, 10));
        tip.setFont(tip.getFont().deriveFont(11f));
        add(tip, BorderLayout.NORTH);
        refreshTimer = new javax.swing.Timer(120, e -> refresh());
        refreshTimer.setRepeats(false);
        ed.onModel(refreshTimer::restart);
        ed.onSelection(refreshTimer::restart);
        refresh();
    }

    private void refresh() {
        Pangenome p = ed.pg();
        Haplotype f = ed.focus();
        int h = ed.focusIndex();
        if (h < 0) {
            area.setText("");
            tip.setText("<html><div style='width:280px'>Select one haplotype to see its mutations here.</div></html>");
            status.setText(" ");
            return;
        }
        tip.setText("<html><div style='width:280px'><b>" + f.name() + "</b> relative to the backbone <b>" + p.backboneName()
                + "</b>, positions in " + p.numbering() + " numbering.</div></html>");
        StringBuilder sb = new StringBuilder();
        int n = 0;
        for (Notation.Token t : Notation.describe(p, h)) {
            if (sb.length() > 0) sb.append(' ');
            sb.append(t.text());
            n++;
        }
        area.setText(sb.toString());
        area.setCaretPosition(0);
        status.setText(n + (n == 1 ? " mutation" : " mutations"));
    }
}

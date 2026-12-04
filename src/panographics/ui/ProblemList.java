package panographics.ui;

import panographics.model.Session;
import panographics.model.Problem;

import javax.swing.*;
import javax.swing.border.EmptyBorder;
import java.awt.*;

/** What is wrong (red) or worth knowing (amber), in plain words. Click to jump to the culprit. */
public final class ProblemList extends JPanel {
    private final DefaultListModel<Problem> model = new DefaultListModel<>();
    private final JLabel header = new JLabel();

    public ProblemList(Session ed, GooTrack track) {
        super(new BorderLayout());
        JList<Problem> list = new JList<>(model);
        list.setCellRenderer((l, v, i, sel, foc) -> {
            JLabel c = new JLabel("<html><div style='width:250px'>" + (v.error() ? "<font color='#B3261E'>●</font> " : "<font color='#C77700'>●</font> ")
                    + v.message() + "</div></html>");
            c.setBorder(new EmptyBorder(3, 6, 3, 6));
            c.setOpaque(true);
            c.setBackground(sel ? new Color(0xE8E2FF) : Color.WHITE);
            return c;
        });
        list.addListSelectionListener(e -> {
            Problem p = list.getSelectedValue();
            if (e.getValueIsAdjusting() || p == null) return;
            if (p.hap() >= 0 && p.hap() < ed.pg().hapCount()) ed.selectHap(p.hap());
            if (p.site() >= 0 && p.site() < ed.pg().siteCount()) {
                ed.selectSite(p.site(), -1);
                track.showRange(ed.pg().siteStart(p.site()) - 40, Math.min(ed.pg().siteEnd(p.site()), ed.pg().siteStart(p.site()) + 400) + 40);
            }
        });
        header.setBorder(new EmptyBorder(6, 10, 6, 10));
        header.setFont(header.getFont().deriveFont(Font.BOLD, 12f));
        add(header, BorderLayout.NORTH);
        JScrollPane sp = new JScrollPane(list);
        sp.setBorder(null);
        add(sp, BorderLayout.CENTER);
        javax.swing.Timer t = new javax.swing.Timer(150, e -> {
            model.clear();
            for (Problem p : ed.problems()) model.addElement(p);
            long errs = ed.errorCount();
            header.setText(errs == 0 ? "✓ No problems — every haplotype is a complete path" : "Problems (" + errs + ")");
            header.setForeground(errs == 0 ? Theme.OK : Theme.BAD);
        });
        t.setRepeats(false);
        ed.onModel(t::restart);
        t.start();
    }
}

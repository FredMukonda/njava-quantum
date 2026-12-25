package njava.quantum;

import java.awt.Color;
import java.util.*;
import njava.Plot;
import org.knowm.xchart.XYChart;
import org.knowm.xchart.internal.chartpart.Chart;
import org.knowm.xchart.style.Styler;

/** Charts and the tables that belong to them. */
final class QChart {
    private QChart() {}
    static final Color[] COLORS = {Plot.BLUE, Plot.ORANGE, Plot.GREEN, new Color(120, 80, 170), new Color(0, 150, 160), Plot.RED, Plot.GREY};

    static XYChart panel(String title, String x, String y) { XYChart c = Plot.small(title, x, y); c.getStyler().setYAxisDecimalPattern("#,##0.###"); return c; }

    static Plot.Figure figure(String title, int cols, List<XYChart> c) { return Plot.show(title, (c.size() + cols - 1) / cols, cols, c.toArray(new Chart<?, ?>[0])); }

    static void line(XYChart c, String n, double[] x, double[] y, Color col, float w) { Plot.ser(c, n, nudge(x), y, col, false).setLineWidth(w); }

    /** XChart puts a tick on every point when all x are whole numbers. */
    private static double[] nudge(double[] x) { double[] a = x.clone(); int e = a.length - 1; if (e > 0) { a[0] += 1e-7; a[e] -= 1e-7; } return a; }

    static void zero(XYChart c, double a, double b) { var s = Plot.ser(c, "zero", new double[]{a - 1e-7, b + 1e-7}, new double[]{0, 0}, Plot.GREY, false); s.setLineWidth(1f); s.setShowInLegend(false); }

    static double[][][][] quantiles(double[][][][] all, double lo, double hi) {
        int H = all[0].length, n = all[0][0].length, m = all[0][0][0].length;
        double[][][][] q = new double[2][H][n][m];
        double[] v = new double[all.length];
        for (int h = 0; h < H; h++) for (int i = 0; i < n; i++) for (int j = 0; j < m; j++) {
            for (int b = 0; b < v.length; b++) v[b] = all[b][h][i][j];
            q[0][h][i][j] = La.quantile(v, lo); q[1][h][i][j] = La.quantile(v, hi);
        }
        return q;
    }

    static double[] steps(int from, int n) { double[] x = new double[n]; for (int i = 0; i < n; i++) x[i] = from + i; return x; }

    static QTable irf(String title, String model, String[] vars, String[] src, double[][][] r, double[][][][] band, String note) {
        int H = r.length - 1;
        QTable t = new QTable(title).decimals(3).fact("model", model).fact("sources", "one standard deviation each" + (band != null ? "; chart with 90% range" : ""));
        String[] hd = new String[vars.length + 2]; hd[0] = "source"; hd[1] = "period"; System.arraycopy(vars, 0, hd, 2, vars.length);
        t.head(hd);
        for (int j = 0; j < src.length; j++) for (int h = 0; h <= H; h++) {
            if (h > 4 && h % 4 != 0 && h != H) continue;
            Object[] row = new Object[hd.length]; row[0] = h == 0 ? src[j] : ""; row[1] = h;
            for (int i = 0; i < vars.length; i++) row[i + 2] = r[h][i][j];
            t.row(row);
        }
        if (!note.isEmpty()) t.read(note);
        t.chart = () -> {
            List<XYChart> l = new ArrayList<>();
            int mm = Math.min(6, src.length), nn = Math.min(6, vars.length);
            double[] x = steps(0, H + 1);
            for (int i = 0; i < nn; i++) for (int j = 0; j < mm; j++) {
                XYChart c = panel(njava.Stats.shorten(src[j], 16) + " -> " + njava.Stats.shorten(vars[i], 14), "", "");
                if (band != null) Plot.band(c, "90% range", nudge(x), pick(band[0], i, j), pick(band[1], i, j), Plot.BLUE);
                zero(c, 0, H); line(c, "response", x, pick(r, i, j), Plot.BLUE, 2f);
                c.getStyler().setXAxisDecimalPattern("0"); c.getStyler().setLegendVisible(false);
                l.add(c);
            }
            return figure(title, mm, l);
        };
        return t;
    }

    /** One panel for each variable, one line for each start. */
    static QTable policy(String title, String[] vars, String[] starts, double[][][] r) {
        int H = r.length - 1; String[] hd = new String[starts.length + 2]; hd[0] = "variable"; hd[1] = "period"; System.arraycopy(starts, 0, hd, 2, starts.length);
        QTable t = new QTable(title).decimals(3).fact("numbers", "path with the shock minus path without it").head(hd);
        for (int i = 0; i < vars.length; i++) {
            double[][] m = new double[H + 1][];
            for (int h = 0; h <= H; h++) { m[h] = r[h][i]; if (h > 4 && h % 4 != 0 && h != H) continue; Object[] w = new Object[hd.length]; w[0] = h == 0 ? vars[i] : ""; w[1] = h; for (int a = 0; a < starts.length; a++) w[a + 2] = r[h][i][a]; t.row(w); }
            t.put(vars[i], m);
        }
        t.chart = () -> {
            List<XYChart> l = new ArrayList<>(); double[] x = steps(0, H + 1);
            for (int i = 0; i < vars.length; i++) {
                XYChart c = panel(vars[i], "", ""); zero(c, 0, H);
                for (int a = 0; a < Math.min(COLORS.length, starts.length); a++) line(c, starts[a], x, pick(r, i, a), COLORS[a], 2f);
                c.getStyler().setXAxisDecimalPattern("0"); c.getStyler().setLegendVisible(i == 0); if (i == 0) Plot.compactLegend(c, Styler.LegendPosition.InsideNE);
                l.add(c);
            }
            return figure(title, vars.length <= 3 ? vars.length : 2, l);
        };
        return t;
    }

    static double[] pick(double[][][] r, int i, int j) { double[] v = new double[r.length]; for (int h = 0; h < v.length; h++) v[h] = r[h][i][j]; return v; }

    static QTable shares(String title, String[] vars, String[] src, double[][][] r, int h) {
        double[][] v = new double[vars.length][src.length];
        for (double[][] m : r) for (int i = 0; i < v.length; i++) for (int j = 0; j < src.length; j++) v[i][j] += m[i][j] * m[i][j];
        String[] hd = new String[src.length + 1]; hd[0] = "series"; System.arraycopy(src, 0, hd, 1, src.length);
        QTable t = new QTable(title).decimals(1).fact("horizon", h + " periods").fact("numbers", "percent of the forecast variance").head(hd);
        for (int i = 0; i < v.length; i++) {
            double sum = Arrays.stream(v[i]).sum(); Object[] row = new Object[src.length + 1]; row[0] = vars[i];
            for (int j = 0; j < src.length; j++) { v[i][j] = sum > 0 ? 100 * v[i][j] / sum : 0; row[j + 1] = v[i][j]; }
            t.row(row);
        }
        return t.put("shares", v);
    }

    static QTable forecast(String title, QData d, double[][] m, double[][] se) {
        int h = m.length, n = d.names.length, T = d.x.length;
        double step = T > 1 ? (d.time[T - 1] - d.time[0]) / (T - 1) : 1;
        String[] hd = new String[3 * n + 1]; hd[0] = "period";
        for (int j = 0; j < n; j++) { hd[3 * j + 1] = d.names[j]; hd[3 * j + 2] = "low"; hd[3 * j + 3] = "high"; }
        QTable t = new QTable(title).decimals(3).fact("range", "90%").head(hd).put("mean", m).put("sd", se);
        double[][] lo = new double[n][h + 1], hi = new double[n][h + 1], mid = new double[n][h + 1];
        double[] x = new double[h + 1];
        x[0] = d.time[T - 1];
        for (int j = 0; j < n; j++) lo[j][0] = hi[j][0] = mid[j][0] = d.x[T - 1][j];
        for (int i = 0; i < h; i++) {
            Object[] r = new Object[hd.length]; r[0] = "+" + (i + 1); x[i + 1] = x[0] + step * (i + 1);
            for (int j = 0; j < n; j++) { mid[j][i + 1] = m[i][j]; lo[j][i + 1] = m[i][j] - 1.645 * se[i][j]; hi[j][i + 1] = m[i][j] + 1.645 * se[i][j]; r[3 * j + 1] = m[i][j]; r[3 * j + 2] = lo[j][i + 1]; r[3 * j + 3] = hi[j][i + 1]; }
            t.row(r);
        }
        t.chart = () -> {
            List<XYChart> l = new ArrayList<>();
            int from = Math.max(0, T - Math.max(30, 5 * h));
            for (int j = 0; j < n; j++) {
                XYChart c = panel(d.names[j], "", "");
                Plot.band(c, "90% range", x, lo[j], hi[j], Plot.ORANGE);
                line(c, "data", Arrays.copyOfRange(d.time, from, T), Arrays.copyOfRange(d.col(d.names[j]), from, T), Plot.BLUE, 1.6f);
                line(c, "expected path", x, mid[j], Plot.ORANGE, 2f);
                c.getStyler().setXAxisDecimalPattern("0"); Plot.compactLegend(c, Styler.LegendPosition.InsideNW);
                l.add(c);
            }
            return figure(title, n <= 3 ? 1 : 2, l);
        };
        return t;
    }
}

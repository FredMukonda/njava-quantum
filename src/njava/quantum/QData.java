package njava.quantum;

import java.nio.file.*;
import java.util.*;
import java.util.function.DoubleUnaryOperator;
import njava.Data;
import tech.tablesaw.api.*;

/** Several time series side by side: one row per date, one column per series. Every change gives a new object, so steps can be chained. */
public final class QData {
    /** Values, [row][series]. */
    public final double[][] x;
    public final String[] names;
    /** Decimal years when they are known, otherwise 1, 2, 3, ... */
    public final double[] time;

    QData(double[][] x, String[] names, double[] time) {
        if (x.length == 0 || x[0].length == 0) throw new IllegalArgumentException("quantum: there are no observations left.");
        this.x = x; this.names = names;
        if (time == null) { time = new double[x.length]; for (int i = 0; i < time.length; i++) time[i] = i + 1; }
        this.time = time;
    }

    /** From arrays of the same length: of("growth inflation", g, p). Rows with a missing value are dropped. */
    public static QData of(String names, double[]... series) {
        String[] nm = words(names);
        if (nm.length != series.length) throw new IllegalArgumentException("quantum: " + nm.length + " names for " + series.length + " series.");
        double[][] x = new double[series[0].length][nm.length];
        for (int j = 0; j < nm.length; j++) {
            if (series[j].length != x.length) throw new IllegalArgumentException("quantum: the series have different lengths.");
            for (int i = 0; i < x.length; i++) x[i][j] = series[j][i];
        }
        return new QData(x, nm, null).complete();
    }

    /** From a table, for example of the wdi, imf, macrozm or freddata packages: of(table, "growth inflation"). A column called year gives the time. */
    public static QData of(Table t, String columns) {
        String[] nm = words(columns);
        double[][] x = new double[t.rowCount()][nm.length];
        for (int j = 0; j < nm.length; j++) { double[] c = Data.col(t, nm[j]); for (int i = 0; i < x.length; i++) x[i][j] = c[i]; }
        double[] time = null;
        for (var c : t.columns()) {
            if (c instanceof NumericColumn<?> && c.name().equalsIgnoreCase("year")) time = Data.col(t, c.name());
            if (c instanceof DateColumn d) { time = new double[x.length]; for (int i = 0; i < time.length; i++) time[i] = d.get(i) == null ? Double.NaN : d.get(i).getYear() + (d.get(i).getDayOfYear() - 1) / 365.25; }
        }
        return new QData(x, nm, time).complete();
    }

    /** Reads a csv file: a full path, or the name of a file that comes with the package. A first column year, quarter (1984Q1) or month (1984M01) gives the time. */
    public static QData read(String file) {
        try {
            Path p = Path.of(file);
            if (!Files.isRegularFile(p)) p = Path.of("data").resolve(file);
            if (!Files.isRegularFile(p)) try { p = njava.Pkg.dataDir("quantum").resolve(file); } catch (RuntimeException e) { p = Path.of(file); }
            if (!Files.isRegularFile(p)) throw new IllegalArgumentException("quantum: cannot find " + file + ". Give the full path, with / between folders.");
            List<String> l = new ArrayList<>(Files.readAllLines(p));
            l.removeIf(String::isBlank);
            String[] h = l.get(0).replace("\"", "").replace("\ufeff", "").split(",");
            int from = h[0].equalsIgnoreCase("year") || h[0].equalsIgnoreCase("quarter") || h[0].equalsIgnoreCase("month") ? 1 : 0;
            double[][] x = new double[l.size() - 1][h.length - from];
            double[] time = from == 1 ? new double[x.length] : null;
            for (int i = 0; i < x.length; i++) {
                String[] r = l.get(i + 1).split(",", -1);
                if (from == 1) time[i] = r[0].contains("Q") ? Double.parseDouble(r[0].substring(0, 4)) + (Double.parseDouble(r[0].substring(5)) - 1) / 4 : r[0].contains("M") ? Double.parseDouble(r[0].substring(0, 4)) + (Double.parseDouble(r[0].substring(5)) - 1) / 12 : Double.parseDouble(r[0]);
                for (int j = 0; j < x[i].length; j++) { String v = j + from < r.length ? r[j + from].strip() : ""; x[i][j] = v.isEmpty() || v.equals("NA") ? Double.NaN : Double.parseDouble(v); }
            }
            return new QData(x, Arrays.copyOfRange(h, from, h.length), time);
        } catch (java.io.IOException e) { throw new IllegalArgumentException("quantum: cannot read " + file + ": " + e.getMessage()); }
    }

    static String[] words(String s) { return s.strip().split("[\\s,]+"); }

    int index(String n) {
        for (int j = 0; j < names.length; j++) if (names[j].equalsIgnoreCase(n)) return j;
        throw new IllegalArgumentException("quantum: there is no series called " + n + ". There are: " + String.join(", ", names) + ".");
    }

    /** One series. */
    public double[] col(String name) { return La.col(x, index(name)); }

    /** The named series only, in this order, without the rows that have a missing value. */
    public QData cols(String list) {
        String[] nm = words(list);
        double[][] y = new double[x.length][nm.length];
        for (int j = 0; j < nm.length; j++) { int c = index(nm[j]); for (int i = 0; i < y.length; i++) y[i][j] = x[i][c]; }
        return new QData(y, nm, time).complete();
    }

    /** The dates from..to, both included: between(1984, 2004.75). */
    public QData between(double from, double to) {
        List<double[]> r = new ArrayList<>(); List<Double> t = new ArrayList<>();
        for (int i = 0; i < x.length; i++) if (time[i] >= from - 1e-9 && time[i] <= to + 1e-9) { r.add(x[i].clone()); t.add(time[i]); }
        return new QData(r.toArray(new double[0][]), names, t.stream().mapToDouble(d -> d).toArray());
    }

    /** Changes one series: with("inflation", v -> 100 * Math.log(1 + v / 100)). */
    public QData with(String name, DoubleUnaryOperator f) {
        double[][] y = La.copy(x); int j = index(name);
        for (double[] r : y) r[j] = f.applyAsDouble(r[j]);
        return new QData(y, names, time);
    }

    /** Replaces one series by 100 times its change in logs (growth in percent). The first row is lost. */
    public QData growth(String name) {
        int j = index(name);
        double[][] y = new double[x.length - 1][];
        for (int i = 0; i < y.length; i++) { y[i] = x[i + 1].clone(); y[i][j] = 100 * Math.log(x[i + 1][j] / x[i][j]); }
        return new QData(y, names, Arrays.copyOfRange(time, 1, time.length));
    }

    /** Replaces one series by its change on the period before. The first row is lost. */
    public QData change(String name) {
        int j = index(name); double[][] y = new double[x.length - 1][];
        for (int i = 0; i < y.length; i++) { y[i] = x[i + 1].clone(); y[i][j] = x[i + 1][j] - x[i][j]; }
        return new QData(y, names, Arrays.copyOfRange(time, 1, time.length));
    }

    /** Takes the regular season out of a quarterly or monthly series: every quarter or month gets the same average. */
    public QData season(String name, int perYear) {
        int j = index(name); double[][] y = La.copy(x); double[] s = new double[perYear], c = new double[perYear]; double all = 0;
        for (int i = 0; i < y.length; i++) { int q = part(i, perYear); s[q] += y[i][j]; c[q]++; all += y[i][j] / y.length; }
        for (int i = 0; i < y.length; i++) { int q = part(i, perYear); y[i][j] += all - s[q] / c[q]; }
        return new QData(y, names, time);
    }

    private int part(int i, int perYear) { return (int) Math.floorMod(Math.round((time[i] - Math.floor(time[i])) * perYear), (long) perYear); }

    /** Gives a series another name: rename("gdp", "y"). */
    public QData rename(String from, String to) { String[] nm = names.clone(); nm[index(from)] = to; return new QData(x, nm, time); }

    /** Replaces a positive series by its gap: 100 times its log in deviation from a trend line of the given order (1 straight, 2 curved). */
    public QData gap(String name, int order) {
        int j = index(name), T = x.length; double[][] X = new double[T][order + 1], Y = new double[T][1];
        for (int t = 0; t < T; t++) { Y[t][0] = 100 * Math.log(x[t][j]); for (int k = 0; k <= order; k++) X[t][k] = Math.pow(2.0 * t / (T - 1) - 1, k); }
        double[][] e = La.ols(X, Y).res(), y = La.copy(x); for (int t = 0; t < T; t++) y[t][j] = e[t][0];
        return new QData(y, names, time);
    }

    /** Changes one series with a formula of your own, for example apply("pi", v -> 100 * Math.log(1 + v / 100)). */
    public QData apply(String name, java.util.function.DoubleUnaryOperator f) {
        int j = index(name); double[][] y = La.copy(x); for (double[] r : y) r[j] = f.applyAsDouble(r[j]);
        return new QData(y, names, time);
    }

    QData complete() {
        List<double[]> r = new ArrayList<>(); List<Double> t = new ArrayList<>();
        for (int i = 0; i < x.length; i++) { boolean ok = true; for (double v : x[i]) ok &= Double.isFinite(v); if (ok) { r.add(x[i]); t.add(time[i]); } }
        return new QData(r.toArray(new double[0][]), names, t.stream().mapToDouble(d -> d).toArray());
    }

    String span() { return x.length + " dates, " + when(time[0]) + " to " + when(time[time.length - 1]); }

    String date(double t) { return when(t); }

    private String when(double t) {
        if (t < 1000) return String.valueOf(Math.round(t));
        double f = t - Math.floor(t);
        boolean year = true;
        for (double v : time) year &= Math.abs(v - Math.rint(v)) < 1e-9;
        boolean month = false; for (double v : time) { double q = (v - Math.floor(v)) * 4; month |= Math.abs(q - Math.rint(q)) > 0.05; }
        if (month && !year) { int m = (int) Math.round(t * 12); return m / 12 + "M" + (m % 12 < 9 ? "0" : "") + (m % 12 + 1); }
        return year ? String.valueOf(Math.round(t)) : (int) Math.floor(t + 1e-9) + "Q" + (int) (Math.round(f * 4) + 1);
    }

    @Override public String toString() { return "QData: " + String.join(", ", names) + " (" + span() + ")"; }
}

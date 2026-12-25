package njava.quantum;

import java.util.*;
import njava.Out;
import njava.Plot;
import org.hipparchus.linear.*;
import org.knowm.xchart.XYChart;
import org.knowm.xchart.style.Styler;

/**
 * One series as a quantum particle in a potential. The Hamiltonian is H = -D d2/dx2 + D (W'^2 - W''), with W = V/2 and V the market potential.
 * The lowest energy is zero, the square of its wave function exp(-V/2) is the long-run distribution, and exp(-H) carries the series from one date to
 * the next. The higher energies are the speeds at which news is forgotten. Shapes of V:
 * <ul><li>oscillator: a spring that pulls back to one value (Orrell); the same as a linear autoregression</li>
 * <li>supplydemand: V = d exp(-a u) + s exp(b u): demand resists low values, supply resists high values (Baaquie, statistical microeconomics)</li>
 * <li>doublewell: a quartic potential that can have two valleys; the series tunnels from one to the other (two regimes)</li></ul>
 */
public final class QPotential {
    public final QData data;
    public final String shape;
    /** Parameters of the potential in standardised units, and D, the size of the quantum fluctuations, last. */
    public final double[] parameters;
    public final double logLik;
    final double mean, sd;
    private final double[] u;                   // observations, standardised
    private final Levels lv;
    private static final int GRID = 161, COARSE = 81;

    /** Energies and wave functions on the grid. */
    static final class Levels { double lo, h, D; double[] v, e; double[][] phi; }

    QPotential(QData d, String name, String shape) {
        data = d.cols(name); this.shape = shape.toLowerCase(Locale.ROOT).replace(" ", "").replace("-", "");
        double[] y = data.col(name);
        mean = njava.Stats.mean(y); sd = njava.Stats.sd(y);
        if (y.length < 20) throw new IllegalArgumentException("quantum: " + y.length + " dates are too few. Use 20 or more.");
        if (!(sd > 0)) throw new IllegalArgumentException("quantum: " + name + " does not change.");
        u = new double[y.length]; double mn = 0, mx = 0, r1 = 0;
        for (int i = 0; i < u.length; i++) { u[i] = (y[i] - mean) / sd; mn = Math.min(mn, u[i]); mx = Math.max(mx, u[i]); if (i > 0) r1 += u[i] * u[i - 1] / u.length; }
        double lo = mn - 2, hi = mx + 2, k = -Math.log(Math.min(0.95, Math.max(0.1, r1)));
        double[][] start = switch (this.shape) {
            case "oscillator" -> new double[][]{{0, 0, Math.log(k)}};
            case "supplydemand" -> new double[][]{{0, 0, 0, 0, Math.log(k)}, {0, 0.7, 0, -0.7, Math.log(k)}, {0, -0.7, 0, 0.7, Math.log(k)}};
            case "doublewell" -> new double[][]{{0, 0.5, 0, -4, Math.log(k)}, {0, -1, 0, -1, Math.log(k)}, {0.3, -0.5, -0.3, -2, Math.log(k)}};
            default -> throw new IllegalArgumentException("quantum: the shapes are oscillator, supplydemand and doublewell, not " + shape + ".");
        };
        double[] best = null; double fb = Double.POSITIVE_INFINITY;
        double[][] fits = Arrays.stream(start).parallel().map(s -> Search.min(q -> -like(q, lo, hi, COARSE), s, 0.4, 4)).toArray(double[][]::new);
        for (double[] q : fits) { double f = -like(q, lo, hi, COARSE); if (f < fb) { fb = f; best = q; } }
        if (best == null) throw new IllegalStateException("quantum: no potential of this shape fits " + name + ".");
        best = Search.min(q -> -like(q, lo, hi, GRID), best, 0.05, 1); fb = -like(best, lo, hi, GRID);          // the last steps on the fine grid
        lv = solve(best, lo, hi, GRID); logLik = -fb - (u.length - 1) * Math.log(sd);
        parameters = natural(best);
    }

    private double potential(double[] q, double x) {
        return switch (shape) {
            case "oscillator" -> 0.5 * Math.exp(q[1]) * (x - q[0]) * (x - q[0]);
            case "supplydemand" -> Math.exp(q[0] - Math.exp(q[1]) * x) + Math.exp(q[2] + Math.exp(q[3]) * x);
            default -> q[0] * x + q[1] * x * x + q[2] * x * x * x + Math.exp(q[3]) * x * x * x * x;
        };
    }

    private double[] natural(double[] q) {
        double[] r = q.clone(); r[r.length - 1] = Math.exp(q[q.length - 1]);
        if (shape.equals("oscillator")) r[1] = Math.exp(q[1]);
        else if (shape.equals("supplydemand")) for (int i = 0; i < 4; i++) r[i] = Math.exp(q[i]);
        else r[3] = Math.exp(q[3]);
        return r;
    }

    private Levels solve(double[] q, double lo, double hi, int GRID) {
        Levels l = new Levels(); l.lo = lo; l.h = (hi - lo) / (GRID - 1); l.D = Math.exp(q[q.length - 1]);
        if (!(l.D < 1e3) || l.D < 1e-5) return null;
        l.v = new double[GRID]; double mn = Double.POSITIVE_INFINITY;
        for (int i = 0; i < GRID; i++) { l.v[i] = potential(q, lo + i * l.h); if (Double.isNaN(l.v[i])) return null; mn = Math.min(mn, l.v[i]); }
        for (int i = 0; i < GRID; i++) l.v[i] = Math.min(l.v[i] - mn, 400);
        double[] dg = new double[GRID], off = new double[GRID - 1]; double r = l.D / (l.h * l.h);
        for (int i = 0; i < GRID - 1; i++) { off[i] = -r; double g = Math.exp(Math.max(-300, Math.min(300, (l.v[i + 1] - l.v[i]) / 2))); dg[i] += r / g; dg[i + 1] += r * g; }
        try {
            var e = new EigenDecompositionSymmetric(dg, off);
            double[] ev = e.getEigenvalues(); int m = 0;
            Integer[] o = new Integer[GRID]; for (int i = 0; i < GRID; i++) o[i] = i;
            Arrays.sort(o, Comparator.comparingDouble(i -> ev[i]));
            while (m < GRID && (m < 4 || ev[o[m]] < 40)) m++;
            l.e = new double[m]; l.phi = new double[m][];
            for (int k = 0; k < m; k++) { l.e[k] = k == 0 ? 0 : ev[o[k]]; l.phi[k] = e.getEigenvector(o[k]).toArray(); }
        } catch (RuntimeException ex) { return null; }
        if (l.phi[0][GRID / 2] < 0) for (int i = 0; i < GRID; i++) l.phi[0][i] = -l.phi[0][i];
        return l;
    }

    private static double at(double[] f, Levels l, double x) {                 // cubic interpolation between grid points
        double p = (x - l.lo) / l.h; int i = Math.max(1, Math.min(f.length - 3, (int) p)); double t = p - i;
        double a = f[i - 1], b = f[i], c = f[i + 1], d = f[i + 2];
        return b + 0.5 * t * (c - a + t * (2 * a - 5 * b + 4 * c - d + t * (3 * (b - c) + d - a)));
    }

    /** Density of x1 one or more periods after x0. */
    private static double kernel(Levels l, double x0, double x1, double t) {
        double g0 = at(l.phi[0], l, x0), s = 0;
        if (!(g0 > 1e-12)) return 0;
        for (int k = 0; k < l.e.length; k++) { double w = Math.exp(-l.e[k] * t); if (w < 1e-16) break; s += w * at(l.phi[k], l, x0) * at(l.phi[k], l, x1); }
        return s * at(l.phi[0], l, x1) / g0 / l.h;
    }

    private double like(double[] q, double lo, double hi, int grid) {
        Levels l = solve(q, lo, hi, grid);
        if (l == null) return Double.NEGATIVE_INFINITY;
        double[][] f = new double[l.e.length][u.length];
        for (int k = 0; k < f.length; k++) for (int i = 0; i < u.length; i++) f[k][i] = at(l.phi[k], l, u[i]);
        double s = 0;
        for (int i = 1; i < u.length; i++) {
            double p = 0; for (int k = 0; k < f.length; k++) p += Math.exp(-l.e[k]) * f[k][i] * f[k][i - 1];
            p *= f[0][i] / f[0][i - 1] / l.h;
            if (!(p > 1e-300)) return Double.NEGATIVE_INFINITY;
            s += Math.log(p);
        }
        return s;
    }

    /** The first energies; the lowest is always 0. */
    public double[] energies() { return lv.e.clone(); }

    /** The values of the series at which the potential is lowest: the prices (or rates) at rest. Two values mean two regimes. */
    public double[] valleys() {
        List<Double> r = new ArrayList<>();
        for (int i = 1; i < GRID - 1; i++) if (lv.v[i] < lv.v[i - 1] && lv.v[i] <= lv.v[i + 1]) {
            double den = lv.v[i - 1] - 2 * lv.v[i] + lv.v[i + 1], sh = den > 0 ? 0.5 * (lv.v[i - 1] - lv.v[i + 1]) / den : 0;
            r.add(mean + sd * (lv.lo + (i + sh) * lv.h));
        }
        return r.stream().mapToDouble(d -> d).toArray();
    }

    /** Density of the series h periods ahead at the values x, given that it is at the value from. */
    public double[] density(double from, int h, double[] x) {
        double[] r = new double[x.length];
        for (int i = 0; i < r.length; i++) { double v = (x[i] - mean) / sd; r[i] = v < lv.lo || v > lv.lo + lv.h * (GRID - 1) ? 0 : Math.max(0, kernel(lv, (from - mean) / sd, v, h)) / sd; }
        return r;
    }

    public double aic() { return -2 * logLik + 2 * parameters.length; }

    public QPotential show() { System.out.println(table().text()); return this; }

    QTable table() {
        String[] nm = switch (shape) { case "oscillator" -> new String[]{"centre", "stiffness", "D"}; case "supplydemand" -> new String[]{"demand d", "demand a", "supply s", "supply b", "D"}; default -> new String[]{"c1", "c2", "c3", "c4", "D"}; };
        QTable t = new QTable("Quantum potential: " + shape).decimals(3).fact("series", data.names[0]).fact("data", data.span()).fact("log likelihood", Out.f(logLik, 3)).fact("AIC", Out.f(aic(), 3));
        double[] v = valleys();
        for (double x : v) t.fact("lowest potential at", Out.f(x, 3));
        t.head("parameter", "value"); for (int i = 0; i < nm.length; i++) t.row(nm[i], parameters[i]);
        int m = Math.min(5, lv.e.length); double[][] e = new double[m][2]; String[] rn = new String[m];
        for (int i = 0; i < m; i++) { rn[i] = "level " + i; e[i][0] = lv.e[i]; e[i][1] = i == 0 ? Double.NaN : Math.log(2) / lv.e[i]; }
        t.print("Energy levels", rn, new String[]{"energy", "half-life"}, e);
        t.read(v.length > 1 ? "two valleys: the series has two regimes and tunnels between them. The slowest memory lasts about " + Out.f(1 / lv.e[1], 1) + " periods."
            : "one valley: the series is pulled back to " + Out.f(v.length == 0 ? mean : v[0], 2) + ". Half of a disturbance is gone after about " + Out.f(Math.log(2) / lv.e[1], 1) + " periods.");
        return t;
    }

    /** The potential with its energy levels, and the long-run distribution (the square of the lowest wave function) with the data. */
    public Plot.Figure plot() {
        int m = 0; double[] x = new double[GRID], v = new double[GRID], g = new double[GRID];
        for (int i = 0; i < GRID; i++) { double p = lv.phi[0][i] * lv.phi[0][i] / lv.h / sd; if (lv.v[i] < 12) { x[m] = mean + sd * (lv.lo + i * lv.h); v[m] = lv.v[i]; g[m++] = p; } }
        x = Arrays.copyOf(x, m); v = Arrays.copyOf(v, m); g = Arrays.copyOf(g, m);
        XYChart a = QChart.panel("potential V", data.names[0], ""), b = QChart.panel("long-run distribution", data.names[0], "");
        QChart.line(a, "potential", x, v, Plot.BLUE, 2f);
        int bins = Math.max(8, Math.min(24, (int) Math.sqrt(u.length) * 2)); double lo = x[0], w = (x[m - 1] - lo) / bins;
        double[] hx = new double[2 * bins], hy = new double[2 * bins];
        for (int i = 0; i < bins; i++) { hx[2 * i] = lo + i * w + 1e-9; hx[2 * i + 1] = lo + (i + 1) * w; }
        for (double z : u) { int i = Math.max(0, Math.min(bins - 1, (int) ((mean + sd * z - lo) / w))); hy[2 * i] += 1 / (w * u.length); hy[2 * i + 1] = hy[2 * i]; }
        Plot.band(b, "data", hx, new double[2 * bins], hy, Plot.GREY);
        QChart.line(b, "square of the wave function", x, g, Plot.ORANGE, 2f);
        Plot.compactLegend(b, Styler.LegendPosition.InsideNE); a.getStyler().setLegendVisible(false);
        return QChart.figure("Quantum potential of " + data.names[0] + " (" + shape + ")", 2, List.of(a, b));
    }

    /** All shapes on the same series. The lowest AIC is best. */
    static QTable compare(QData d, String name) {
        QTable t = new QTable("Which potential fits " + name + "?").decimals(3).fact("data", d.cols(name).span()).head("shape", "parameters", "log likelihood", "AIC", "valleys", "half-life");
        double best = Double.POSITIVE_INFINITY; String w = "";
        for (String s : new String[]{"oscillator", "supplydemand", "doublewell"}) {
            QPotential p = new QPotential(d, name, s);
            t.row(s, p.parameters.length, p.logLik, p.aic(), p.valleys().length, Math.log(2) / p.lv.e[1]); t.put(s, p.aic());
            if (p.aic() < best) { best = p.aic(); w = s; }
        }
        return t.read("the lowest AIC has the " + w + (w.equals("oscillator") ? ": a linear model is enough." : ": the pull back is not linear."));
    }

    @Override public String toString() { return "Quantum potential of " + data.names[0] + ", " + shape + " (type .show() for the report)"; }
}

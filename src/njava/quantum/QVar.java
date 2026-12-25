package njava.quantum;

import java.util.*;
import njava.Out;
import org.hipparchus.linear.*;

/**
 * The quantum VAR: several series described by the action of a path integral instead of by regressions.
 * A path x of the economy has the weight exp(-A[x]), with the lattice action
 * <pre>A = 1/2 sum over t of  x' G x  +  (dx)' V (dx)  +  (ddx)' L (ddx)  +  currents</pre>
 * G is the potential, V the velocity term, L the acceleration term (Baaquie), and the currents are antisymmetric terms x(t)' B x(t-k) that
 * give time a direction. All sums over paths are Gaussian integrals, so they are exact. The parameters are calibrated, as Baaquie does, by
 * making the propagator (the correlator of the path integral) equal to the correlator of the data at the lags 0 to p.
 */
public final class QVar {
    public final QData data;
    /** Order of the action: 1 velocity, 2 velocity and acceleration, more: higher derivatives. */
    public final int order;
    /** True when the action has no currents: the past and the future then look the same. */
    public final boolean reversible;
    final int n, T;
    final double[] mean, sd;
    final double[][][] c;              // action, standardised series: c[0], and c[k] between x(t) and x(t-k)
    final double[][][] a;              // transfer matrices, standardised
    final double[][] s;                // covariance of the one-step amplitude, standardised
    private double[][][] bootA; private double[][][] bootS;
    private long bootSeed = 1;

    QVar(QData d, int p, boolean reversible) {
        data = d; order = p; this.reversible = reversible; n = d.names.length; T = d.x.length;
        if (p < 1) throw new IllegalArgumentException("quantum: the order of the action must be 1 or more.");
        if (T < n * p + n + 5) throw new IllegalArgumentException("quantum: " + T + " dates are too few for " + n + " series and order " + p + ".");
        mean = La.means(d.x); sd = new double[n];
        for (int j = 0; j < n; j++) { for (double[] r : d.x) sd[j] += (r[j] - mean[j]) * (r[j] - mean[j]) / T; sd[j] = Math.sqrt(sd[j]); if (!(sd[j] > 0)) throw new IllegalArgumentException("quantum: " + d.names[j] + " does not change."); }
        double[][] z = new double[T][n];
        for (int t = 0; t < T; t++) for (int j = 0; j < n; j++) z[t][j] = (d.x[t][j] - mean[j]) / sd[j];
        double[][][] f = factor(correlators(z, p, reversible));
        a = Arrays.copyOf(f, p); s = f[p];
        c = action(a, s);
    }

    static double[][][] correlators(double[][] z, int p, boolean sym) {
        int n = z[0].length;
        double[][][] g = new double[p + 1][n][n];
        for (int k = 0; k <= p; k++) for (int t = k; t < z.length; t++) for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) g[k][i][j] += z[t][i] * z[t - k][j] / z.length;
        if (sym) for (int k = 1; k <= p; k++) g[k] = La.lin(0.5, g[k], 0.5, La.t(g[k]));
        return g;
    }

    /** The transfer matrices and the one-step covariance whose propagator equals g at lags 0..p. This is the unique stationary point of the partition function. */
    static double[][][] factor(double[][][] g) {
        int p = g.length - 1, n = g[0].length;
        double[][] big = new double[n * p][n * p], r = new double[n][n * p];
        for (int k = 0; k < p; k++) for (int l = 0; l < p; l++) {
            double[][] b = l >= k ? g[l - k] : La.t(g[k - l]);                 // E x(t-1-k) x(t-1-l)'
            for (int i = 0; i < n; i++) System.arraycopy(b[i], 0, big[k * n + i], l * n, n);
        }
        for (int k = 0; k < p; k++) for (int i = 0; i < n; i++) System.arraycopy(g[k + 1][i], 0, r[i], k * n, n);
        double[][] w = La.mul(r, La.invSpd(big));
        double[][][] out = new double[p + 1][][];
        for (int k = 0; k < p; k++) out[k] = La.cols(w, k * n, (k + 1) * n);
        double[][] v = La.sub(g[0], La.mul(w, La.t(r)));
        out[p] = La.lin(0.5, v, 0.5, La.t(v));
        return out;
    }

    static double[][][] action(double[][][] a, double[][] s) {
        int p = a.length, n = s.length;
        double[][] w = La.invSpd(s);
        double[][][] b = new double[p + 1][][], c = new double[p + 1][n][n];
        b[0] = La.eye(n);
        for (int k = 1; k <= p; k++) b[k] = La.scale(a[k - 1], -1);
        for (int k = 0; k <= p; k++) for (int j = 0; j + k <= p; j++) c[k] = La.add(c[k], La.mul(La.t(b[j]), w, b[j + k]));
        return c;
    }

    /** The propagator from the action by the Fourier integral of the inverse kernel, at lags 0..h. */
    static double[][][] fourier(double[][][] c, int h) {
        int n = c[0].length, N = 4096;
        double[][][] g = new double[h + 1][n][n];
        for (int m = 0; m <= N / 2; m++) {
            double w = 2 * Math.PI * m / N, mult = (m == 0 || m == N / 2 ? 1.0 : 2.0) / N;
            CMat.Inverse inv = kernel(c, w).inverse();
            if (inv == null) throw new IllegalStateException("quantum: the action has no lowest value.");
            for (int k = 0; k <= h; k++) { double cs = Math.cos(w * k), sn = Math.sin(w * k); for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) g[k][i][j] += mult * (inv.inv().re[i][j] * cs - inv.inv().im[i][j] * sn); }
        }
        return g;
    }

    static CMat kernel(double[][][] c, double w) {
        int n = c[0].length;
        double[][] re = La.copy(c[0]), im = new double[n][n];
        for (int k = 1; k < c.length; k++) for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
            re[i][j] += Math.cos(w * k) * (c[k][i][j] + c[k][j][i]);
            im[i][j] += Math.sin(w * k) * (c[k][j][i] - c[k][i][j]);
        }
        return new CMat(re, im);
    }

    // ------------------------------------------------------------------ results

    /** Log likelihood: the log of the weight of the observed path divided by the sum over all paths. */
    public double logLik() { return -0.5 * T * (n * Math.log(2 * Math.PI) + La.logdet(s) + n) - T * Arrays.stream(sd).map(Math::log).sum(); }

    public double aic() { return -2 * logLik() + 2.0 * count(); }
    private int count() { return n * (n + 1) / 2 + order * (reversible ? n * (n + 1) / 2 : n * n); }

    /** The term of the action with the k-th derivative (0 potential, 1 velocity, 2 acceleration), for series divided by their standard deviations. */
    public double[][] term(int k) {
        if (k < 0 || k > order) throw new IllegalArgumentException("quantum: the action has the terms 0 to " + order + ".");
        double[][][] left = new double[order + 1][][];
        for (int j = 0; j <= order; j++) left[j] = La.lin(0.5, c[j], 0.5, La.t(c[j]));
        for (int m = order; ; m--) {
            double[][] d = La.scale(left[m], m % 2 == 0 ? 1 : -1);
            if (m == k) return d;
            for (int j = 0; j <= m; j++) left[j] = La.lin(1, left[j], -(j % 2 == 0 ? 1 : -1) * binom(2 * m, m + j), d);
        }
    }

    private static double binom(int a, int b) { double r = 1; for (int i = 1; i <= b; i++) r = r * (a - b + i) / i; return r; }

    /** The current at lag k: the antisymmetric part of the action, which is zero when the process looks the same backwards. */
    public double[][] current(int k) { return La.lin(0.5, c[k], -0.5, La.t(c[k])); }

    /** The transfer matrix of lag k in the units of the data: the coefficients of the VAR that belongs to the action. */
    public double[][] transfer(int k) { double[][] r = La.copy(a[k - 1]); for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) r[i][j] *= sd[i] / sd[j]; return r; }

    /** Covariance of the one-step amplitude in the units of the data. */
    public double[][] covariance() { double[][] r = La.copy(s); for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) r[i][j] *= sd[i] * sd[j]; return r; }

    /** The propagator G(h) = E x(t) x(t-h)' at lags 0..h, computed from the action. [lag][series][series], units of the data. */
    public double[][][] propagator(int h) {
        double[][][] g = fourier(c, h);
        for (double[][] m : g) for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) m[i][j] *= sd[i] * sd[j];
        return g;
    }

    /** The report. */
    public QVar show() { System.out.println(table().text()); return this; }

    QTable table() {
        QTable t = new QTable("Quantum VAR: the action").decimals(3).fact("series", String.join(", ", data.names)).fact("data", data.span())
            .fact("action", terms() + (reversible ? ", no currents (reversible)" : ", currents")).fact("log likelihood", Out.f(logLik(), 3)).fact("AIC", Out.f(aic(), 3));
        String[] nm = {"Potential", "Velocity", "Acceleration"};
        for (int k = 0; k <= order; k++) t.print((k < 3 ? nm[k] : "Derivative " + k) + " (series in standard deviations)", data.names, data.names, term(k));
        if (!reversible) for (int k = 1; k <= order; k++) t.print("Current, lag " + k, data.names, data.names, current(k));
        Mode m = modes()[0];
        t.read("the slowest movement has energy " + Out.f(m.energy, 3) + ": half of a disturbance is gone after " + Out.f(Math.log(2) / m.energy, 1) + " periods.");
        return t;
    }

    private String terms() { return order == 1 ? "potential, velocity" : order == 2 ? "potential, velocity, acceleration" : "potential and derivatives 1 to " + order; }

    record Mode(double energy, double angle) {}

    Mode[] modes() { return modes(La.companion(a)); }

    static Mode[] modes(double[][] m) {
        var e = new EigenDecompositionNonSymmetric(MatrixUtils.createRealMatrix(m)).getEigenvalues();
        List<Mode> l = new ArrayList<>();
        for (var z : e) { double r = z.norm(); if (r > 1e-8 && z.getImaginary() >= -1e-12) l.add(new Mode(-Math.log(r), Math.abs(Math.atan2(z.getImaginary(), z.getReal())))); }
        l.sort(Comparator.comparingDouble(Mode::energy));
        return l.toArray(new Mode[0]);
    }

    /** The excitation energies: how fast each movement dies out, and the length of its cycle. */
    public QTable energies() { return energies("Energy levels of the quantum VAR", modes()); }

    static QTable energies(String title, Mode[] m) {
        QTable t = new QTable(title).decimals(3).head("level", "energy", "half-life", "cycle");
        for (int i = 0; i < Math.min(12, m.length); i++) t.row(i + 1, m[i].energy, Math.log(2) / m[i].energy, m[i].angle < 1e-6 ? "none" : Out.f(2 * Math.PI / m[i].angle, 1));
        return t.read("the energy is the rate at which a movement fades per period. A cycle is its length in periods.");
    }

    /** Likelihood ratio test of the arrow of time: are the currents needed? */
    public QTable arrowOfTime() {
        QVar r = new QVar(data, order, true), f = new QVar(data, order, false);
        double lr = 2 * (f.logLik() - r.logLik()); int df = order * n * (n - 1) / 2;
        if (df == 0) throw new IllegalArgumentException("quantum: one series alone has no currents. Use two or more.");
        double p = La.chi2p(lr, df);
        return new QTable("Test of the arrow of time").fact("null hypothesis", "no currents: the paths look the same forwards and backwards").decimals(3)
            .head("LR", "df", "p-value", "AIC with currents", "AIC without").row(lr, df, p, f.aic(), r.aic()).put("LR", lr).put("p-value", p)
            .read(p < 0.05 ? "time has a direction in these data: some series lead others." : "the data do not show a direction of time: no series clearly leads another.");
    }

    /**
     * Quantum entanglement in the ground state. The wave function whose square is the distribution of the series at one date is
     * Gaussian. Its reduced state for one series is mixed when the series is tied to the others; the von Neumann entropy measures by how much.
     */
    public QTable entanglement() {
        double[][] g = fourier(c, 0)[0], w = La.invSpd(g);
        QTable t = new QTable("Entanglement of each series with the others").decimals(3).head("series", "R-sq on others", "entropy", "purity");
        double[] e = new double[n];
        for (int i = 0; i < n; i++) { double nu = 0.5 * Math.sqrt(Math.max(1, g[i][i] * w[i][i])); e[i] = entropy(nu); t.row(data.names[i], 1 - 1 / (g[i][i] * w[i][i]), e[i], 0.5 / nu); }
        int b = 0; for (int i = 0; i < n; i++) if (e[i] > e[b]) b = i;
        return t.put("entropy", new double[][]{e}).read("entropy 0 and purity 1 mean that a series stands alone. " + data.names[b] + " is tied to the others the most.\nThis is same-date correlation in quantum terms, not proof of a quantum effect.");
    }

    static double entropy(double nu) { return nu < 0.5 + 1e-12 ? 0 : (nu + 0.5) * Math.log(nu + 0.5) - (nu - 0.5) * Math.log(nu - 0.5); }

    static double[][][] responses(double[][][] a, double[][] s, int h) {
        int p = a.length, n = s.length;
        double[][][] r = new double[h + 1][n][n];
        r[0] = La.cholOrFail(s, "one-step covariance");
        for (int i = 1; i <= h; i++) for (int k = 1; k <= Math.min(p, i); k++) r[i] = La.add(r[i], La.mul(a[k - 1], r[i - k]));
        return r;
    }

    /** Responses [period][series][source], units of the data. */
    public double[][][] response(int h) { return scaled(responses(a, s, h)); }

    private double[][][] scaled(double[][][] r) { for (double[][] m : r) for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) m[i][j] *= sd[i]; return r; }

    /**
     * How the expected path answers a source J that is switched on for one period: the derivative of the generating functional. Sources are one
     * standard deviation and are ordered as the series (a source moves its own series and those after it in the same period).
     */
    public QTable irf(int h) { return irf(h, 300, 1); }

    /** The same with the number of bootstrap paths for the 90% bands (0: no bands) and the seed. */
    public QTable irf(int h, int paths, long seed) {
        double[][][] r = response(h);
        double[][][][] band = null;
        if (paths > 0) {
            boot(paths, seed);
            double[][][][] all = new double[paths][][][];
            for (int b = 0; b < paths; b++) all[b] = scaled(responses(Arrays.copyOf(bootA(b), order), bootS[b], h));
            band = QChart.quantiles(all, 0.05, 0.95);
        }
        return QChart.irf("Responses of the expected path to a source", "Quantum VAR, " + terms(), data.names, data.names, r, band, "");
    }

    private double[][][] bootA(int b) { double[][][] m = new double[order][][]; for (int k = 0; k < order; k++) m[k] = La.cols(bootA[b], k * n, (k + 1) * n); return m; }

    private void boot(int paths, long seed) {
        if (bootA != null && bootA.length == paths && bootSeed == seed) return;
        Random rnd = new Random(seed); bootSeed = seed;
        bootA = new double[paths][][]; bootS = new double[paths][][];
        double[][] l = La.chol(s);
        for (int b = 0; b < paths; b++) {
            double[][][] f = factor(correlators(La.center(path(a, l, T, rnd)), order, reversible));
            bootA[b] = La.cbind(Arrays.copyOf(f, order)); bootS[b] = f[order];
        }
    }

    private static double[][] path(double[][][] a, double[][] l, int T, Random rnd) {
        int n = l.length, burn = 200;
        double[][] z = new double[T + burn][n];
        for (int t = 0; t < z.length; t++) {
            double[] e = new double[n]; for (int i = 0; i < n; i++) e[i] = rnd.nextGaussian();
            z[t] = La.mul(l, e);
            for (int k = 1; k <= a.length && t - k >= 0; k++) { double[] v = La.mul(a[k - 1], z[t - k]); for (int i = 0; i < n; i++) z[t][i] += v[i]; }
        }
        return La.rows(z, burn, z.length);
    }

    /** Draws a random path of the economy with the weight exp(-A). */
    public QData simulate(int periods, long seed) {
        double[][] z = path(a, La.chol(s), periods, new Random(seed));
        for (double[] r : z) for (int j = 0; j < n; j++) r[j] = mean[j] + sd[j] * r[j];
        return new QData(z, data.names, null);
    }

    /** Share of each source in the forecast variance after h periods, percent. */
    public QTable varianceDecomposition(int h) { return QChart.shares("Variance decomposition, quantum VAR", data.names, data.names, response(h - 1), h); }

    /** The sum over all future paths that start from the observed past: expected path and 90% range. */
    public QTable forecast(int h) {
        double[][] z = new double[order + h][n];
        for (int i = 0; i < order; i++) for (int j = 0; j < n; j++) z[i][j] = (data.x[T - order + i][j] - mean[j]) / sd[j];
        for (int t = order; t < z.length; t++) for (int k = 1; k <= order; k++) { double[] v = La.mul(a[k - 1], z[t - k]); for (int j = 0; j < n; j++) z[t][j] += v[j]; }
        double[][][] r = response(h - 1);
        double[][] m = new double[h][n], se = new double[h][n];
        double[] acc = new double[n];
        for (int t = 0; t < h; t++) for (int j = 0; j < n; j++) { for (int q = 0; q < n; q++) acc[j] += r[t][j][q] * r[t][j][q]; m[t][j] = mean[j] + sd[j] * z[order + t][j]; se[t][j] = Math.sqrt(acc[j]); }
        return QChart.forecast("Forecast, quantum VAR", data, m, se);
    }

    /** Compares orders 1..most, with and without currents. The lowest AIC is best. */
    static QTable orders(QData d, int most) {
        QTable t = new QTable("Which action fits the data?").decimals(3).fact("series", String.join(", ", d.names)).fact("data", d.span()).head("highest term", "currents", "parameters", "log likelihood", "AIC");
        String[] nm = {"", "velocity", "acceleration", "third derivative", "fourth derivative"};
        double best = Double.POSITIVE_INFINITY; String say = ""; double bo = 1;
        for (int p = 1; p <= most; p++) for (int r = 0; r < (d.names.length > 1 ? 2 : 1); r++) {
            QVar q = new QVar(d, p, r == 1); String w = p < nm.length ? nm[p] : "derivative " + p;
            t.row(w, r == 0 && d.names.length > 1 ? "yes" : "no", q.count(), q.logLik(), q.aic());
            if (q.aic() < best) { best = q.aic(); bo = p; say = "the lowest AIC has the " + w + " as highest term, " + (r == 0 && d.names.length > 1 ? "with" : "without") + " currents."; }
        }
        return t.put("order", bo).read(say);
    }

    @Override public String toString() { return "Quantum VAR of " + String.join(", ", data.names) + ", " + terms() + " (type .show() for the report)"; }
}

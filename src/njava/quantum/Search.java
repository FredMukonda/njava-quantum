package njava.quantum;

import java.util.function.ToDoubleFunction;

/** Lowest value of a function without derivatives (Nelder and Mead, restarted), and a numerical Hessian. */
final class Search {
    private Search() {}

    static double[] min(ToDoubleFunction<double[]> f0, double[] x0, double step, int rounds) {
        ToDoubleFunction<double[]> f = x -> { double v = f0.applyAsDouble(x); return Double.isNaN(v) ? Double.POSITIVE_INFINITY : v; };
        double[] best = x0.clone(); double fb = f.applyAsDouble(best);
        for (int r = 0; r < rounds; r++) {
            double[] b = simplex(f, best, step / (1 + r)); double v = f.applyAsDouble(b);
            boolean small = fb - v < 1e-7 * (1 + Math.abs(v));
            if (v <= fb) { best = b; fb = v; }
            if (r > 0 && small) break;
        }
        return best;
    }

    private static double[] simplex(ToDoubleFunction<double[]> f, double[] x0, double step) {
        int n = x0.length;
        double[][] p = new double[n + 1][]; double[] v = new double[n + 1];
        for (int i = 0; i <= n; i++) { p[i] = x0.clone(); if (i > 0) p[i][i - 1] += step; v[i] = f.applyAsDouble(p[i]); }
        for (int it = 0; it < 400 * n; it++) {
            for (int i = 1; i <= n; i++) for (int j = i; j > 0 && v[j] < v[j - 1]; j--) { double a = v[j]; v[j] = v[j - 1]; v[j - 1] = a; double[] q = p[j]; p[j] = p[j - 1]; p[j - 1] = q; }
            if (v[n] - v[0] < 1e-9 * (1 + Math.abs(v[0]))) break;
            double[] c = new double[n];
            for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) c[j] += p[i][j] / n;
            double[] r = mix(c, p[n], -1); double fr = f.applyAsDouble(r);
            if (fr < v[0]) { double[] e = mix(c, p[n], -2); double fe = f.applyAsDouble(e); if (fe < fr) { p[n] = e; v[n] = fe; } else { p[n] = r; v[n] = fr; } }
            else if (fr < v[n - 1]) { p[n] = r; v[n] = fr; }
            else {
                double[] k = mix(c, fr < v[n] ? r : p[n], 0.5); double fk = f.applyAsDouble(k);
                if (fk < Math.min(fr, v[n])) { p[n] = k; v[n] = fk; }
                else for (int i = 1; i <= n; i++) { p[i] = mix(p[0], p[i], 0.5); v[i] = f.applyAsDouble(p[i]); }
            }
        }
        int b = 0; for (int i = 1; i <= n; i++) if (v[i] < v[b]) b = i;
        return p[b];
    }

    private static double[] mix(double[] c, double[] x, double w) { double[] r = new double[c.length]; for (int i = 0; i < r.length; i++) r[i] = c[i] + w * (x[i] - c[i]); return r; }

    static double[][] hessian(ToDoubleFunction<double[]> f, double[] x, double h) {
        int n = x.length; double[][] m = new double[n][n]; double f0 = f.applyAsDouble(x);
        for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
            if (i == j) m[i][i] = (at(f, x, i, h, i, 0) - 2 * f0 + at(f, x, i, -h, i, 0)) / (h * h);
            else m[i][j] = m[j][i] = (at(f, x, i, h, j, h) - at(f, x, i, h, j, -h) - at(f, x, i, -h, j, h) + at(f, x, i, -h, j, -h)) / (4 * h * h);
        }
        return m;
    }

    private static double at(ToDoubleFunction<double[]> f, double[] x, int i, double a, int j, double b) { double[] y = x.clone(); y[i] += a; y[j] += b; return f.applyAsDouble(y); }
}

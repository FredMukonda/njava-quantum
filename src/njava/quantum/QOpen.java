package njava.quantum;

import java.util.*;
import njava.Out;

/**
 * A small open economy as an open quantum system (density matrices and the partial trace: Hall, Quantum Theory for Mathematicians, chapter 19).
 * Home and world together are in the pure state whose squared wave function is the distribution of a VAR. Taking the partial trace over the
 * world leaves the density matrix of home, which is mixed when home is tied to the world. Its von Neumann entropy measures the tie.
 *
 * What this can and cannot add: the series of both sides can be seen at the same time, so everything that can be seen of home depends only on the diagonal of
 * its density matrix, which is the ordinary marginal distribution. For a Gaussian state the entropy is a function of the ordinary canonical correlations r:
 * <pre>S = sum of s(nu), nu = 1 / (2 sqrt(1 - r^2)), s(nu) = (nu + 1/2) log(nu + 1/2) - (nu - 1/2) log(nu - 1/2)</pre>
 * The class therefore reports the ordinary measures next to the quantum ones.
 */
public final class QOpen {
    public final QData data;
    public final int order;
    public final String[] home, world;
    /** True when home does not move the world. */
    public final boolean small;
    final int n, nw, nh, T;
    final double[] sd;
    final Fit fit, none;                                    // none: home without the world
    private Boot[] draws, chance; private int paths = 300; private long seed = 1;

    /** Transfer matrices, one-step covariance and one-step errors, world first; lr is T log det of the errors of home given the world today. */
    record Fit(double[][][] a, double[][] s, double lr, double[][] e) {}

    QOpen(QData d, int p, String homeNames, boolean small) {
        home = QData.words(homeNames); order = p; this.small = small; nh = home.length;
        List<String> w = new ArrayList<>(List.of(d.names)); for (String h : home) w.remove(d.names[d.index(h)]);
        if (w.isEmpty()) throw new IllegalArgumentException("quantum: name the home series only; the other series of the data are the world. Here all are home.");
        world = w.toArray(new String[0]); nw = world.length; n = nw + nh;
        data = d.cols(String.join(" ", world) + " " + String.join(" ", home)); T = data.x.length;
        if (p < 1) throw new IllegalArgumentException("quantum: the number of lags must be 1 or more.");
        if (T - p < n * p + nw + 10) throw new IllegalArgumentException("quantum: " + T + " dates are too few for " + n + " series and " + p + " lags.");
        double[][] z = La.center(data.x); sd = new double[n];
        for (int j = 0; j < n; j++) { for (double[] r : z) sd[j] += r[j] * r[j] / T; sd[j] = Math.sqrt(sd[j]); if (!(sd[j] > 0)) throw new IllegalArgumentException("quantum: " + data.names[j] + " does not change."); for (double[] r : z) r[j] /= sd[j]; }
        fit = fit(z, p, nw, small, true); none = fit(z, p, nw, small, false);
        if (radius(fit.a) >= 1) throw new IllegalArgumentException("quantum: the estimated system does not settle down. Use growth rates or changes instead of levels.");
    }

    // ------------------------------------------------------------------ estimation

    /** Least squares, which is also maximum likelihood here: the world on its own past (and on home's when home is not small), home on both pasts and on the world today. */
    static Fit fit(double[][] z, int p, int nw, boolean small, boolean linked) {
        int n = z[0].length, nh = n - nw, T = z.length - p;
        double[][] lag = new double[T][n * p + 1], y = new double[T][];
        for (int t = 0; t < T; t++) { y[t] = z[t + p]; lag[t][n * p] = 1; for (int k = 0; k < p; k++) System.arraycopy(z[t + p - 1 - k], 0, lag[t], k * n, n); }
        double[][] a = new double[n][n * p];
        boolean[] useW = new boolean[n * p + 1], useH = new boolean[n * p + 1];
        for (int c = 0; c <= n * p; c++) { boolean w = c < n * p && c % n < nw, one = c == n * p; useW[c] = one || w || !small && linked; useH[c] = one || !w || linked; }
        La.Ls ww = La.ols(pick(lag, useW), La.cols(y, 0, nw)); double[][] ew = ww.res(); put(a, ww.b(), useW, 0);
        double[][] sw = La.scale(La.cross(ew, ew), 1.0 / T), x = pick(lag, useH); if (linked) x = La.cbind(x, La.cols(y, 0, nw));
        La.Ls hh = La.ols(x, La.cols(y, nw, n)); double[][] eh = hh.res(), v = La.scale(La.cross(eh, eh), 1.0 / T), s = new double[n][n];
        put(a, hh.b(), useH, nw);
        for (int i = 0; i < nw; i++) for (int j = 0; j < nw; j++) s[i][j] = sw[i][j];
        for (int i = 0; i < nh; i++) for (int j = 0; j < nh; j++) s[nw + i][nw + j] = v[i][j];
        if (linked) {
            int from = x[0].length - nw; double[][] d = new double[nh][nw]; for (int i = 0; i < nh; i++) for (int j = 0; j < nw; j++) d[i][j] = hh.b()[from + j][i];
            for (int i = 0; i < nh; i++) for (int c = 0; c < n * p; c++) for (int j = 0; j < nw; j++) a[nw + i][c] += d[i][j] * a[j][c];
            double[][] ds = La.mul(d, sw), dsd = La.mul(ds, La.t(d));
            for (int i = 0; i < nh; i++) { for (int j = 0; j < nw; j++) s[nw + i][j] = s[j][nw + i] = ds[i][j]; for (int j = 0; j < nh; j++) s[nw + i][nw + j] += dsd[i][j]; }
        }
        double[][] e = new double[T][n];
        for (int t = 0; t < T; t++) {
            System.arraycopy(ew[t], 0, e[t], 0, nw); System.arraycopy(eh[t], 0, e[t], nw, nh);
            if (linked) for (int i = 0; i < nh; i++) for (int j = 0; j < nw; j++) e[t][nw + i] += hh.b()[x[0].length - nw + j][i] * ew[t][j];
        }
        double[][][] b = new double[p][][]; for (int k = 0; k < p; k++) b[k] = La.cols(a, k * n, (k + 1) * n);
        return new Fit(b, La.lin(0.5, s, 0.5, La.t(s)), T * La.logdet(v), e);
    }

    private static double[][] pick(double[][] x, boolean[] use) {
        int m = 0; for (boolean u : use) if (u) m++; double[][] r = new double[x.length][m];
        for (int t = 0; t < r.length; t++) for (int c = 0, k = 0; c < use.length; c++) if (use[c]) r[t][k++] = x[t][c];
        return r;
    }

    private static void put(double[][] a, double[][] b, boolean[] use, int row) { for (int c = 0, k = 0; c < use.length; c++) if (use[c]) { if (c < a[0].length) for (int i = 0; i < b[0].length; i++) a[row + i][c] = b[k][i]; k++; } }

    static double radius(double[][][] a) { double m = 0; for (double v : La.moduli(La.companion(a))) m = Math.max(m, v); return m; }

    /** The covariance at one date of the system, by doubling. */
    static double[][] stationary(double[][][] a, double[][] s) {
        int n = s.length; double[][] f = La.companion(a), q = new double[f.length][f.length]; for (int i = 0; i < n; i++) System.arraycopy(s[i], 0, q[i], 0, n);
        for (int k = 0; k < 60; k++) { double[][] add = La.mul(f, q, La.t(f)); q = La.add(q, add); f = La.mul(f, f); double m = 0; for (double[] r : f) for (double v : r) m = Math.max(m, Math.abs(v)); if (m < 1e-16) break; }
        return La.cols(La.rows(q, 0, n), 0, n);
    }

    // ------------------------------------------------------------------ the measures

    /** The entropy, the mutual information and the largest squared canonical correlation of a home block. */
    record Tie(double entropy, double information, double r2, double purity) {}

    /** From the products (home covariance) x (home block of the inverse of the covariance), whose eigenvalues are 1 / (1 - r^2). */
    static Tie tie(double[] eig, double weight) {
        double e = 0, m = 0, r = 0, p = 1;
        for (double v : eig) { v = Math.max(1, v); e += weight * QVar.entropy(0.5 * Math.sqrt(v)); m += weight * 0.5 * Math.log(v); r = Math.max(r, 1 - 1 / v); p *= Math.pow(v, -0.5 * weight); }
        return new Tie(e, m, r, p);
    }

    /** The state of the block "in" of a system with covariance g after the partial trace over the rest. */
    static Tie tie(double[][] g, int[] in) { double[][] w = La.invSpd(g); return tie(eig(sub(g, in), sub(w, in)), 1); }

    static double[][] sub(double[][] g, int[] in) { double[][] r = new double[in.length][in.length]; for (int i = 0; i < in.length; i++) for (int j = 0; j < in.length; j++) r[i][j] = g[in[i]][in[j]]; return r; }

    private static double[] eig(double[][] a, double[][] b) { double[][] l = La.chol(a); return La.symEig(La.mul(La.t(l), b, l)).values(); }

    private static double[][] real(CMat m, int from, int to) {
        int k = to - from; double[][] r = new double[2 * k][2 * k];
        for (int i = 0; i < k; i++) for (int j = 0; j < k; j++) { r[i][j] = r[i + k][j + k] = m.re[from + i][from + j]; r[i + k][j] = m.im[from + i][from + j]; r[i][j + k] = -m.im[from + i][from + j]; }
        return r;
    }

    private static final int N = 512;

    /** Per frequency: the tie of home and world, and the logs of the spectral determinants. */
    record Spectrum(double[] freq, double[] entropy, double[] information, double meanLogHome, double meanLogWorld) {}

    static Spectrum spectrum(Fit f, int nw) {
        int n = f.s.length, H = N / 2; double[][][] c = QVar.action(f.a, f.s); double[] w = new double[H], e = new double[H], m = new double[H]; double lh = 0, lw = 0;
        for (int i = 0; i < H; i++) {
            w[i] = Math.PI * (i + 0.5) / H; CMat k = QVar.kernel(c, w[i]); CMat g = k.inverse().inv();
            double[][] gh = real(g, nw, n), gw = real(g, 0, nw); Tie t = tie(eig(gh, real(k, nw, n)), 0.5);        // each root comes twice in the real form
            e[i] = t.entropy; m[i] = t.information; lh += 0.5 * La.logdet(gh) / H; lw += 0.5 * La.logdet(gw) / H;
        }
        return new Spectrum(w, e, m, lh, lw);
    }

    private static double mean(Spectrum s, double[] v, double from, double to) { double a = 0; for (int i = 0; i < v.length; i++) if (s.freq[i] >= from && s.freq[i] < to) a += v[i] / v.length; return a; }

    /** The dynamics of home alone after the partial trace: the covariance of its one-step errors when only home's own past is known (a long VAR with home's exact correlators). */
    static double[][] reduced(Fit f, int nw) {
        int n = f.s.length, p = f.a.length, q = 40; double[][] big = new double[n * p][n * p], F = La.companion(f.a); for (int i = 0; i < n; i++) System.arraycopy(f.s[i], 0, big[i], 0, n);
        double[][] g = La.copy(big), M = F; for (int k = 0; k < 60; k++) { double[][] add = La.mul(M, g, La.t(M)); g = La.add(g, add); M = La.mul(M, M); }
        double[][][] c = new double[q + 1][][]; for (int k = 0; k <= q; k++) { c[k] = La.cols(La.rows(g, nw, n), nw, n); g = La.mul(F, g); }
        return QVar.factor(c)[q];
    }

    /** World shares of the forecast variance, percent: [series at home][world series, then all of the world]. */
    static double[][] worldShares(Fit f, int nw, int h) {
        int n = f.s.length; double[][][] r = QVar.responses(f.a, f.s, h - 1); double[][] v = new double[n - nw][nw + 1];
        for (int i = nw; i < n; i++) { double all = 0; for (double[][] m : r) for (int j = 0; j < n; j++) { double q = m[i][j] * m[i][j]; all += q; if (j < nw) { v[i - nw][j] += q; v[i - nw][nw] += q; } } for (int j = 0; j <= nw; j++) v[i - nw][j] *= 100 / all; }
        return v;
    }

    private record Boot(Fit f, Tie[] ties, Spectrum sp, double lr) {}

    private Boot measure(Fit f, double lr) {
        double[][] g = stationary(f.a, f.s); Tie[] t = new Tie[nh + 1]; int[] all = new int[nh];
        for (int j = 0; j < nh; j++) { all[j] = nw + j; int[] in = new int[nw + 1]; for (int i = 0; i < nw; i++) in[i] = i; in[nw] = nw + j; t[j] = tie(sub(g, in), new int[]{nw}); }
        t[nh] = tie(g, all); return new Boot(f, t, spectrum(f, nw), lr);
    }

    /** Sets the number of simulated histories behind the ranges, and the seed. */
    public QOpen paths(int number, long seed) { if (number < 20) throw new IllegalArgumentException("quantum: use 20 paths or more."); paths = number; this.seed = seed; draws = chance = null; return this; }

    /** New histories: the errors are drawn again from those of the data, so fat tails stay. Without a link, home and the world draw their errors apart. */
    private Boot[] simulate(Fit truth, boolean linked, long sd) {
        Random r = new Random(sd); int M = truth.e.length, burn = 100; Boot[] b = new Boot[paths];
        for (int i = 0; i < paths; ) {
            double[][] z = new double[T + burn][n];
            for (int t = 0; t < z.length; t++) {
                double[] w = truth.e[r.nextInt(M)], h = linked ? w : truth.e[r.nextInt(M)]; System.arraycopy(w, 0, z[t], 0, nw); System.arraycopy(h, nw, z[t], nw, nh);
                for (int k = 1; k <= order && t - k >= 0; k++) { double[] v = La.mul(truth.a[k - 1], z[t - k]); for (int j = 0; j < n; j++) z[t][j] += v[j]; }
            }
            z = La.center(La.rows(z, burn, z.length)); Fit f = fit(z, order, nw, small, true); if (radius(f.a) >= 0.9999) continue;
            b[i++] = measure(f, fit(z, order, nw, small, false).lr - f.lr);
        }
        return b;
    }

    private Boot[] draws() { if (draws == null) draws = simulate(fit, true, seed); return draws; }
    /** Histories in which home and the world are not linked at all. */
    private Boot[] chance() { if (chance == null) chance = simulate(none, false, seed + 1); return chance; }

    private static double[] of(Boot[] b, java.util.function.ToDoubleFunction<Boot> f) { return Arrays.stream(b).mapToDouble(f).toArray(); }
    private static double average(double[] v) { return Arrays.stream(v).average().orElse(Double.NaN); }
    private static double p(double[] v, double x) { int k = 0; for (double a : v) if (a >= x) k++; return (k + 1.0) / (v.length + 1); }
    private String[] rows() { String[] r = Arrays.copyOf(home, nh + 1); r[nh] = nh == 2 ? "both" : "all of home"; return r; }
    private int lines() { return nh == 1 ? 1 : nh + 1; }

    // ------------------------------------------------------------------ results

    /** The report: how mixed is home after the partial trace over the world? */
    public QOpen show() { System.out.println(table().text()); return this; }

    /** Entropy and ordinary measures side by side, at one date and over the whole path. */
    public QTable table() {
        Boot now = measure(fit, none.lr - fit.lr); Boot[] ch = chance();
        QTable t = new QTable("Home after the partial trace over the world").decimals(3).fact("home", String.join(", ", home)).fact("world", String.join(", ", world)).fact("data", data.span()).fact("lags", String.valueOf(order))
            .fact("home moves the world", small ? "no (small open economy)" : "yes").head("state of", "entropy", "by chance", "purity", "R-sq", "information", "by chance ", "p-value");
        String[] nm = rows();
        for (int j = 0; j < lines(); j++) {
            int q = j; Tie a = now.ties[j]; double[] e = of(ch, b -> b.ties[q].entropy), m = of(ch, b -> b.ties[q].information);
            t.row(nm[j], a.entropy, average(e), a.purity, a.r2, a.information, average(m), p(m, a.information));
            t.put("entropy " + nm[j], a.entropy).put("information " + nm[j], a.information).put("R-sq " + nm[j], a.r2).put("p-value " + nm[j], p(m, a.information));
        }
        double E = mean(now.sp, now.sp.entropy, 0, 4), M = mean(now.sp, now.sp.information, 0, 4); double[] cuts = {4, 2 * Math.PI / 6, 2 * Math.PI / 32, 0}; String[] band = {"shorter than 6", "6 to 32", "longer than 32", "whole path"};
        double[][] v = new double[4][4];
        for (int b = 0; b < 3; b++) { double[] x = {mean(now.sp, now.sp.entropy, cuts[b + 1], cuts[b]), mean(now.sp, now.sp.information, cuts[b + 1], cuts[b])}; v[b] = new double[]{x[0], 100 * x[0] / E, x[1], 100 * x[1] / M}; }
        v[3] = new double[]{E, 100, M, 100};
        t.print("The whole path, per period, by length of the movement (periods)", band, new String[]{"entropy", "percent", "information", "percent"}, v).put("path", v).put("entropy rate", E).put("information rate", M);
        return t.read("entropy 0 and purity 1 would mean that home stands alone. The entropy is computed from the same correlations as the ordinary mutual information, so it holds no other facts. It makes weak ties look larger: compare it with the column by chance, which is what unlinked histories of this length give.");
    }

    /** The ordinary measure: how much of the forecast variance of each home series comes from the world after h periods. */
    public QTable world(int h) {
        double[][] now = worldShares(fit, nw, h); double[][][] d = new double[paths][][], c = new double[paths][][]; for (int b = 0; b < paths; b++) { d[b] = worldShares(draws()[b].f, nw, h); c[b] = worldShares(chance()[b].f, nw, h); }
        String[] hd = new String[nw + 6]; hd[0] = "series"; System.arraycopy(world, 0, hd, 1, nw); hd[nw + 1] = "all world"; hd[nw + 2] = "low"; hd[nw + 3] = "high"; hd[nw + 4] = "by chance"; hd[nw + 5] = "p-value";
        QTable t = new QTable("How much comes from the world?").decimals(1).fact("horizon", h + " periods").fact("numbers", "percent of the forecast variance; range 90%").head(hd).put("shares", now); double[][] rg = new double[nh][4];
        for (int i = 0; i < nh; i++) {
            double[] v = new double[paths], w = new double[paths]; for (int b = 0; b < paths; b++) { v[b] = d[b][i][nw]; w[b] = c[b][i][nw]; }
            double shift = average(v) - now[i][nw]; rg[i] = new double[]{Math.max(0, La.quantile(v, 0.05) - shift), Math.min(100, La.quantile(v, 0.95) - shift), average(w), p(w, now[i][nw])}; Object[] r = new Object[nw + 6]; r[0] = home[i]; for (int j = 0; j <= nw; j++) r[j + 1] = now[i][j]; for (int j = 0; j < 3; j++) r[nw + 2 + j] = rg[i][j]; r[nw + 5] = new QTable.Mark(rg[i][3], Out.f(rg[i][3], 3)); t.row(r);
        }
        return t.put("range", rg).read("the range is corrected for bias. By chance is the average share that this method finds in histories where home and the world are not linked. The split between the world series depends on their order in the data.");
    }

    /** The partial trace over time: what is lost when home is described by its own past only? And in which direction does the tie run (Geweke)? */
    public QTable partialTrace() {
        Boot now = measure(fit, none.lr - fit.lr); double[][] shh = La.cols(La.rows(fit.s, nw, n), nw, n), sww = La.cols(La.rows(fit.s, 0, nw), 0, nw);
        double lh = La.logdet(shh), lw = La.logdet(sww), l = La.logdet(fit.s), in = 0.5 * (now.sp.meanLogHome - lh), out = Math.max(0, 0.5 * (now.sp.meanLogWorld - lw)), same = 0.5 * (lh + lw - l), sum = in + out + same;
        QTable t = new QTable("Home with the world traced out").decimals(3).fact("numbers", "standard deviation of the error, one period ahead").head("series", "home's past only", "with the world's past", "world today too", "gain, percent");
        double[][] cond = La.sub(shh, La.mul(La.cols(La.rows(fit.s, nw, n), 0, nw), La.invSpd(sww), La.t(La.cols(La.rows(fit.s, nw, n), 0, nw))));
        double[][] err = new double[nh][3], alone = reduced(fit, nw);
        for (int j = 0; j < nh; j++) { double u = sd[nw + j]; err[j] = new double[]{u * Math.sqrt(alone[j][j]), u * Math.sqrt(shh[j][j]), u * Math.sqrt(cond[j][j])}; t.row(home[j], err[j][0], err[j][1], err[j][2], 100 * (1 - err[j][2] / err[j][0])); }
        double[] lr = of(chance(), Boot::lr); double p = p(lr, now.lr);
        t.print("Where the information per period comes from", new String[]{"world's past to home", "home's past to the world", "same period", "total"}, new String[]{"information", "percent"}, new double[][]{{in, 100 * in / sum}, {out, 100 * out / sum}, {same, 100 * same / sum}, {sum, 100}});
        return t.put("errors", err).put("to home", in).put("to world", out).put("same period", same).put("total", sum).put("LR", now.lr).put("p-value", p)
            .read("test that the world does not matter: LR " + Out.f(now.lr, 2) + ", p-value " + Out.f(p, 3) + " from simulated histories. " + (p < 0.05 ? "The world matters." : "The data do not show a link."));
    }

    /**
     * Pairs of one home and one world series after the partial trace over everything else. A pair is entangled when its partial transpose has a symplectic
     * value under 1/2. That takes a tie which is there both before and after allowing for the other series.
     */
    public QTable links() {
        double[][] g = stationary(fit.a, fit.s), w = La.invSpd(g); double[][] out = new double[nh * nw][3];
        QTable t = new QTable("Links between home and world, one pair at a time").decimals(3).head("home", "world", "correlation", "partial correlation", "log negativity");
        for (int i = 0, k = 0; i < nh; i++) for (int j = 0; j < nw; j++, k++) {
            int a = nw + i; out[k] = new double[]{g[a][j] / Math.sqrt(g[a][a] * g[j][j]), -w[a][j] / Math.sqrt(w[a][a] * w[j][j]), negativity(g, w, a, j)};
            t.row(home[i], world[j], out[k][0], out[k][1], out[k][2]);
        }
        return t.put("links", out).read("the negativity is above 0 only when the correlation and the partial correlation have the same sign and are strong enough together. It is computed from these two and the R-sq of each series, so it is another way to read them.");
    }

    static double negativity(double[][] g, double[][] w, int a, int b) {
        double[][] x = sub(g, new int[]{a, b}), y = La.scale(sub(w, new int[]{a, b}), 0.25); y[0][1] = -y[0][1]; y[1][0] = -y[1][0];
        double[] e = eig(x, y); double lo = Double.POSITIVE_INFINITY; for (double v : e) lo = Math.min(lo, v);
        return Math.max(0, -Math.log(2 * Math.sqrt(Math.max(lo, 1e-300))));
    }

    /** The entropy and the ordinary mutual information in a moving window. Does one ever say something the other does not? */
    public QTable rolling(int window) {
        if (window < 3 * n || window > T) throw new IllegalArgumentException("quantum: the window must be between " + 3 * n + " and " + T + " periods.");
        int m = T - window + 1; double[] e = new double[m], f = new double[m], x = new double[m]; int[] in = new int[nh]; for (int j = 0; j < nh; j++) in[j] = nw + j;
        for (int i = 0; i < m; i++) { Tie t = tie(La.cov(La.rows(data.x, i, i + window)), in); e[i] = t.entropy; f[i] = t.information; x[i] = data.time[i + window - 1]; }
        double[] re = La.rank(e), rf = La.rank(f); double r = njava.Stats.cor(re, rf); int top = 0, low = 0; for (int i = 1; i < m; i++) { if (e[i] > e[top]) top = i; if (e[i] < e[low]) low = i; }
        QTable t = new QTable("The tie over time: quantum and ordinary").decimals(3).fact("window", window + " periods").head("window ends", "entropy", "information");
        int step = Math.max(1, m / 12); for (int i = (m - 1) % step; i < m; i += step) t.row(data.date(x[i]), e[i], f[i]);
        t.put("entropy", new double[][]{e}).put("information", new double[][]{f}).put("rank correlation", r).read("rank correlation of the two measures: " + Out.f(r, 3) + ". The tie is closest in the window that ends in " + data.date(x[top]) + " and loosest in " + data.date(x[low]) + ".");
        t.chart = () -> { var c = QChart.panel("Tie of " + String.join(" and ", home) + " with the world", "end of the window", ""); QChart.line(c, "entropy (quantum)", x, e, njava.Plot.BLUE, 2.2f); QChart.line(c, "mutual information (ordinary)", x, f, njava.Plot.ORANGE, 2.2f); c.getStyler().setLegendVisible(true); njava.Plot.compactLegend(c, org.knowm.xchart.style.Styler.LegendPosition.InsideNE); return QChart.figure("The tie over time", 1, List.of(c)); };
        return t;
    }

    @Override public String toString() { return "Open quantum system: home " + String.join(", ", home) + ", world " + String.join(", ", world) + " (type .show() for the report)"; }
}

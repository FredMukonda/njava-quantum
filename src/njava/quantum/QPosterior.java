package njava.quantum;

import java.util.*;
import java.util.regex.*;
import java.util.stream.IntStream;
import njava.Out;
import org.hipparchus.special.Gamma;

/** The posterior of a quantum DSGE model: mode, Monte Carlo draws (Metropolis, two chains), and the evidence for hbar. */
public final class QPosterior {
    /** The model at the posterior median. */
    public final QDsge model;
    public final QData data;
    public final String[] names;
    /** Draws of the parameters, both chains one after the other, first quarter of each left out. */
    public final double[][] draws;
    /** Log marginal likelihood (Laplace approximation at the mode). */
    public final double logMarginal;
    public final double acceptance;
    /** Log marginal likelihood from the draws (modified harmonic mean of Geweke). */
    public final double logMarginalDraws;
    private final double[][] zd;                 // draws on the whole line, with the log posterior kernel last
    final double[] mode, rhat;
    private final Prior[] pr; private final int[] ix; private final QDsge base; private final int nDraws; private final long seed;

    record Prior(String name, String type, double a, double b, double mean, double sd) {
        static Prior of(String s) {
            Matcher m = Pattern.compile("\\s*(\\w+)\\s*~\\s*(\\w+)\\s*\\(\\s*([^,]+),\\s*([^)]+)\\)\\s*").matcher(s);
            if (!m.matches()) throw new IllegalArgumentException("quantum: write a prior as name ~ normal(mean, sd), not: " + s.strip());
            double u = Double.parseDouble(m.group(3).strip()), v = Double.parseDouble(m.group(4).strip()), a, b; String t = m.group(2).toLowerCase(Locale.ROOT);
            boolean bad = v <= 0;
            switch (t) {
                case "normal" -> { a = u; b = v; }
                case "gamma" -> { a = u * u / (v * v); b = v * v / u; bad |= u <= 0; }
                case "invgamma" -> { a = 2 + u * u / (v * v); b = u * (a - 1); bad |= u <= 0; }
                case "beta" -> { double q = u * (1 - u) / (v * v) - 1; a = u * q; b = (1 - u) * q; bad |= !(q > 0) || u <= 0 || u >= 1; }
                case "uniform" -> { a = u; b = v; bad = v <= u; u = (a + b) / 2; v = (b - a) / Math.sqrt(12); }
                default -> throw new IllegalArgumentException("quantum: the distributions are normal, gamma, beta, invgamma and uniform, not " + t + ".");
            }
            if (bad) throw new IllegalArgumentException("quantum: this prior is not possible: " + s.strip());
            return new Prior(m.group(1), t, a, b, u, v);
        }
        double log(double x) {
            return switch (type) {
                case "normal" -> -0.5 * Math.pow((x - a) / b, 2) - Math.log(b) - 0.5 * Math.log(2 * Math.PI);
                case "gamma" -> x <= 0 ? Double.NEGATIVE_INFINITY : (a - 1) * Math.log(x) - x / b - Gamma.logGamma(a) - a * Math.log(b);
                case "invgamma" -> x <= 0 ? Double.NEGATIVE_INFINITY : a * Math.log(b) - Gamma.logGamma(a) - (a + 1) * Math.log(x) - b / x;
                case "beta" -> x <= 0 || x >= 1 ? Double.NEGATIVE_INFINITY : (a - 1) * Math.log(x) + (b - 1) * Math.log(1 - x) + Gamma.logGamma(a + b) - Gamma.logGamma(a) - Gamma.logGamma(b);
                default -> x <= a || x >= b ? Double.NEGATIVE_INFINITY : -Math.log(b - a);
            };
        }
        double lo() { return type.equals("uniform") ? a : 0; }
        boolean boxed() { return type.equals("beta") || type.equals("uniform"); }
        double hi() { return type.equals("uniform") ? b : 1; }
        /** From the whole line to the range of the parameter, and the log of the slope. */
        double x(double z) { return type.equals("normal") ? z : boxed() ? lo() + (hi() - lo()) / (1 + Math.exp(-z)) : Math.exp(z); }
        double z(double x) { return type.equals("normal") ? x : boxed() ? Math.log((x - lo()) / (hi() - x)) : Math.log(x); }
        double slope(double z) { return type.equals("normal") ? 0 : boxed() ? Math.log(hi() - lo()) - z - 2 * Math.log1p(Math.exp(-z)) : z; }
    }

    QPosterior(QDsge q, QData d, String priors, int nDraws, long seed) {
        this(q, d, Arrays.stream(priors.split("[;\\n]+")).filter(s -> !s.isBlank()).map(Prior::of).toArray(Prior[]::new), nDraws, seed);
    }

    private QPosterior(QDsge q, QData d, Prior[] p, int nDraws, long seed) {
        base = q; data = d; pr = p; this.nDraws = nDraws; this.seed = seed;
        if (p.length == 0) throw new IllegalArgumentException("quantum: give at least one prior.");
        names = Arrays.stream(p).map(Prior::name).toArray(String[]::new); ix = Arrays.stream(names).mapToInt(q::parIndex).toArray();
        double[][] y = La.center(d.x); int[] obs = q.pick(String.join(" ", d.names)); int k = p.length;
        double[] z0 = new double[k]; for (int i = 0; i < k; i++) z0[i] = p[i].z(p[i].mean);
        java.util.function.ToDoubleFunction<double[]> neg = z -> -target(z, y, obs);
        if (Double.isInfinite(neg.applyAsDouble(z0))) {
            double[] w = new double[k]; for (int i = 0; i < k; i++) w[i] = p[i].z(q.par[ix[i]]);
            if (Arrays.stream(w).allMatch(Double::isFinite) && Double.isFinite(neg.applyAsDouble(w))) z0 = w;
            else throw new IllegalArgumentException("quantum: the likelihood is zero at the prior means. With hbar = 0 a model needs as many shocks as observed series; it also needs one stable path.");
        }
        double[] s0 = z0, s1 = z0.clone(); for (int i = 0; i < k; i++) s1[i] += p[i].type.equals("normal") ? 0.5 * p[i].sd : -0.7;
        double[][] st = Double.isFinite(neg.applyAsDouble(s1)) ? new double[][]{s0, s1} : new double[][]{s0};
        double[][] md = Arrays.stream(st).parallel().map(s -> Search.min(neg, s, 0.25, 8)).toArray(double[][]::new);
        double[] zm = md[0]; for (double[] c : md) if (neg.applyAsDouble(c) < neg.applyAsDouble(zm)) zm = c;
        double[][] H = Search.hessian(neg, zm, 1e-3), S; boolean good = La.chol(H) != null;
        if (!good) { La.Eig e = La.symEig(finite(H)); double[] v = e.values().clone(); for (int i = 0; i < k; i++) v[i] = Math.max(Math.abs(v[i]), 0.25); H = La.mul(La.mul(e.vectors(), La.diag(v)), La.t(e.vectors())); }
        S = La.invSpd(H); logMarginal = -neg.applyAsDouble(zm) + 0.5 * k * Math.log(2 * Math.PI) - 0.5 * La.logdet(H);
        mode = xs(zm);
        double[] zf = zm; double[][] L = La.chol(S); double[] rate = new double[2];
        double[][][] ch = IntStream.range(0, 2).parallel().mapToObj(c -> chain(zf, L, y, obs, new Random(seed * 7919 + c), rate, c)).toArray(double[][][]::new);
        acceptance = (rate[0] + rate[1]) / 2; zd = La.rbind(ch[0], ch[1]); draws = new double[zd.length][]; for (int i = 0; i < zd.length; i++) draws[i] = xs(Arrays.copyOf(zd[i], k)); logMarginalDraws = geweke(zd, k);
        rhat = new double[k]; int N = ch[0].length;
        for (double[][] h : ch) for (int i = 0; i < N; i++) h[i] = xs(Arrays.copyOf(h[i], k));
        for (int j = 0; j < k; j++) { double m0 = njava.Stats.mean(La.col(ch[0], j)), m1 = njava.Stats.mean(La.col(ch[1], j)), w = (njava.Stats.var(La.col(ch[0], j)) + njava.Stats.var(La.col(ch[1], j))) / 2; rhat[j] = Math.sqrt((N - 1.0) / N + (m0 - m1) * (m0 - m1) / 2 / w); }
        double[] med = new double[k]; for (int j = 0; j < k; j++) med[j] = La.quantile(La.col(draws, j), 0.5);
        QDsge at = q.with(ix, med); model = at.trySolve() != null ? at : q.with(ix, mode);
    }

    static double geweke(double[][] z, int k) {
        int N = z.length; double[][] w = new double[N][]; for (int i = 0; i < N; i++) w[i] = Arrays.copyOf(z[i], k);
        double[] mu = La.means(w); double[][] l = La.chol(La.cov(w)); if (l == null) return Double.NaN; double ld = 0; for (int i = 0; i < k; i++) ld += Math.log(l[i][i]);
        double[] taus = {0.5, 0.7, 0.9}; double sum = 0;
        for (double tau : taus) {
            double cut = new org.hipparchus.distribution.continuous.GammaDistribution(k / 2.0, 2).inverseCumulativeProbability(tau);
            double[] v = new double[N]; double mx = Double.NEGATIVE_INFINITY;
            for (int i = 0; i < N; i++) { double[] d = w[i].clone(); for (int j = 0; j < k; j++) d[j] -= mu[j]; d = La.fsolve(l, d); double q = La.dot(d, d); v[i] = q > cut ? Double.NEGATIVE_INFINITY : -0.5 * k * Math.log(2 * Math.PI) - ld - 0.5 * q - Math.log(tau) - z[i][k]; mx = Math.max(mx, v[i]); }
            double s = 0; for (double a : v) s += Math.exp(a - mx); sum -= mx + Math.log(s / N);
        }
        return sum / taus.length;
    }

    private static double[][] finite(double[][] h) { for (double[] r : h) for (int j = 0; j < r.length; j++) if (!Double.isFinite(r[j])) r[j] = 0; return h; }
    private double[] xs(double[] z) { double[] x = new double[z.length]; for (int i = 0; i < x.length; i++) x[i] = pr[i].x(z[i]); return x; }

    private double target(double[] z, double[][] y, int[] obs) {
        double s = 0; double[] x = xs(z);
        for (int i = 0; i < x.length; i++) s += pr[i].log(x[i]) + pr[i].slope(z[i]);
        if (!Double.isFinite(s)) return Double.NEGATIVE_INFINITY;
        return s + base.with(ix, x).like(y, obs);
    }

    private double[][] chain(double[] z0, double[][] L, double[][] y, int[] obs, Random rnd, double[] rate, int c) {
        int k = z0.length, burn = nDraws / 4, acc = 0; double[] z = z0.clone(); double f = target(z, y, obs), sc = 2.4 / Math.sqrt(k); double[][] out = new double[nDraws / 2 - burn / 2][];
        int total = nDraws / 2, cut = burn / 2, win = 0;
        for (int t = 0; t < total; t++) {
            double[] e = new double[k], w = z.clone(); for (int i = 0; i < k; i++) e[i] = rnd.nextGaussian(); e = La.mul(L, e); for (int i = 0; i < k; i++) w[i] += sc * e[i];
            double g = target(w, y, obs); if (Math.log(rnd.nextDouble()) < g - f) { z = w; f = g; win++; if (t >= cut) acc++; }
            if (t < cut && t % 100 == 99) { sc *= win > 35 ? 1.2 : win < 18 ? 0.8 : 1; win = 0; }
            if (t >= cut) { out[t - cut] = Arrays.copyOf(z, k + 1); out[t - cut][k] = f; }
        }
        rate[c] = (double) acc / out.length; return out;
    }

    // ------------------------------------------------------------------ results

    public double[] draws(String name) { return La.col(draws, at(name)); }
    private int at(String name) { int i = Arrays.asList(names).indexOf(name); if (i < 0) throw new IllegalArgumentException("quantum: " + name + " was not estimated."); return i; }
    public double median(String name) { return La.quantile(draws(name), 0.5); }

    public QPosterior show() { System.out.println(table().text()); return this; }

    QTable table() {
        QTable t = new QTable("Posterior of the quantum DSGE model: " + base.name).decimals(4).fact("data", data.span()).fact("draws", draws.length + " kept, 2 chains, " + Math.round(100 * acceptance) + "% accepted").fact("log marginal likelihood", Out.f(logMarginal, 3))
            .head("parameter", "prior", "prior mean", "prior sd", "mode", "median", "5%", "95%", "R-hat");
        double worst = 0;
        for (int i = 0; i < names.length; i++) { double[] v = La.col(draws, i); t.row(names[i], pr[i].type, pr[i].mean, pr[i].sd, mode[i], La.quantile(v, 0.5), La.quantile(v, 0.05), La.quantile(v, 0.95), rhat[i]); worst = Math.max(worst, rhat[i]); }
        return t.read(worst < 1.05 ? "the two chains agree (R-hat below 1.05)." : "the two chains do not agree yet (R-hat above 1.05). Use more draws.");
    }

    /** Estimates the same model with hbar = 0 and compares: do the data want quantum spread in the decisions? */
    public QTable quantumOrClassical() {
        int h = at("hbar"); Prior[] p = new Prior[pr.length - 1]; for (int i = 0, j = 0; i < pr.length; i++) if (i != h) p[j++] = pr[i];
        QPosterior c = new QPosterior(base.with("hbar = 0"), data, p, 400, seed); double bf = logMarginal - c.logMarginal;
        return new QTable("Quantum or classical decisions?").decimals(3).fact("model", base.name).head("model", "hbar", "log marginal likelihood").row("quantum", median("hbar"), logMarginal).row("classical", 0.0, c.logMarginal).put("log Bayes factor", bf)
            .read("the log Bayes factor is " + Out.f(bf, 2) + ": " + (bf > 3 ? "strong evidence for" : bf > 1 ? "some evidence for" : bf > -1 ? "no clear evidence for or against" : bf > -3 ? "some evidence against" : "strong evidence against") + " quantum spread.\nThe marginal likelihoods are Laplace approximations.");
    }

    /**
     * Four versions of the model on the same data with the same priors: rational expectations with normal shocks, the same with Student t shocks, beliefs with ordinary
     * probability, and beliefs with interference. Only the last two rows differ by the interference alone.
     */
    public QTable beliefsTest() {
        if (base.beliefs == null) throw new IllegalStateException("quantum: the model has no beliefs.");
        QBeliefs b = base.beliefs; int q = at(b.qName); at(b.gapName); int nu = at("nu");
        Prior[] cl = drop(Set.of(b.qName)), re = drop(b.used); Set<String> nn = new HashSet<>(b.used); nn.add("nu"); Prior[] no = drop(nn);
        QDsge plain = base.withoutBeliefs();
        QPosterior c = new QPosterior(base.with(b.qName + " = 0"), data, cl, nDraws, seed), t = new QPosterior(plain, data, re, nDraws, seed), g = new QPosterior(plain.with("nu = 1000"), data, no, nDraws, seed);
        double sd = savageDickey(q);
        QTable r = new QTable("Do the data want quantum beliefs?").decimals(2).fact("data", data.span()).fact("method", "same data and priors; marginal likelihoods from the draws")
            .head("expectations", "shocks", "log marginal likelihood", "Laplace").row("rational", "normal", g.logMarginalDraws, g.logMarginal).row("rational", "Student t", t.logMarginalDraws, t.logMarginal)
            .row("beliefs, ordinary probability", "Student t", c.logMarginalDraws, c.logMarginal).row("beliefs, interference", "Student t", logMarginalDraws, logMarginal)
            .put("shocks", t.logMarginalDraws - g.logMarginalDraws).put("beliefs", c.logMarginalDraws - t.logMarginalDraws).put("interference", logMarginalDraws - c.logMarginalDraws).put("interference, second method", sd);
        double bi = logMarginalDraws - c.logMarginalDraws, bb = c.logMarginalDraws - t.logMarginalDraws;
        return r.read("fat-tailed shocks add " + Out.f(t.logMarginalDraws - g.logMarginalDraws, 2) + " to the log marginal likelihood.").read("beliefs that lean with the signal add " + Out.f(bb, 2) + ": " + says(bb) + " them.")
            .read("interference adds " + Out.f(bi, 2) + " (second method, density at zero: " + Out.f(sd, 2) + "): " + (says(bi).equals(says(sd)) ? says(bi) : "the two methods disagree, so no clear evidence for or against") + " it.");
    }

    private static String says(double bf) { return bf > 3 ? "strong evidence for" : bf > 1 ? "some evidence for" : bf > -1 ? "no clear evidence for or against" : bf > -3 ? "some evidence against" : "strong evidence against"; }
    private Prior[] drop(Set<String> out) { return Arrays.stream(pr).filter(p -> !out.contains(p.name)).toArray(Prior[]::new); }

    /** Log Bayes factor for parameter j against its value 0, from the prior and posterior density at 0 (Savage and Dickey). */
    private double savageDickey(int j) {
        double[] v = La.col(draws, j); double bw = 1.06 * njava.Stats.sd(v) * Math.pow(v.length / 20.0, -0.2), s = 0; for (double x : v) s += Math.exp(-0.5 * x * x / bw / bw) / (bw * Math.sqrt(2 * Math.PI) * v.length);
        return pr[j].log(0) - Math.log(s);
    }

    /** Impulse responses: posterior median and 90% range. */
    public QTable irf(int h, String variables) {
        int B = Math.min(400, draws.length); int[] v = base.pick(variables); List<double[][][]> all = new ArrayList<>();
        for (int b = 0; b < B; b++) { QDsge q = base.with(ix, draws[(int) ((long) b * draws.length / B)]); if (q.trySolve() != null) all.add(QDsge.rows(q.response(h), v)); }
        double[][][][] a = all.toArray(new double[0][][][]);
        return QChart.irf("Impulse responses: " + base.name, "posterior median", QData.words(variables), model.sources(), QChart.quantiles(a, 0.5, 0.5)[0], QChart.quantiles(a, 0.05, 0.95), "deviations from the steady state.");
    }

    /** Prior (grey) and posterior of every parameter. */
    public njava.Plot.Figure plot() { return plot(String.join(" ", Arrays.copyOf(names, Math.min(12, names.length)))); }

    /** The same picture for the parameters you name, for example plot("gap lam q"). */
    public njava.Plot.Figure plot(String parameters) {
        List<org.knowm.xchart.XYChart> l = new ArrayList<>(); int G = 80;
        for (String one : QData.words(parameters)) {
            int j = Arrays.asList(names).indexOf(one); if (j < 0) throw new IllegalArgumentException("quantum: " + one + " was not estimated. There are: " + String.join(", ", names) + ".");
            double[] v = La.col(draws, j); double sd = njava.Stats.sd(v), lo = La.quantile(v, 0.001) - sd, hi = La.quantile(v, 0.999) + sd, bw = 1.06 * sd * Math.pow(v.length / 10.0, -0.2);
            if (!pr[j].type.equals("normal")) lo = Math.max(lo, pr[j].lo() + 1e-6); if (pr[j].boxed()) hi = Math.min(hi, pr[j].hi() - 1e-6);
            double[] x = new double[G], a = new double[G], b = new double[G];
            for (int i = 0; i < G; i++) { x[i] = lo + (hi - lo) * i / (G - 1); b[i] = Math.exp(pr[j].log(x[i])); for (int s = 0; s < v.length; s += 5) a[i] += Math.exp(-0.5 * Math.pow((x[i] - v[s]) / bw, 2)); a[i] *= 5 / (v.length * bw * Math.sqrt(2 * Math.PI)); }
            double top = 1.3 * Arrays.stream(a).max().orElse(1); for (int i = 0; i < G; i++) b[i] = Math.min(b[i], top);
            var c = QChart.panel(names[j], "", ""); QChart.line(c, "prior", x, b, njava.Plot.GREY, 1.5f); QChart.line(c, "posterior", x, a, njava.Plot.BLUE, 2f);
            c.getStyler().setXAxisDecimalPattern("0.###"); c.getStyler().setLegendVisible(l.isEmpty()); if (l.isEmpty()) njava.Plot.compactLegend(c, org.knowm.xchart.style.Styler.LegendPosition.InsideNE); l.add(c);
        }
        return QChart.figure("Prior and posterior: " + base.name, names.length > 4 ? 3 : 2, l);
    }

    @Override public String toString() { return "Posterior of " + base.name + " (type .show() for the table)"; }
}

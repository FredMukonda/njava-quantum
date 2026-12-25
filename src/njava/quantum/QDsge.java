package njava.quantum;

import java.util.*;
import java.util.regex.*;
import njava.Out;

/**
 * A quantum DSGE model. Each decision maker weighs all paths of his own decision by exp(-action / hbar) around the path that is best for him. The
 * stationary path of the action is the rational expectations solution. Around it the decision has a quantum spread with variance hbar / weight, where the
 * weight (the mass of the decision maker) says how strongly he resists leaving the best path. When the decision is carried out it is measured: one
 * value comes true, and everybody starts from it in the next period. With hbar = 0 the model is the ordinary DSGE model.
 * <pre>
 * QDsge m = QDsge.of("New Keynesian", "y pi r", "e_g", "sigma = 1.5, beta = 0.99, ...", """
 *     y by households: y = y(+1) - (r - pi(+1)) / sigma + g
 *     pi by firms weight 4: pi = beta * pi(+1) + kappa * y
 *     ...""");
 * </pre>
 * A line "x by who: equation" is a decision about x; a line without "by" holds exactly (a definition or a shock process).
 */
public final class QDsge {
    public final String name;
    final String[] vars, shocks, pars;
    final double[] par;
    final Map<String, Double> start = new HashMap<>();
    final Formula[] eq; final String[] text;
    final int[] decides;                         // variable decided by an equation, or -1
    final String[] who; final Formula[] weight;
    final int n, m;
    QBeliefs beliefs;                            // null: rational expectations
    private double[] warm;
    private Sol sol;

    /** x(t) = P x(t-1) + Q shocks + R quantum spreads + K belief gap. */
    record Sol(double[] ss, double[][] P, double[][] Q, double[][] R, double[] K) {}

    private QDsge(QDsge o, double[] p) {
        name = o.name; vars = o.vars; shocks = o.shocks; pars = o.pars; par = p; start.putAll(o.start); eq = o.eq; text = o.text; decides = o.decides; who = o.who; weight = o.weight; n = o.n; m = o.m; warm = o.warm; beliefs = o.beliefs;
    }

    private QDsge(String name, String variables, String shocks, String parameters, String equations) {
        this.name = name;
        vars = QData.words(variables); this.shocks = shocks.isBlank() ? new String[0] : QData.words(shocks);
        n = vars.length; m = this.shocks.length;
        List<String> pn = new ArrayList<>(); List<Double> pv = new ArrayList<>();
        for (String a : parameters.split("[,;\\n]+")) {
            if (a.isBlank()) continue;
            String[] kv = a.split("="); if (kv.length != 2) throw new IllegalArgumentException("quantum: write parameters as name = number, not: " + a.strip());
            pn.add(kv[0].strip()); try { pv.add(Double.parseDouble(kv[1].strip())); } catch (NumberFormatException e) { throw new IllegalArgumentException("quantum: the value of " + kv[0].strip() + " is not a number."); }
        }
        if (!pn.contains("hbar")) { pn.add("hbar"); pv.add(0.0); }
        pars = pn.toArray(new String[0]); par = pv.stream().mapToDouble(d -> d).toArray();
        Set<String> seen = new HashSet<>();
        for (String[] g : new String[][]{vars, this.shocks, pars}) for (String w : g) if (!seen.add(w)) throw new IllegalArgumentException("quantum: the name " + w + " is used twice.");
        List<String> lines = new ArrayList<>();
        for (String l : equations.split("\\n|;")) { l = l.replaceAll("(//|#).*", "").strip(); if (!l.isEmpty()) lines.add(l); }
        if (lines.size() != n) throw new IllegalArgumentException("quantum: " + n + " variables need " + n + " equations; there are " + lines.size() + ".");
        eq = new Formula[n]; text = new String[n]; decides = new int[n]; who = new String[n]; weight = new Formula[n];
        Formula.Names all = (w, s) -> { int i = Arrays.asList(vars).indexOf(w); if (i >= 0) return i + n * (s + 1); if (s != 0) return -1; i = Arrays.asList(this.shocks).indexOf(w); if (i >= 0) return 3 * n + i; i = Arrays.asList(pars).indexOf(w); return i < 0 ? -1 : 3 * n + m + i; };
        Pattern dec = Pattern.compile("(\\w+)\\s+by\\s+(.+?)(?:\\s+weight\\s+(.+))?");
        Set<Integer> taken = new HashSet<>();
        for (int i = 0; i < n; i++) {
            String l = lines.get(i); decides[i] = -1; int c = l.indexOf(':');
            if (c >= 0) {
                Matcher h = dec.matcher(l.substring(0, c).strip());
                if (h.matches()) {
                    decides[i] = Arrays.asList(vars).indexOf(h.group(1)); who[i] = h.group(2);
                    if (decides[i] < 0) throw new IllegalArgumentException("quantum: " + h.group(1) + " is not a variable, so " + who[i] + " cannot decide it.");
                    if (!taken.add(decides[i])) throw new IllegalArgumentException("quantum: " + h.group(1) + " is decided twice.");
                    weight[i] = Formula.parse(h.group(3) == null ? "1" : h.group(3), (w, s) -> { int k = all.slot(w, s); return k >= 3 * n + m ? k : -1; });
                }
                l = l.substring(c + 1).strip();
            }
            text[i] = l; String[] lr = l.split("="); if (lr.length != 2) throw new IllegalArgumentException("quantum: an equation needs one = sign: " + l);
            eq[i] = Formula.parse("(" + lr[0] + ") - (" + lr[1] + ")", all);
        }
    }

    /** A model from its variables, shocks (standard normal), parameters and equations. x(+1) is next period, x(-1) last period. */
    public static QDsge of(String name, String variables, String shocks, String parameters, String equations) { return new QDsge(name, variables, shocks, parameters, equations); }

    /** First guesses for the steady state of a model that is not linear: guess("k = 10, c = 1"). */
    public QDsge guess(String values) {
        for (String a : values.split("[,;\\n]+")) { String[] kv = a.split("="); String v = kv[0].strip(); if (!Arrays.asList(vars).contains(v)) throw new IllegalArgumentException("quantum: " + v + " is not a variable."); start.put(v, Double.parseDouble(kv[1].strip())); }
        sol = null; warm = null; return this;
    }

    /** A copy of the model with other parameter values: with("hbar = 0.1, sigma = 2"). */
    public QDsge with(String values) {
        double[] p = par.clone();
        for (String a : values.split("[,;\\n]+")) { String[] kv = a.split("="); p[parIndex(kv[0].strip())] = Double.parseDouble(kv[1].strip()); }
        return new QDsge(this, p);
    }

    QDsge with(int[] ix, double[] v) { double[] p = par.clone(); for (int i = 0; i < ix.length; i++) p[ix[i]] = v[i]; return new QDsge(this, p); }

    int parIndex(String s) { int i = Arrays.asList(pars).indexOf(s); if (i < 0) throw new IllegalArgumentException("quantum: there is no parameter " + s + ". There are: " + String.join(", ", pars) + "."); return i; }
    int varIndex(String s) { int i = Arrays.asList(vars).indexOf(s); if (i < 0) throw new IllegalArgumentException("quantum: there is no variable " + s + ". There are: " + String.join(", ", vars) + "."); return i; }
    public double parameter(String s) { return par[parIndex(s)]; }

    /**
     * Quantum beliefs. People weigh two scenarios for a variable of next period: high and low, a distance gap above and below the forecast of the
     * ordinary model. See {@link QBeliefs}. Example, where gap, lam and q are parameters of the model:
     * {@code m.beliefs("pi: signal pi, gap gap, strength lam, clarity 0.75, interference q")}
     */
    public QDsge beliefs(String text) { QDsge q = new QDsge(this, par); q.beliefs = QBeliefs.of(q, text); q.sol = null; return q; }
    /** The same model with rational expectations. */
    public QDsge withoutBeliefs() { QDsge q = new QDsge(this, par); q.beliefs = null; return q; }
    int nu() { return Arrays.asList(pars).indexOf("nu"); }

    // ------------------------------------------------------------------ the stationary path

    private double[] point(double[] ss) { double[] x = new double[3 * n + m + par.length]; for (int s = 0; s < 3; s++) System.arraycopy(ss, 0, x, s * n, n); System.arraycopy(par, 0, x, 3 * n + m, par.length); return x; }

    private double[] steady() {
        double[] s = new double[n]; if (warm != null) s = warm.clone(); else for (int i = 0; i < n; i++) s[i] = start.getOrDefault(vars[i], 0.0);
        for (int it = 0; it < 200; it++) {
            double[] x = point(s), r = new double[n]; double f = 0;
            for (int i = 0; i < n; i++) { r[i] = eq[i].eval(x, -1)[0]; f += r[i] * r[i]; }
            if (Double.isNaN(f)) return null;
            if (f < 1e-24) return s;
            double[][] j = new double[n][n];
            for (int i = 0; i < n; i++) for (int k = 0; k < n; k++) j[i][k] = eq[i].eval(x, k)[1] + eq[i].eval(x, n + k)[1] + eq[i].eval(x, 2 * n + k)[1];
            double[][] inv = La.invOrNull(j); if (inv == null) return null;
            double[] d = La.mul(inv, r), best = null; double st = 1;
            for (int h = 0; h < 40; h++, st /= 2) {
                double[] y = s.clone(); for (int i = 0; i < n; i++) y[i] -= st * d[i];
                double[] z = point(y); double g = 0; for (int i = 0; i < n; i++) { double q = eq[i].eval(z, -1)[0]; g += q * q; }
                if (g < f) { best = y; break; }
            }
            if (best == null) return f < 1e-16 ? s : null;
            s = best;
        }
        return null;
    }

    /** null when there is no unique stable path. */
    Sol trySolve() {
        if (sol != null) return sol;
        double[] ss = steady(); if (ss == null) return null;
        warm = ss; double[] x = point(ss); int hb = parIndex("hbar"); if (par[hb] < 0) return null;
        double[][] F = new double[n][n], G = new double[n][n], H = new double[n][n], D = new double[n][m];
        for (int i = 0; i < n; i++) { for (int k = 0; k < n; k++) { H[i][k] = eq[i].eval(x, k)[1]; G[i][k] = eq[i].eval(x, n + k)[1]; F[i][k] = eq[i].eval(x, 2 * n + k)[1]; } for (int k = 0; k < m; k++) D[i][k] = eq[i].eval(x, 3 * n + k)[1]; }
        // Paths that end N periods ahead; N grows until the first step of the stationary path no longer changes.
        double[][] P = new double[n][n], M = null; boolean ok = false;
        for (int it = 0; it < 5000; it++) {
            M = La.invOrNull(La.add(G, La.mul(F, P))); if (M == null) return null;
            double[][] N = La.scale(La.mul(M, H), -1); double df = 0; for (int i = 0; i < n; i++) for (int k = 0; k < n; k++) df = Math.max(df, Math.abs(N[i][k] - P[i][k]));
            P = N; if (!(df < 1e8)) return null; if (df < 1e-12) { ok = true; break; }
        }
        if (!ok || !shrinks(P) || !shrinks(La.mul(M, F))) return null;           // the second condition: no other stable path
        M = La.inv(La.add(G, La.mul(F, P)));
        double[][] Q = m == 0 ? new double[n][0] : La.scale(La.mul(M, D), -1), R = new double[n][deciders()];
        int c = 0;
        for (int i = 0; i < n; i++) if (decides[i] >= 0) {
            double w = weight[i].eval(x, -1)[0], own = G[i][decides[i]]; if (!(w > 0) || own == 0) return null;
            double sp = Math.sqrt(par[hb] / w) * (Math.abs(ss[decides[i]]) > 1e-9 ? Math.abs(ss[decides[i]]) : 1);
            for (int k = 0; k < n; k++) R[k][c] = M[k][i] * own * sp;
            c++;
        }
        double[] K = beliefs == null ? null : La.col(La.scale(La.mul(M, F), -1), beliefs.about);
        return sol = new Sol(ss, P, Q, R, K);
    }

    private static boolean shrinks(double[][] a) {
        double[][] x = a;
        for (int i = 0; i < 14; i++) { double s = 0; for (double[] r : x) for (double v : r) s = Math.max(s, Math.abs(v)); if (s < 1e-10) return true; if (!(s < 1e100)) return false; x = La.mul(x, x); }
        return false;
    }

    Sol solved() {
        Sol s = trySolve(); if (s != null) return s;
        if (steady() == null) throw new IllegalStateException("quantum: no steady state found for " + name + ". Give first guesses with guess(\"k = 10, c = 1\").");
        throw new IllegalStateException("quantum: " + name + " has no unique stable path at these parameters (all weights must be positive, and a policy rule must react enough to inflation).");
    }

    int deciders() { int c = 0; for (int d : decides) if (d >= 0) c++; return c; }

    /** Names of all sources of movement: the shocks, then the quantum spread of each decision maker. */
    String[] sources() { List<String> l = new ArrayList<>(Arrays.asList(shocks)); if (par[parIndex("hbar")] > 0) for (int i = 0; i < n; i++) if (decides[i] >= 0) l.add("spread " + who[i]); return l.toArray(new String[0]); }
    double[][] impact(Sol s) { return par[parIndex("hbar")] > 0 ? La.cbind(s.Q, s.R) : s.Q; }

    // ------------------------------------------------------------------ results

    public double[] steadyState() { return solved().ss.clone(); }
    /** The matrix P of the stationary path x(t) = P x(t-1), variables in deviation from the steady state. */
    public double[][] transition() { return La.copy(solved().P); }
    /** The effect of each shock in the first period. */
    public double[][] impact() { return La.copy(solved().Q); }
    /** The effect of the quantum spread of each decision maker in the first period. */
    public double[][] spread() { return La.copy(solved().R); }
    public String[] variables() { return vars.clone(); }

    public QDsge show() { System.out.println(table().text()); return this; }

    QTable table() {
        Sol s = solved(); double hb = parameter("hbar");
        QTable t = new QTable("Quantum DSGE model: " + name).decimals(3).fact("hbar", Out.f(hb, 4)).fact("sources", m + " shocks" + (hb > 0 ? " and the quantum spread of " + deciders() + " decisions" : ""));
        StringBuilder e = new StringBuilder(); for (int i = 0; i < n; i++) e.append(who[i] != null ? vars[decides[i]] + " by " + who[i] + ":  " : "").append(text[i]).append(i < n - 1 ? "\n" : "");
        t.print("Equations", e.toString());
        if (beliefs != null) t.print("Beliefs", beliefs.describe(this));
        t.head("decision", "by", "weight", "spread");
        double[] x = point(s.ss);
        for (int i = 0; i < n; i++) if (decides[i] >= 0) { double w = weight[i].eval(x, -1)[0]; t.row(vars[decides[i]], who[i], w, Math.sqrt(hb / w)); }
        String[] src = sources(), rn = new String[n]; System.arraycopy(vars, 0, rn, 0, n);
        double[][] all = La.cbind(La.t(new double[][]{s.ss}), s.P, impact(s));
        List<String> cn = new ArrayList<>(List.of("steady state")); List<Integer> keep = new ArrayList<>(List.of(0));
        for (int j = 0; j < n; j++) { boolean u = false; for (int i = 0; i < n; i++) u |= Math.abs(s.P[i][j]) > 1e-10; if (u) { cn.add(vars[j] + "(-1)"); keep.add(j + 1); } }
        for (int j = 0; j < src.length; j++) { cn.add(src[j]); keep.add(1 + n + j); }
        double[][] sh = new double[n][keep.size()]; for (int i = 0; i < n; i++) for (int j = 0; j < sh[i].length; j++) sh[i][j] = all[i][keep.get(j)];
        t.print("Stationary path (deviations from the steady state)", rn, cn.toArray(new String[0]), sh);
        t.read(hb > 0 ? "decisions leave the best path by the spread shown (a share of the steady state where it is not zero)." : "hbar is 0: decisions follow the best path exactly, as in an ordinary DSGE model.");
        return t;
    }

    /** Responses [period][variable][source] to one standard deviation of each source. */
    public double[][][] response(int h) { Sol s = solved(); double[][][] r = new double[h + 1][][]; r[0] = impact(s); for (int i = 1; i <= h; i++) r[i] = La.mul(s.P, r[i - 1]); return r; }

    int[] pick(String list) { return Arrays.stream(QData.words(list)).mapToInt(this::varIndex).toArray(); }
    static double[][][] rows(double[][][] r, int[] ix) { double[][][] o = new double[r.length][ix.length][]; for (int h = 0; h < r.length; h++) for (int i = 0; i < ix.length; i++) o[h][i] = r[h][ix[i]]; return o; }

    /** Responses to the shocks and to the quantum spreads: irf(20, "y pi r"). */
    public QTable irf(int h, String variables) { if (beliefs != null) throw new IllegalStateException("quantum: with beliefs the response depends on the start. Use policy(shock, size, periods, variables, starts...)."); return QChart.irf("Impulse responses: " + name, "hbar = " + Out.f(parameter("hbar"), 4), QData.words(variables), sources(), rows(response(h), pick(variables)), null, "deviations from the steady state."); }

    /** Which part of the movement comes from the shocks, and which from the quantum spread of decisions? */
    public QTable varianceDecomposition(int h, String variables) { linear(); return QChart.shares("Variance decomposition: " + name, QData.words(variables), sources(), rows(response(h - 1), pick(variables)), h); }

    private void linear() { if (beliefs != null) throw new IllegalStateException("quantum: this needs a linear model. Use withoutBeliefs(), or policy(...) and simulate(...) with beliefs."); }

    public QTable energies() { linear(); return QVar.energies("Energy levels: " + name, QVar.modes(solved().P)); }

    /** The propagator E x(t) x(t-h)' of the variables, lags 0..h. */
    public double[][][] propagator(int h, String variables) {
        linear();
        Sol s = solved(); int[] ix = pick(variables); double[][] g = lyapunov(s.P, La.mul(impact(s), La.t(impact(s)))); double[][][] r = new double[h + 1][ix.length][ix.length];
        for (int k = 0; k <= h; k++) { for (int i = 0; i < ix.length; i++) for (int j = 0; j < ix.length; j++) r[k][i][j] = g[ix[i]][ix[j]]; g = La.mul(s.P, g); }
        return r;
    }

    static double[][] lyapunov(double[][] P, double[][] Q) {
        double[][] g = Q, a = P;
        for (int i = 0; i < 30; i++) { double[][] d = La.mul(a, g, La.t(a)); g = La.add(g, d); a = La.mul(a, a); double s = 0; for (double[] r : d) for (double v : r) s = Math.max(s, Math.abs(v)); if (s < 1e-14) break; }
        return g;
    }

    /** Draws a history of the model. */
    public QData simulate(int periods, String variables, long seed) {
        Sol s = solved(); double[][] b = impact(s); int[] ix = pick(variables); Random rnd = new Random(seed); double[] x = new double[n]; double[][] y = new double[periods][ix.length];
        for (int t = -200; t < periods; t++) { double[] e = new double[b[0].length]; for (int i = 0; i < e.length; i++) e[i] = draw(rnd); double[] u = La.mul(b, e); double z = belief(s, x); x = La.mul(s.P, x); for (int i = 0; i < n; i++) x[i] += u[i] + (s.K == null ? 0 : s.K[i] * z); if (t >= 0) for (int i = 0; i < ix.length; i++) y[t][i] = s.ss[ix[i]] + x[ix[i]]; }
        return new QData(y, QData.words(variables), null);
    }

    /** The belief gap that follows from last period's x, without its value at rest. */
    private double belief(Sol s, double[] last) { return s.K == null ? 0 : beliefs.gapAt(this, last[beliefs.signal]) - beliefs.gapAt(this, 0); }

    /** A shock with standard deviation 1: normal, or Student t when the model has a parameter nu. */
    private double draw(Random r) {
        double g = r.nextGaussian(); int i = nu(); if (i < 0 || par[i] > 500) return g;
        double nu = par[i], c = 2 * new org.hipparchus.distribution.continuous.GammaDistribution(nu / 2, 1).inverseCumulativeProbability(r.nextDouble());
        return g * Math.sqrt((nu - 2) / c);
    }

    /**
     * What a shock does when the economy starts from different situations. A start is written "name: pi = 5" and gives values of variables last
     * period, in deviation from the steady state. The response is the path with the shock minus the path without it. size is in standard deviations of the shock.
     */
    public QTable policy(String shock, double size, int h, String variables, String... starts) {
        int sh = Arrays.asList(shocks).indexOf(shock); if (sh < 0) throw new IllegalArgumentException("quantum: there is no shock " + shock + ". There are: " + String.join(", ", shocks) + ".");
        String[] vs = QData.words(variables), nm = new String[Math.max(1, starts.length)]; int[] ix = pick(variables); double[][][] r = new double[h + 1][ix.length][nm.length]; Sol s = solved();
        for (int a = 0; a < nm.length; a++) {
            double[] x0 = new double[n]; nm[a] = "at rest";
            if (starts.length > 0) { String t = starts[a]; int c = t.indexOf(':'); nm[a] = c >= 0 ? t.substring(0, c).strip() : t.strip(); for (String e : t.substring(c + 1).split(",")) if (!e.isBlank()) { String[] kv = e.split("="); if (kv.length != 2) throw new IllegalArgumentException("quantum: write a start as name: pi = 5, not: " + t); x0[varIndex(kv[0].strip())] = Double.parseDouble(kv[1].strip()); } }
            double[] u = x0.clone(), w = x0.clone();
            for (int t = 0; t <= h; t++) {
                double zu = belief(s, u), zw = belief(s, w); u = La.mul(s.P, u); w = La.mul(s.P, w);
                for (int i = 0; i < n; i++) { if (s.K != null) { u[i] += s.K[i] * zu; w[i] += s.K[i] * zw; } if (t == 0) u[i] += size * s.Q[i][sh]; }
                for (int i = 0; i < ix.length; i++) r[t][i][a] = u[ix[i]] - w[ix[i]];
            }
        }
        return QChart.policy("Effect of " + shock + " from different starts: " + name, vs, nm, r);
    }

    /** Compares the correlators of the model with those of a quantum VAR of the same series. */
    public QTable compare(QVar v, int h) { return comparison(this, v, h); }

    static QTable comparison(QDsge q, QVar v, int h) {
        String list = String.join(" ", v.data.names); double[][][] a = q.propagator(h, list), b = v.propagator(h); int k = v.data.names.length; double[][][] am = cor(a), bm = cor(b);
        QTable t = new QTable("Propagators: DSGE model and VAR").decimals(3).fact("model", q.name).head("series", "sd DSGE", "sd VAR", "lag 1 DSGE", "lag 1 VAR", "lag 4 DSGE", "lag 4 VAR");
        for (int i = 0; i < k; i++) t.row(v.data.names[i], Math.sqrt(a[0][i][i]), Math.sqrt(b[0][i][i]), am[1][i][i], bm[1][i][i], h >= 4 ? am[4][i][i] : Double.NaN, h >= 4 ? bm[4][i][i] : Double.NaN);
        t.chart = () -> {
            List<org.knowm.xchart.XYChart> l = new ArrayList<>(); double[] x = QChart.steps(0, h + 1); int kk = Math.min(4, k);
            for (int i = 0; i < kk; i++) for (int j = 0; j < kk; j++) {
                var c = QChart.panel(v.data.names[i] + "(t), " + v.data.names[j] + "(t-h)", "", ""); QChart.zero(c, 0, h);
                QChart.line(c, "VAR", x, QChart.pick(bm, i, j), njava.Plot.BLUE, 2f); QChart.line(c, "DSGE", x, QChart.pick(am, i, j), njava.Plot.ORANGE, 2f);
                c.getStyler().setXAxisDecimalPattern("0"); c.getStyler().setLegendVisible(i + j == 0); if (i + j == 0) njava.Plot.compactLegend(c, org.knowm.xchart.style.Styler.LegendPosition.InsideNE); l.add(c);
            }
            return QChart.figure("Propagators (correlations), quantum VAR and quantum DSGE", kk, l);
        };
        return t;
    }

    private static double[][][] cor(double[][][] g) { double[][][] r = new double[g.length][g[0].length][g[0].length]; for (int h = 0; h < g.length; h++) for (int i = 0; i < r[h].length; i++) for (int j = 0; j < r[h].length; j++) r[h][i][j] = g[h][i][j] / Math.sqrt(g[0][i][i] * g[0][j][j]); return r; }

    // ------------------------------------------------------------------ data

    /** Log likelihood of data whose columns have names of variables: the sum over all hidden paths. Means are taken out of the data. */
    public double logLik(QData d) { return like(La.center(d.x), pick(String.join(" ", d.names))); }

    /** Quarters (or years) at the start that only set the hidden states when shocks are read off the data. */
    static final int FIRST = 4;

    /**
     * Likelihood when there are as many shocks as series, so that the shocks can be read off the data. Used with beliefs and with Student t shocks (parameter nu;
     * nu = 1000 is normal). The first dates set the hidden states. The average belief gap goes into the mean, which is taken out of the data.
     */
    private double exact(Sol s, double[][] y, int[] ix) {
        int k = ix.length, N = y.length; if (m != k || par[parIndex("hbar")] > 0) throw new IllegalArgumentException("quantum: with beliefs or nu, the model needs as many shocks as series (" + k + ") and hbar = 0. It has " + m + " shocks.");
        double nu = nu() < 0 ? 1000 : par[nu()]; if (!(nu > 2.05)) return Double.NEGATIVE_INFINITY;
        double[] b = new double[N];
        if (s.K != null) {
            int g = -1; for (int i = 0; i < k; i++) if (ix[i] == beliefs.signal) g = i;
            if (g < 0) throw new IllegalArgumentException("quantum: the signal " + vars[beliefs.signal] + " of the beliefs must be one of the series.");
            double av = 0; for (int t = 1; t < N; t++) { b[t] = beliefs.gapAt(this, y[t - 1][g]); if (Double.isNaN(b[t])) return Double.NEGATIVE_INFINITY; av += b[t] / (N - 1); }
            for (int t = 1; t < N; t++) b[t] -= av;
        }
        double[][] Z = new double[k][]; for (int i = 0; i < k; i++) Z[i] = s.Q[ix[i]]; double[][] W = La.invOrNull(Z); if (W == null) return Double.NEGATIVE_INFINITY;
        double ld = La.logdet(La.mul(Z, La.t(Z))) / 2; if (!Double.isFinite(ld)) return Double.NEGATIVE_INFINITY;
        double c = org.hipparchus.special.Gamma.logGamma((nu + 1) / 2) - org.hipparchus.special.Gamma.logGamma(nu / 2) - 0.5 * Math.log(Math.PI * (nu - 2)), ll = 0;
        double[] x = new double[n], v = new double[k];
        for (int t = 0; t < N; t++) {
            x = La.mul(s.P, x); if (s.K != null) for (int i = 0; i < n; i++) x[i] += s.K[i] * b[t];
            for (int i = 0; i < k; i++) v[i] = y[t][i] - x[ix[i]];
            double[] e = La.mul(W, v), q = La.mul(s.Q, e); for (int i = 0; i < n; i++) x[i] += q[i];
            if (t < FIRST) continue;
            ll -= ld; for (double u : e) ll += c - (nu + 1) / 2 * Math.log1p(u * u / (nu - 2));
        }
        return Double.isNaN(ll) ? Double.NEGATIVE_INFINITY : ll;
    }

    double like(double[][] y, int[] ix) {
        Sol s = trySolve(); if (s == null) return Double.NEGATIVE_INFINITY;
        if (beliefs != null || nu() >= 0) return exact(s, y, ix);
        double[][] B = impact(s), V = La.mul(B, La.t(B)), C = lyapunov(s.P, V), Pt = La.t(s.P); int k = ix.length;
        double[] x = new double[n]; double ll = 0, ld = 0; double[][] Si = null, K = null; boolean fixed = false;
        for (double[] o : y) {
            if (!fixed) {
                double[][] S = new double[k][k], CZ = new double[n][k];
                for (int i = 0; i < k; i++) for (int j = 0; j < k; j++) S[i][j] = C[ix[i]][ix[j]];
                for (int i = 0; i < n; i++) for (int j = 0; j < k; j++) CZ[i][j] = C[i][ix[j]];
                double tr = La.trace(S); double[][] l = La.chol(S); if (l == null) return Double.NEGATIVE_INFINITY;
                ld = 0; for (int i = 0; i < k; i++) { if (l[i][i] * l[i][i] < 1e-11 * tr) return Double.NEGATIVE_INFINITY; ld += 2 * Math.log(l[i][i]); }
                double[][] li = La.lowerInv(l); Si = La.cross(li, li); double[][] g = La.mul(CZ, Si); K = La.mul(s.P, g);
                double[][] N = La.add(La.mul(La.mul(s.P, La.sub(C, La.mul(g, La.t(CZ)))), Pt), V); double df = 0;
                for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) { double v = (N[i][j] + N[j][i]) / 2; N[i][j] = N[j][i] = v; df = Math.max(df, Math.abs(v - C[i][j])); }
                C = N; fixed = df < 1e-11;
            }
            double[] v = new double[k]; for (int i = 0; i < k; i++) v[i] = o[i] - x[ix[i]];
            ll -= 0.5 * (k * Math.log(2 * Math.PI) + ld + La.dot(v, La.mul(Si, v)));
            double[] a = La.mul(s.P, x), b = La.mul(K, v); for (int i = 0; i < n; i++) x[i] = a[i] + b[i];
        }
        return Double.isNaN(ll) ? Double.NEGATIVE_INFINITY : ll;
    }

    /**
     * Bayesian estimation. Priors, one per line or separated by semicolons, with mean and standard deviation: "sigma ~ normal(1.5, 0.3); hbar ~ gamma(0.1, 0.1)".
     * Distributions: normal, gamma, beta, invgamma (mean, sd) and uniform (from, to). The columns of the data have the names of variables of the model.
     */
    public QPosterior estimate(QData d, String priors) { return estimate(d, priors, 20000, 1); }
    public QPosterior estimate(QData d, String priors, int draws, long seed) { return new QPosterior(this, d, priors, draws, seed); }

    @Override public String toString() { return "Quantum DSGE model " + name + " (type .show() for the report)"; }
}

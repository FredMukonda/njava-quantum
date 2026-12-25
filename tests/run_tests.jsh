// Offline tests of njava.quantum. In the NJava console, from the folder of the package: /open tests/run_tests.jsh
// Reference: closed forms, least squares, simulated data with known parameters.
int failed = 0, done = 0;
void check(String what, boolean ok) { done++; System.out.println((ok ? "ok      " : "FAILED  ") + what); if (!ok) failed++; }
boolean near(double a, double b, double tol) { return Math.abs(a - b) <= tol; }
String err(Runnable r) { try { r.run(); return ""; } catch (RuntimeException e) { return String.valueOf(e.getMessage()); } }
Plot.figureHook = f -> {};

// ----- data
QData zm = QData.read("zambia_1966_2024.csv").growth("kwacha");
QData us = QData.read("us_1947_2004.csv");
check("data: Zambia 1967 to 2024", zm.x.length == 58 && near(zm.time[0], 1967, 0));
check("data: quarters", near(us.time[1] - us.time[0], .25, 1e-9) && us.between(1984, 2004.75).x.length == 84);
check("data: a wrong name is explained", err(() -> zm.cols("angola")).contains("no series called angola"));

// ----- quantum VAR
QVar v = qvar(us.between(1966, 2004.75).cols("dy pinfobs robs"), 2);
double worst = 0; double[] dsd = new double[3], dmean = new double[3]; int VT = v.data.x.length;
for (int j = 0; j < 3; j++) { dmean[j] = Stats.mean(v.data.col(v.data.names[j])); }
double[][][] g = v.propagator(8);
for (int k = 0; k <= 2; k++) for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { double c = 0; for (int t = k; t < VT; t++) c += (v.data.x[t][i] - dmean[i]) * (v.data.x[t - k][j] - dmean[j]) / VT; worst = Math.max(worst, Math.abs(c - g[k][i][j])); }
check("QVar: Fourier integral of the action gives the correlators of the data, lags 0 to 2", worst < 1e-8);
double rec = 0; for (int h = 3; h <= 8; h++) for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) { double c = 0; for (int k = 1; k <= 2; k++) for (int m = 0; m < 3; m++) c += v.transfer(k)[i][m] * g[h - k][m][j]; rec = Math.max(rec, Math.abs(c - g[h][i][j])); }
check("QVar: beyond lag 2 the propagator follows the transfer matrices of a VAR(2)", rec < 1e-8);
QVar rv = qvar(v.data, 2, true);
double cur = 0; for (double[] r : rv.current(1)) for (double x : r) cur = Math.max(cur, Math.abs(x)); for (double[] r : rv.current(2)) for (double x : r) cur = Math.max(cur, Math.abs(x));
check("QVar: the reversible action has no currents", cur < 1e-9);
check("QVar: the reversible action fits less well", rv.logLik() < v.logLik());
// an AR(1): x = 0.8 x(-1) + e has potential (1 - 0.8)^2 / s2 and velocity 0.8 / s2 (in units of its own variance)
QData ar = QDsge.of("ar", "x", "e", "r = 0.8", "x = r*x(-1) + e").simulate(200000, "x", 3);
QVar a1 = qvar(ar, 1); double s2 = 1 - .64;
check("QVar: potential and velocity of an AR(1)", near(a1.term(0)[0][0], .04 / s2, .003) && near(a1.term(1)[0][0], .8 / s2, .03));
double acc = 0, a2 = 0; for (int i = 0; i < 8; i++) { QVar w = qvar(QDsge.of("ar", "x", "e", "r = 0.8", "x = r*x(-1) + e").simulate(100000, "x", 100 + i), 2); acc += w.term(2)[0][0] / 8; a2 += w.transfer(2)[0][0] / 8; }
System.out.println("        mean acceleration of 8 samples: " + acc);       // standard error 1 / sqrt(800000) / s2 = 0.003
check("QVar: acceleration of an AR(1) is zero on average", near(acc, 0, .009) && near(acc, -a2 / s2, .001));
check("QVar: energy of an AR(1) is -log 0.8", near(a1.energies().col("energy")[0], -Math.log(.8), .01));
Random rnd = new Random(5); double[] p1 = new double[100000], p2 = new double[100000]; for (int t = 1; t < p1.length; t++) { p1[t] = .5 * p1[t - 1] + rnd.nextGaussian(); p2[t] = .5 * p2[t - 1] + .5 * p1[t - 1] + rnd.nextGaussian(); }
QVar lead = qvar(QData.of("a b", p1, p2), 1);
check("QVar: transfer matrix of a simulated VAR", near(lead.transfer(1)[1][0], .5, .02) && near(lead.transfer(1)[0][1], 0, .02));
check("QVar: a series that leads gives time a direction", lead.arrowOfTime().value("p-value") < 1e-6);
int rej = 0; for (int s = 0; s < 400; s++) { double[] q1 = new double[300], q2 = new double[300]; for (int t = 1; t < 300; t++) { q1[t] = .5 * q1[t - 1] + rnd.nextGaussian(); q2[t] = .5 * q2[t - 1] + rnd.nextGaussian(); } if (qvar(QData.of("a b", q1, q2), 1).arrowOfTime().value("p-value") < .05) rej++; }
System.out.println("        rejections at 5% without a direction: " + rej / 4.0 + "%");
check("QVar: the test of the arrow of time has the right size", rej >= 8 && rej <= 34);
double r2 = .36, nu = .5 / Math.sqrt(1 - r2); double[] c1 = new double[200000], c2 = new double[200000]; for (int t = 0; t < c1.length; t++) { c1[t] = rnd.nextGaussian(); c2[t] = .6 * c1[t] + .8 * rnd.nextGaussian(); }
check("QVar: entanglement entropy closed form", near(qvar(QData.of("a b", c1, c2), 1).entanglement().get("entropy")[0][0], (nu + .5) * Math.log(nu + .5) - (nu - .5) * Math.log(nu - .5), .005));

// ----- quantum potential
double[] ou = new double[4000]; for (int t = 1; t < ou.length; t++) ou[t] = .7 * ou[t - 1] + rnd.nextGaussian();
QData od = QData.of("x", ou); QPotential po = qpotential(od, "x", "oscillator"); double phi = 0, sx = 0, mx = Stats.mean(ou); for (int t = 1; t < ou.length; t++) { phi += (ou[t] - mx) * (ou[t - 1] - mx); sx += (ou[t - 1] - mx) * (ou[t - 1] - mx); } phi /= sx;
double[] en = po.energies();
check("QPotential: oscillator levels are equally spaced", near(en[2] / en[1], 2, .03) && near(en[3] / en[1], 3, .06));
check("QPotential: first level is -log of the autoregression", near(en[1], -Math.log(phi), .01));
double rss = 0, c0 = 0; { double my = 0, mz = 0; int N = ou.length - 1; for (int t = 1; t <= N; t++) { my += ou[t] / N; mz += ou[t - 1] / N; } double sxy = 0, sxx = 0; for (int t = 1; t <= N; t++) { sxy += (ou[t] - my) * (ou[t - 1] - mz); sxx += (ou[t - 1] - mz) * (ou[t - 1] - mz); } double b = sxy / sxx; for (int t = 1; t <= N; t++) rss += Math.pow(ou[t] - my - b * (ou[t - 1] - mz), 2); c0 = -.5 * N * (Math.log(2 * Math.PI * rss / N) + 1); }
System.out.println("        log likelihood " + po.logLik + ", autoregression " + c0);
check("QPotential: oscillator likelihood equals the autoregression", near(po.logLik, c0, .5));
double[] gx = new double[2001]; for (int i = 0; i < gx.length; i++) gx[i] = -10 + .01 * i; double tot = 0, mm = 0; double[] de = po.density(2, 1, gx); for (int i = 0; i < gx.length; i++) { tot += de[i] * .01; mm += gx[i] * de[i] * .01; }
check("QPotential: density integrates to 1 and has the right mean", near(tot, 1, .005) && near(mm, 2 * phi + mx * (1 - phi), .02));
double[] dw = new double[3000]; double w0 = 1; for (int t = 0; t < 3000; t++) { for (int s = 0; s < 50; s++) w0 += (w0 - w0 * w0 * w0) * .02 + Math.sqrt(2 * .3 * .02) * rnd.nextGaussian(); dw[t] = w0; }
QPotential pd = qpotential(QData.of("x", dw), "x", "doublewell"); double[] val = pd.valleys(); System.out.println("        valleys " + Arrays.toString(val) + ", D " + pd.parameters[4] * Stats.var(dw));
check("QPotential: finds both valleys at -1 and 1", val.length == 2 && near(val[0], -1, .1) && near(val[1], 1, .1));
check("QPotential: size of the fluctuations", near(pd.parameters[4] * Stats.var(dw), .3, .04));
check("QPotential: double well preferred to the oscillator", pd.aic() < qpotential(QData.of("x", dw), "x", "oscillator").aic() - 50);

// ----- quantum DSGE
QDsge rbc = QDsge.of("growth", "c k", "e", "beta = 0.96, alpha = 0.33", "c by households: 1/c = beta*alpha*k^(alpha-1)/c(+1)\nk = k(-1)^alpha*exp(0.1*e) - c").guess("c = 0.4, k = 0.2");
double ab = .96 * .33, ks = Math.pow(ab, 1 / .67);
check("QDsge: steady state of the growth model of Brock and Mirman", near(rbc.steadyState()[1], ks, 1e-9));
check("QDsge: stationary path is k = alpha beta y, the closed form", near(rbc.transition()[1][1], .33, 1e-9) && near(rbc.impact()[1][0], .1 * ks, 1e-9) && near(rbc.impact()[0][0], .1 * (1 - ab) * Math.pow(ks, .33), 1e-9));
double cs = rbc.steadyState()[0]; double[][] sprd = rbc.with("hbar = 0.04").spread();
check("QDsge: consumption that leaves the best path lowers capital one for one", sprd[0][0] > 0 && near(sprd[0][0], -sprd[1][0], 1e-12));
String nkEq = "y by households: y = y(+1) - (r - pi(+1))/sigma + g\npi by firms: pi = beta*pi(+1) + kappa*y + u\nr by bank: r = phi*pi + v\ng = rho*g(-1) + sg*eg\nu = rho*u(-1) + su*eu\nv = rho*v(-1) + sv*ev";
QDsge nk = QDsge.of("nk", "y pi r g u v", "eg eu ev", "sigma=1, beta=0.99, kappa=0.1, phi=1.5, rho=0.5, sg=1, su=0.3, sv=0.25", nkEq);
double L = 1 / ((1 - .5) * (1 - .99 * .5) + .1 * (1.5 - .5));
check("QDsge: monetary shock as in Gali, chapter 3", near(nk.impact()[0][2], -.25 * (1 - .99 * .5) * L, 1e-9) && near(nk.impact()[1][2], -.25 * .1 * L, 1e-9));
check("QDsge: a passive policy rule has no unique path", err(() -> nk.with("phi = 0.8").transition()).contains("no unique stable path"));
double[][] rq = nk.with("hbar = 0.09").spread(); double den = 1 + 1.5 * .1;
check("QDsge: spread of the bank, closed form", near(rq[0][2], -.3 / den, 1e-9) && near(rq[1][2], -.3 * .1 / den, 1e-9) && near(rq[2][2], .3 / den, 1e-9));
check("QDsge: a weight of 4 halves the spread", near(QDsge.of("nk", "y pi r g u v", "eg eu ev", "sigma=1, beta=0.99, kappa=0.1, phi=1.5, rho=0.5, sg=1, su=0.3, sv=0.25, hbar=0.09", nkEq.replace("by bank:", "by bank weight 4:")).spread()[2][2], .15 / den, 1e-9));
double[][][] pg = nk.with("hbar = 0.09").propagator(1, "y pi r"); QData sim = nk.with("hbar = 0.09").simulate(200000, "y pi r", 1); double vs = Stats.var(sim.col("y"));
check("QDsge: propagator agrees with a long simulation", near(vs / pg[0][0][0], 1, .03));
QData one = QDsge.of("ar", "x", "e", "r = 0.8", "x = r*x(-1) + e").simulate(60, "x", 9); double[] ox = one.col("x"); double om = Stats.mean(ox), lk = -.5 * (Math.log(2 * Math.PI / (1 - .64)) + (ox[0] - om) * (ox[0] - om) * (1 - .64)); for (int t = 1; t < 60; t++) lk += -.5 * (Math.log(2 * Math.PI) + Math.pow(ox[t] - om - .8 * (ox[t - 1] - om), 2));
check("QDsge: log likelihood of an AR(1), closed form", near(QDsge.of("ar", "x", "e", "r = 0.8", "x = r*x(-1) + e").logLik(one), lk, 1e-8));
check("QDsge: mistakes in a formula are explained", err(() -> QDsge.of("m", "x", "e", "r = 0.8", "x = q*x(-1) + e")).contains("the name q is not"));
QData dat = nk.with("hbar = 0.09").simulate(400, "y pi r", 4);
String pri = "kappa ~ gamma(0.15, 0.08); phi ~ normal(1.5, 0.2); rho ~ beta(0.5, 0.15); sg ~ invgamma(1, 0.5); su ~ invgamma(0.3, 0.2); sv ~ invgamma(0.3, 0.2); hbar ~ gamma(0.1, 0.1)";
QPosterior q = nk.estimate(dat, pri, 12000, 1); q.show();
boolean in = true; double[] truth = {.1, 1.5, .5, 1, .3, .25, .09}; for (int i = 0; i < truth.length; i++) { double[] d = q.draws(q.names[i]); in &= Stats.quantile(d, .005) < truth[i] && Stats.quantile(d, .995) > truth[i]; }
check("QPosterior: the parameters behind simulated data are inside the 99% ranges", in);
check("QPosterior: hbar is found", q.quantumOrClassical().show().value("log Bayes factor") > 3);
QPosterior q0 = nk.estimate(nk.simulate(400, "y pi r", 4), pri, 4000, 1);
check("QPosterior: without quantum spread hbar goes to zero", q0.median("hbar") < .02 && q0.quantumOrClassical().show().value("log Bayes factor") < 1);
// ----- quantum beliefs
String nb = "y by households: y = y(+1) - (r - pi(+1))/sigma + g\npi by firms: pi = beta*pi(+1) + kappa*y + u\nr by bank: r = phi*pi + v\ng = rho*g(-1) + sg*eg\nu = rho*u(-1) + su*eu\nv = rho*v(-1) + sv*ev";
QDsge bl = QDsge.of("nk", "y pi r g u v", "eg eu ev", "sigma=1, beta=0.99, kappa=0.1, phi=1.5, rho=0.5, sg=1, su=0.3, sv=0.25, nu=1000, gap=0.8, lam=1, q=0.7", nb);
String bt = "pi: signal pi, gap gap, strength lam, clarity 0.8, interference q";
QDsge bq = bl.beliefs(bt);
double[][] ord = bl.policy("ev", 1, 6, "y pi").get("pi"), b0 = bl.beliefs(bt).with("gap = 0").policy("ev", 1, 6, "y pi", "high: pi = 3").get("pi"); double mxd = 0; for (int h = 0; h <= 6; h++) mxd = Math.max(mxd, Math.abs(ord[h][0] - b0[h][0]));
check("QBeliefs: gap = 0 is the ordinary model", mxd < 1e-14 && near(ord[3][0], bl.response(3)[3][1][2], 1e-12));
// chance of the high scenario by hand: complex amplitudes along the two paths, with a unitary step from paths to scenarios
double bw = .5 * (1 + Math.tanh(.9)), bc = .8, bph = Math.acos(.7); double hr = Math.sqrt(bw * bc) + Math.cos(bph) * Math.sqrt((1 - bw) * (1 - bc)), hi = Math.sin(bph) * Math.sqrt((1 - bw) * (1 - bc)), lr = Math.sqrt(bw * (1 - bc)) - Math.cos(bph) * Math.sqrt((1 - bw) * bc), li = -Math.sin(bph) * Math.sqrt((1 - bw) * bc);
check("QBeliefs: the chances of high and low add to 1", near(hr * hr + hi * hi + lr * lr + li * li, 1, 1e-12));
double[] k1 = new double[2]; { double at0 = 0, at9 = .8 * (2 * (hr * hr + hi * hi) - 1); double c0q = .8 * (2 * .7 * Math.sqrt(.8 * .2)); double wedge = at9 - c0q, D = 1 + 1.5 * .1; double yb = (wedge - 1.5 * .99 * wedge) / D, pb = .99 * wedge + .1 * yb; double[][] a = bq.policy("ev", 0, 0, "y pi", "s: pi = 0.9").get("pi"); QData path = null; k1[0] = pb; k1[1] = yb; }
// the same number from the package: the effect of a belief gap on inflation, from the difference between two likelihood-free paths
QDsge still = bq.with("sg = 0.000000001, su = 1, sv = 0.000000001, rho = 0, nu = 1000"); double iu = still.impact()[1][1];      // one shock moves pi today, and only beliefs move pi tomorrow
check("QBeliefs: a belief gap moves inflation as in the closed form", near(still.policy("eu", .9 / iu, 1, "y pi").get("pi")[1][0], k1[0], 1e-6) && near(still.policy("eu", .9 / iu, 1, "y pi").get("y")[1][0], k1[1], 1e-6));
double[][] sd1 = bq.policy("ev", -1, 4, "pi", "above: pi = 1.5", "below: pi = -1.5").get("pi"), sd0 = bq.with("q = 0").policy("ev", -1, 4, "pi", "above: pi = 1.5", "below: pi = -1.5").get("pi");
check("QBeliefs: with interference the effect of policy depends on the side of the target", Math.abs(sd1[2][0] - sd1[2][1]) > .01);
QData bs = bl.simulate(300, "y pi r", 8); double lg = bl.logLik(bs), lkf = QDsge.of("nk", "y pi r g u v", "eg eu ev", "sigma=1, beta=0.99, kappa=0.1, phi=1.5, rho=0.5, sg=1, su=0.3, sv=0.25", nb).logLik(bs);
System.out.println("        log likelihood by reading the shocks off the data " + lg + ", by the filter " + lkf);
check("QBeliefs: both likelihoods agree for normal shocks (the first drops 4 of 300 dates)", near(lg / 296, lkf / 300, .03));
QData tv = QDsge.of("t", "x", "e", "nu = 5", "x = e").simulate(200000, "x", 2); double k4 = 0; for (double x : tv.col("x")) k4 += Math.pow(x, 4) / 200000;
check("QBeliefs: Student t shocks have standard deviation 1 and fat tails", near(Stats.sd(tv.col("x")), 1, .01) && k4 > 6);
QDsge bsim = bq.with("nu = 6, gap = 0.8, lam = 1, q = 0.7");
QPosterior bp = bsim.estimate(bsim.simulate(3000, "y pi r", 12), "gap ~ gamma(0.5, 0.4); lam ~ gamma(1, 0.6); q ~ uniform(-1, 1); kappa ~ gamma(0.15, 0.08); rho ~ beta(0.5, 0.15); nu ~ gamma(8, 4)", 4000, 1).show(); double[] tb = {.8, 1, .7, .1, .5, 6}; boolean inb = true; for (int i = 0; i < tb.length; i++) { double[] d = bp.draws(bp.names[i]); inb &= Stats.quantile(d, .005) < tb[i] && Stats.quantile(d, .995) > tb[i]; }
check("QBeliefs: gap, strength and interference are found in long simulated data", inb && Stats.quantile(bp.draws("q"), .05) > 0);
QTable btt = bp.beliefsTest().show();
check("QBeliefs: interference is detected when it is there, by both methods", btt.value("interference") > 3 && btt.value("interference, second method") > 3);
// ----- open quantum systems
int NT = 40000; Random wr = new Random(5); double[] ww = new double[NT], hh = new double[NT]; for (int t = 0; t < NT; t++) { ww[t] = wr.nextGaussian(); hh[t] = (t > 0 ? .6 * ww[t - 1] : 0) + .3 * ww[t] + wr.nextGaussian(); }
QOpen op = qopen(QData.of("w h", ww, hh), 1, "h").paths(20, 1); QTable ot = op.table(), pt = op.partialTrace();
check("QOpen: information from the past and from the same period (closed form)", near(pt.value("to home"), .5 * Math.log(1 + .36 / 1.09), .01) && near(pt.value("same period"), .5 * Math.log(1.09), .01));
check("QOpen: the parts add up to the information of the whole path", near(pt.value("total"), ot.value("information rate"), 1e-9));
check("QOpen: share of the world in the forecast variance (closed form)", near(op.world(5).get("shares")[0][1], 100 * .45 / 1.45, 1));
check("QOpen: errors before and after the partial trace (closed form)", near(pt.get("errors")[0][0], Math.sqrt(1.45), .015) && near(pt.get("errors")[0][1], Math.sqrt(1.09), .015) && near(pt.get("errors")[0][2], 1, .015));
double cr = Math.sqrt(ot.value("R-sq h")); int GN = 161; double gs = 12.0 / (GN - 1); double[][] psi = new double[GN][GN]; for (int i = 0; i < GN; i++) for (int j = 0; j < GN; j++) { double a = -6 + gs * i, b = -6 + gs * j; psi[i][j] = Math.sqrt(Math.exp(-(a * a - 2 * cr * a * b + b * b) / (2 * (1 - cr * cr))) / (2 * Math.PI * Math.sqrt(1 - cr * cr)) * gs * gs); }
// the partial trace itself, on a grid: rho(h, h') = sum over w of psi(h, w) psi(h', w)
double[][] rho = new double[GN][GN]; for (int i = 0; i < GN; i++) for (int k = 0; k < GN; k++) for (int j = 0; j < GN; j++) rho[i][k] += psi[i][j] * psi[k][j];
double diagOff = 0; for (int i = 0; i < GN; i++) { double a = -6 + gs * i; diagOff = Math.max(diagOff, Math.abs(rho[i][i] / gs - Math.exp(-a * a / 2) / Math.sqrt(2 * Math.PI))); }
double vonN = 0, tr2 = 0; for (double v : new org.hipparchus.linear.EigenDecompositionSymmetric(org.hipparchus.linear.MatrixUtils.createRealMatrix(rho)).getEigenvalues()) if (v > 1e-14) { vonN -= v * Math.log(v); tr2 += v * v; }
check("QOpen: the diagonal of the density matrix of home is the ordinary distribution", diagOff < 1e-8);
check("QOpen: entropy as from the eigenvalues of the density matrix on a grid", near(vonN, ot.value("entropy h"), 1e-6) && near(tr2, Math.sqrt(1 - cr * cr), 1e-6));
double[][] lk = op.links().get("links"); check("QOpen: negativity of a pure pair is atanh of the correlation", near(lk[0][2], .5 * Math.log((1 + lk[0][0]) / (1 - lk[0][0])), 1e-9));
QData zw = QData.read("zambia_world.csv").growth("copper").change("usrate").change("china").growth("kwacha").growth("cpi").between(2010.25, 2026.5).season("cpi", 4);
double[] cps = zw.col("cpi"); double q1 = 0, q3 = 0; int c1 = 0, c3 = 0; for (int i = 0; i < cps.length; i++) { double f = zw.time[i] - Math.floor(zw.time[i]); if (f < .1) { q1 += cps[i]; c1++; } if (f > .4 && f < .6) { q3 += cps[i]; c3++; } }
check("QData: change, growth and season on the world data", cps.length == 66 && near(q1 / c1, q3 / c3, 1e-10));
check("QOpen: the small economy does not move the world", qopen(zw, 1, "kwacha cpi").paths(20, 1).partialTrace().value("to world") < 1e-9 && qopen(zw, 1, "kwacha cpi", false).paths(20, 1).partialTrace().value("to world") > .01);
QTable rl = qopen(zw, 1, "kwacha cpi").rolling(40); check("QOpen: entropy ranks the windows as mutual information does", rl.value("rank correlation") > .95);
check("QData: months", QData.read("zambia_world_monthly.csv").toString().contains("1992M01 to 2026M08"));
System.out.println(done - failed + " of " + done + " checks passed.");

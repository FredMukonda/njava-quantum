// Quantum beliefs in a New Keynesian model: two scenarios for inflation and an interference term. About half a minute.

// ---- Step 1: the model. The last lines say how people think about next quarter's inflation:
//   weight on a hot economy   w = (1 + tanh(strength * inflation last quarter)) / 2
//   chance of high inflation  P = w c + (1 - w)(1 - c) + 2 q sqrt(w (1 - w) c (1 - c))      c is the clarity, fixed at 0.75
//   what they expect          the forecast of the model + gap * (2 P - 1)
// q = 0 is ordinary probability; gap = 0 is an ordinary DSGE model with rational expectations
QDsge m = QDsge.of("New Keynesian with quantum beliefs", "y pi r g u", "e_g e_u e_z",
    "beta = 0.99, sigma = 1.5, kappa = 0.05, phi = 1.7, phiy = 0.1, rhor = 0.7, rhog = 0.8, rhou = 0.5, sg = 0.3, su = 0.2, sz = 0.2, nu = 6, gap = 0.2, lam = 1.5, q = 0", """
    y by households: y  = y(+1) - (r - pi(+1)) / sigma + g
    pi by firms:     pi = beta*pi(+1) + kappa*y + u
    r by bank:       r  = rhor*r(-1) + (1 - rhor)*(phi*pi + phiy*y) + sz*e_z
    g = rhog*g(-1) + sg*e_g
    u = rhou*u(-1) + su*e_u
    """).beliefs("pi: signal pi, gap gap, strength lam, clarity 0.75, interference q").show();

// ---- Step 2: what interference does. The same policy shock, started with inflation above, at and below its average.
// The beliefs are made strong here (gap 0.8), so that the effect can be seen; at the values the US data suggest it is too small to notice
String[] starts = {"above: pi = 1", "at average: pi = 0", "below: pi = -1"};
m.with("gap = 0.8, q = 0").policy("e_z", 1, 12, "r y pi", starts).show();
m.with("gap = 0.8, q = 0.8").policy("e_z", 1, 12, "r y pi", starts).show().plot();

// ---- Step 3: Bayesian estimation on US data (OECD, come with the package)
// nu is the degrees of freedom of the shocks: small means fat tails, and every version of the model may have them
String priors = """
    sigma ~ gamma(1.5, 0.4)
    kappa ~ gamma(0.1, 0.05)
    phi ~ normal(1.7, 0.2)
    phiy ~ gamma(0.12, 0.05)
    rhor ~ beta(0.7, 0.1)
    rhog ~ beta(0.7, 0.15)
    rhou ~ beta(0.5, 0.15)
    sg ~ invgamma(0.3, 0.3)
    su ~ invgamma(0.2, 0.2)
    sz ~ invgamma(0.2, 0.2)
    nu ~ gamma(8, 4)
    gap ~ gamma(0.2, 0.15)
    lam ~ gamma(2, 1)
    q ~ uniform(-1, 1)
    """;
QData us = QData.read("us_1959_2026.csv").between(1984, 2007.75).gap("gdp", 2).rename("gdp", "y");
QPosterior q = m.estimate(us, priors, 20000, 1).show();
q.plot("sigma kappa nu gap lam q");

// ---- Step 4: rational expectations, ordinary beliefs and quantum beliefs, with the same data, priors and fat tails
q.beliefsTest().show();

// ---- Step 5: the test must also be able to say yes. Data made by a model WITH strong interference
QDsge truth = m.with("gap = 0.8, lam = 1, q = 0.8, sg = 0.5, su = 0.3");
truth.estimate(truth.simulate(1500, "y pi r", 3), "kappa ~ gamma(0.1, 0.05); nu ~ gamma(8, 4); gap ~ gamma(0.5, 0.4); lam ~ gamma(1, 0.6); q ~ uniform(-1, 1)", 6000, 1).beliefsTest().show();

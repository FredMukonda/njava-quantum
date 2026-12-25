// A quantum New Keynesian model, estimated on US data 1984Q1 to 2004Q4 (Smets and Wouters data, come with the package). About half a minute.

// ---- Step 1: the model. "y by households" is a decision: it follows the best path with a spread of variance hbar / weight
QDsge m = QDsge.of("New Keynesian", "y pi r g u z dy pinfobs robs", "e_g e_u e_z",
    "beta = 0.99, sigma = 1.5, kappa = 0.05, phi = 1.7, phiy = 0.1, rhor = 0.7, rhog = 0.8, rhou = 0.5, rhoz = 0.3, sg = 0.2, su = 0.1, sz = 0.1, hbar = 0.01", """
    y by households:   y  = y(+1) - (r - pi(+1)) / sigma + g
    pi by firms:       pi = beta*pi(+1) + kappa*y + u
    r by central bank: r  = rhor*r(-1) + (1 - rhor)*(phi*pi + phiy*y) + z
    g = rhog*g(-1) + sg*e_g
    u = rhou*u(-1) + su*e_u
    z = rhoz*z(-1) + sz*e_z
    dy = y - y(-1)
    pinfobs = pi
    robs = r
    """).show();

// ---- Step 2: responses to the shocks and to the quantum spread of each decision maker
m.irf(16, "y pi r").show().plot();

// ---- Step 3: Bayesian estimation, hbar included
QData us = QData.read("us_1947_2004.csv").between(1984, 2004.75).cols("dy pinfobs robs");
QPosterior q = m.estimate(us, """
    sigma ~ gamma(1.5, 0.4)
    kappa ~ gamma(0.1, 0.05)
    phi ~ normal(1.7, 0.2)
    phiy ~ gamma(0.12, 0.05)
    rhor ~ beta(0.7, 0.1)
    rhog ~ beta(0.6, 0.15)
    rhou ~ beta(0.6, 0.15)
    rhoz ~ beta(0.4, 0.15)
    sg ~ invgamma(0.2, 0.2)
    su ~ invgamma(0.1, 0.1)
    sz ~ invgamma(0.1, 0.1)
    hbar ~ gamma(0.02, 0.02)
    """, 40000, 1).show();
q.plot();

// ---- Step 4: do the data want quantum spread, or is hbar = 0 (an ordinary DSGE model) enough?
q.quantumOrClassical().show();

// ---- Step 5: responses and variance shares after estimation
q.irf(16, "y pi r").plot();
q.model.varianceDecomposition(16, "dy pinfobs robs").show();

// ---- Step 6: the quantum DSGE model next to a quantum VAR of the same data
QVar v = qvar(us, 2);
q.model.compare(v, 12).show().plot();

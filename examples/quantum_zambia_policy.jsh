// Quantum beliefs and monetary policy in Zambia: does a rise in the lending rate work the same when inflation is high and when it is low?
// World Bank data 1994 to 2020 (come with the package). About half a minute.
// The sample starts in 1994 because the inflation of 1986 to 1993 (up to 166 percent a year) is another regime, and the
// chains do not settle when both are put in one linear model.

// ---- Step 1: the data. Inflation is 100 log(1 + rate); output is its deviation from a cubic trend over 1978 to 2020
QData zm = QData.read("zambia_policy.csv").gap("gdp", 3).rename("gdp", "y").rename("inflation", "pi").rename("lending", "r").apply("pi", x -> 100 * Math.log(1 + x / 100)).between(1994, 2020);
System.out.println(zm);

// ---- Step 2: a yearly New Keynesian model whose people hold quantum beliefs about next year's inflation
QDsge m = QDsge.of("Zambia with quantum beliefs", "y pi r g u", "e_g e_u e_z",
    "beta = 0.96, sigma = 6, kappa = 0.2, phi = 1.4, phiy = 0.1, rhor = 0.6, rhog = 0.7, rhou = 0.6, sg = 1.5, su = 3, sz = 5, nu = 6, gap = 5, lam = 0.05, q = 0", """
    y by households: y  = y(+1) - (r - pi(+1)) / sigma + g
    pi by firms:     pi = beta*pi(+1) + kappa*y + u
    r by bank:       r  = rhor*r(-1) + (1 - rhor)*(phi*pi + phiy*y) + sz*e_z
    g = rhog*g(-1) + sg*e_g
    u = rhou*u(-1) + su*e_u
    """).beliefs("pi: signal pi, gap gap, strength lam, clarity 0.75, interference q");

// ---- Step 3: estimate it, and ask whether the data want beliefs and interference. With 27 years they cannot say
QPosterior q = m.estimate(zm, """
    sigma ~ gamma(4, 2)
    kappa ~ gamma(0.3, 0.2)
    phi ~ normal(1.3, 0.15)
    phiy ~ gamma(0.12, 0.05)
    rhor ~ beta(0.6, 0.15)
    rhog ~ beta(0.6, 0.15)
    rhou ~ beta(0.5, 0.15)
    sg ~ invgamma(3, 3)
    su ~ invgamma(8, 8)
    sz ~ invgamma(6, 6)
    nu ~ gamma(8, 4)
    gap ~ gamma(6, 4)
    lam ~ gamma(0.06, 0.03)
    q ~ uniform(-1, 1)
    """, 40000, 1).show();
q.plot("sigma kappa nu gap lam q");
q.beliefsTest().show();

// ---- Step 4: a surprise rise in the lending rate (about 5 points), started from three places. The economy is the estimated one;
// the interference value 0.8 is an ILLUSTRATION, because the data do not say what q is
String[] starts = {"inflation at its average: pi = 0", "10 points above: pi = 10", "10 points below: pi = -10"};
System.out.println("No beliefs (rational expectations): one answer, wherever inflation starts");
q.model.with("gap = 0, q = 0").policy("e_z", 1, 8, "r y pi", starts).show();
System.out.println("Beliefs with ordinary probability (q = 0)");
q.model.with("q = 0").policy("e_z", 1, 8, "r y pi", starts).show();
System.out.println("Beliefs with interference, q = 0.8 (illustration)");
q.model.with("q = 0.8").policy("e_z", 1, 8, "r y pi", starts).show();

// ---- Step 5: how large could it be? Gap and strength at the upper end of their 90 percent ranges, ordinary probability and then interference
System.out.println("Strong beliefs, ordinary probability");
q.model.with("gap = 12, lam = 0.12, q = 0").policy("e_z", 1, 8, "r y pi", starts).show();
System.out.println("Strong beliefs with interference, q = 0.8 (illustration)");
q.model.with("gap = 12, lam = 0.12, q = 0.8").policy("e_z", 1, 8, "r y pi", starts).show().plot();

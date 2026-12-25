// A quantum VAR for Zambia: growth, inflation and the change of the kwacha, 1967 to 2024 (World Bank data, comes with the package).

// ---- Step 1: the data. Growth of the exchange rate in percent; prices as 100 log(1 + inflation), so that the 1990s do not rule everything
QData z = QData.read("zambia_1966_2024.csv").growth("kwacha").with("inflation", v -> 100 * Math.log(1 + v / 100));
System.out.println(z);

// ---- Step 2: which action? Potential + velocity, or also acceleration; with or without currents
qorder(z, 3);

// ---- Step 3: the quantum VAR with a potential, a velocity term and currents (several actions fit almost equally well; this is the simplest that lets series lead)
QVar v = qvar(z, 1).show();

// ---- Step 4: does time have a direction (do some series lead others)?
v.arrowOfTime().show();

// ---- Step 5: energy levels (how fast disturbances fade) and entanglement (how closely each series is tied to the others)
v.energies().show();
v.entanglement().show();

// ---- Step 6: a source J switched on for one year. The kwacha comes first: it can move prices and growth in the same year
QVar o = qvar(z.cols("kwacha inflation growth"), 1);
o.irf(10).show().plot();
o.varianceDecomposition(10).show();

// ---- Step 7: the sum over all future paths
v.forecast(5).show().plot();

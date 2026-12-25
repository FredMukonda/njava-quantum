// One series as a quantum particle: Zambia's inflation in three potentials (World Bank data, comes with the package). About 40 seconds.

// ---- Step 1: inflation as 100 log(1 + inflation)
QData z = QData.read("zambia_1966_2024.csv").with("inflation", v -> 100 * Math.log(1 + v / 100));

// ---- Step 2: a spring, supply and demand, or two valleys?
qshapes(z, "inflation");

// ---- Step 3: the quartic potential has the lowest AIC. It may have two valleys (two regimes); here it has one, near 10 percent, and a flat side
// towards high inflation: high inflation lasts longer than a linear model says
QPotential p = qpotential(z, "inflation", "doublewell").show();
p.plot();

// ---- Step 4: where will inflation be in one and in five years, starting from 10 and from 50 percent?
double[] at = {5, 10, 20, 30, 40, 50, 60};
System.out.println("from 10, one year:   " + Arrays.stream(p.density(10, 1, at)).mapToObj(d -> String.format("%.4f", d)).toList());
System.out.println("from 10, five years: " + Arrays.stream(p.density(10, 5, at)).mapToObj(d -> String.format("%.4f", d)).toList());
System.out.println("from 50, one year:   " + Arrays.stream(p.density(50, 1, at)).mapToObj(d -> String.format("%.4f", d)).toList());
System.out.println("from 50, five years: " + Arrays.stream(p.density(50, 5, at)).mapToObj(d -> String.format("%.4f", d)).toList());

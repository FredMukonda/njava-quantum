package njava.quantum;

/** Start here: the quantum VAR, the quantum potential of one series, and the quantum DSGE model. */
public final class Quantum {
    private Quantum() {}

    /** Quantum VAR whose action has a velocity and an acceleration term, with currents. */
    public static QVar qvar(QData d) { return new QVar(d, 2, false); }
    /** Quantum VAR of the given order: 1 velocity, 2 also acceleration, 3 and more: higher derivatives. */
    public static QVar qvar(QData d, int order) { return new QVar(d, order, false); }
    /** Without currents (reversible = true) the action is the one of Baaquie, which is the same forwards and backwards in time. */
    public static QVar qvar(QData d, int order, boolean reversible) { return new QVar(d, order, reversible); }
    /** Compares actions of order 1 to most. */
    public static QTable qorder(QData d, int most) { return QVar.orders(d, most).show(); }

    /** One series in a potential: oscillator, supplydemand or doublewell. */
    public static QPotential qpotential(QData d, String series, String shape) { return new QPotential(d, series, shape); }
    /** Compares the three shapes. */
    public static QTable qshapes(QData d, String series) { return QPotential.compare(d, series).show(); }

    /** What there is, by task. */
    public static void guide() {
        System.out.println("""
            quantum: VAR and DSGE models with path integrals, Hamiltonians and wave functions

            data        QData z = QData.read("zambia_1966_2024.csv").growth("kwacha")        QData.of(table, "growth inflation")
            VAR         qorder(z, 3)            which action?
                        QVar v = qvar(z, 1).show()
                        v.arrowOfTime().show()     v.energies().show()     v.entanglement().show()
                        v.irf(12).show().plot()    v.varianceDecomposition(12).show()    v.forecast(8).show().plot()
            one series  qshapes(z, "inflation")
                        QPotential p = qpotential(z, "inflation", "doublewell").show();   p.plot()
            DSGE        QDsge m = QDsge.of(name, variables, shocks, parameters, equations).show()
                        m.irf(20, "y pi").show().plot()      m.varianceDecomposition(20, "y pi").show()
                        QPosterior q = m.estimate(data, priors).show();   q.plot();   q.quantumOrClassical().show()
                        q.model.compare(v, 12).show().plot()
            beliefs     m = m.beliefs("pi: signal pi, gap gap, strength lam, clarity 0.75, interference q")
                        m.policy("e_z", 1, 8, "r y pi", "high: pi = 10", "low: pi = -10").show().plot()
                        q.beliefsTest().show()     needs priors for gap, q and nu (fat tails)
            examples    example("quantum", "quantum_var")    quantum_potential    quantum_dsge
                        quantum_beliefs    quantum_zambia_policy

            Everything runs on an ordinary computer. "Quantum" is the mathematics, not the machine.""");
    }
}

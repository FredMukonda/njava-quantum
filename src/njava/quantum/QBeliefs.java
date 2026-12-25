package njava.quantum;

import java.util.*;

/**
 * Beliefs held as a quantum state. People consider two scenarios for next period: high (the forecast of the ordinary model plus gap) and low
 * (minus gap). They reach the scenarios along two paths, "the pressure lasts" and "the pressure passes", without settling which path is true.
 * <pre>
 * w = 1/2 (1 + tanh(strength * signal))          weight of "the pressure lasts", from last period's signal
 * c = clarity                                     chance of high along the first path, and of low along the second
 * P(high) = w c + (1 - w)(1 - c) + 2 q sqrt(w (1 - w) c (1 - c))
 * </pre>
 * The last term is the interference of the two paths, q = cos(phase). P(low) has the same term with the opposite sign, because the step from paths to
 * scenarios is unitary; so the two chances always add to 1. With q = 0 this is ordinary probability (beliefs that lean with the signal), and with
 * gap = 0 the model has rational expectations. The people in the model do not foresee their own changes of mood: their forecast is that of the ordinary model.
 */
public final class QBeliefs {
    final int about, signal;
    final String gapName, qName; final Set<String> used = new LinkedHashSet<>();
    private final Formula gap, strength, clarity, inter;

    private QBeliefs(QDsge m, String text) {
        int c = text.indexOf(':'); if (c < 0) throw bad(text);
        about = m.varIndex(text.substring(0, c).strip()); Map<String, String> v = new HashMap<>();
        for (String p : text.substring(c + 1).split(",")) { String[] kv = p.strip().split("\\s+", 2); if (kv.length != 2) throw bad(text); v.put(kv[0], kv[1].strip()); }
        for (String k : v.keySet()) if (!Set.of("signal", "gap", "strength", "clarity", "interference").contains(k)) throw bad(text);
        if (!v.containsKey("signal") || !v.containsKey("gap") || !v.containsKey("strength")) throw bad(text);
        signal = m.varIndex(v.get("signal")); gapName = v.get("gap"); qName = v.getOrDefault("interference", "0");
        List<String> pn = Arrays.asList(m.pars);
        Formula.Names n = (w, s) -> { int i = s == 0 ? pn.indexOf(w) : -1; if (i >= 0) used.add(w); return i; };
        gap = Formula.parse(gapName, n); strength = Formula.parse(v.get("strength"), n); clarity = Formula.parse(v.getOrDefault("clarity", "0.75"), n); inter = Formula.parse(qName, n);
    }

    private static IllegalArgumentException bad(String t) { return new IllegalArgumentException("quantum: write beliefs as \"pi: signal pi, gap gap, strength lam, clarity 0.75, interference q\", not: " + t); }
    static QBeliefs of(QDsge m, String text) { return new QBeliefs(m, text); }

    /** Chance of the high scenario. */
    static double high(double w, double c, double q) { return w * c + (1 - w) * (1 - c) + 2 * q * Math.sqrt(w * (1 - w) * c * (1 - c)); }

    /** Expected value minus the forecast of the ordinary model; NaN when the parameters are not possible. */
    double gapAt(QDsge m, double s) {
        double g = gap.eval(m.par, -1)[0], c = clarity.eval(m.par, -1)[0], q = inter.eval(m.par, -1)[0]; if (g < 0 || c < 0 || c > 1 || q < -1 || q > 1) return Double.NaN;
        return g * (2 * high(0.5 * (1 + Math.tanh(strength.eval(m.par, -1)[0] * s)), c, q) - 1);
    }

    String describe(QDsge m) {
        double c = clarity.eval(m.par, -1)[0], q = inter.eval(m.par, -1)[0];
        return "about " + m.vars[about] + "(+1): the forecast of the ordinary model plus or minus " + njava.Out.f(gap.eval(m.par, -1)[0], 3) + "\nsignal " + m.vars[signal] + "(-1), strength " + njava.Out.f(strength.eval(m.par, -1)[0], 3)
            + ", clarity " + njava.Out.f(c, 3) + ", interference " + njava.Out.f(q, 3) + (q == 0 ? " (ordinary probability)" : "") + "\nchance of the high scenario at rest: " + njava.Out.f(high(0.5, c, q), 3);
    }
}

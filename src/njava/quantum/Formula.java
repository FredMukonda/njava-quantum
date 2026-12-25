package njava.quantum;

import java.util.*;

/** Formulas such as k(+1)^alpha * exp(z) with exact first derivatives (dual numbers). */
abstract class Formula {
    /** Value and derivative with respect to slot d. */
    abstract double[] eval(double[] x, int d);

    interface Names { int slot(String name, int shift); }

    static Formula parse(String s, Names n) {
        Parser p = new Parser(s, n); Formula f = p.sum(); p.skip();
        if (p.i < s.length()) throw p.bad("I do not understand '" + s.substring(p.i) + "'");
        return f;
    }

    private static Formula make(java.util.function.BiFunction<double[], Integer, double[]> f) { return new Formula() { double[] eval(double[] x, int d) { return f.apply(x, d); } }; }

    private static final class Parser {
        final String s; final Names n; int i;
        Parser(String s, Names n) { this.s = s; this.n = n; }
        IllegalArgumentException bad(String m) { return new IllegalArgumentException("quantum: " + m + " in the formula: " + s.strip()); }
        void skip() { while (i < s.length() && Character.isWhitespace(s.charAt(i))) i++; }
        boolean eat(char c) { skip(); if (i < s.length() && s.charAt(i) == c) { i++; return true; } return false; }

        Formula sum() {
            Formula a = product();
            while (true) {
                double sg = eat('+') ? 1 : eat('-') ? -1 : 0; if (sg == 0) return a;
                Formula l = a, r = product(); a = make((x, d) -> { double[] u = l.eval(x, d), v = r.eval(x, d); return new double[]{u[0] + sg * v[0], u[1] + sg * v[1]}; });
            }
        }

        Formula product() {
            Formula a = sign();
            while (true) {
                boolean m = eat('*'), q = !m && eat('/'); if (!m && !q) return a;
                Formula l = a, r = sign();
                a = make((x, d) -> { double[] u = l.eval(x, d), v = r.eval(x, d); return m ? new double[]{u[0] * v[0], u[1] * v[0] + u[0] * v[1]} : new double[]{u[0] / v[0], (u[1] * v[0] - u[0] * v[1]) / (v[0] * v[0])}; });
            }
        }

        Formula sign() {
            if (eat('-')) { Formula f = sign(); return make((x, d) -> { double[] u = f.eval(x, d); return new double[]{-u[0], -u[1]}; }); }
            if (eat('+')) return sign();
            Formula b = atom();
            if (!eat('^')) return b;
            Formula e = sign();
            return make((x, d) -> {
                double[] u = b.eval(x, d), v = e.eval(x, d); double y = Math.pow(u[0], v[0]), g = 0;
                if (u[1] != 0) g += v[0] * Math.pow(u[0], v[0] - 1) * u[1];
                if (v[1] != 0) g += y * Math.log(u[0]) * v[1];
                return new double[]{y, g};
            });
        }

        Formula atom() {
            if (eat('(')) { Formula f = sum(); if (!eat(')')) throw bad("a bracket is not closed"); return f; }
            skip(); int a = i;
            if (i < s.length() && (Character.isDigit(s.charAt(i)) || s.charAt(i) == '.')) {
                var m = java.util.regex.Pattern.compile("(\\d+\\.?\\d*|\\.\\d+)([eE][+-]?\\d+)?").matcher(s); if (!m.find(i) || m.start() != i) throw bad("a number is not written well");
                i = m.end(); double v = Double.parseDouble(m.group()); return make((x, d) -> new double[]{v, 0});
            }
            while (i < s.length() && (Character.isLetterOrDigit(s.charAt(i)) || s.charAt(i) == '_')) i++;
            if (i == a) throw bad(i < s.length() ? "I did not expect '" + s.charAt(i) + "'" : "something is missing at the end");
            String w = s.substring(a, i);
            if (Set.of("exp", "log", "ln", "sqrt").contains(w) && eat('(')) {
                Formula f = sum(); if (!eat(')')) throw bad("a bracket is not closed");
                return make((x, d) -> { double[] u = f.eval(x, d); return switch (w) { case "exp" -> { double y = Math.exp(u[0]); yield new double[]{y, y * u[1]}; } case "sqrt" -> { double y = Math.sqrt(u[0]); yield new double[]{y, u[1] / (2 * y)}; } default -> new double[]{Math.log(u[0]), u[1] / u[0]}; }; });
            }
            int shift = 0; var m = java.util.regex.Pattern.compile("\\s*\\(\\s*([+-]?\\d+)\\s*\\)").matcher(s);
            if (m.find(i) && m.start() == i) { shift = Integer.parseInt(m.group(1)); i = m.end(); if (Math.abs(shift) > 1) throw bad("only (+1) and (-1) can be used; add a variable for longer lags"); }
            int k = n.slot(w, shift); if (k < 0) throw bad("the name " + w + " is not a variable, shock or parameter");
            return make((x, d) -> new double[]{x[k], d == k ? 1 : 0});
        }
    }
}

package njava.quantum;

/** Hermitian matrices of complex numbers: re + i im. */
final class CMat {
    final double[][] re, im;
    CMat(double[][] re, double[][] im) { this.re = re; this.im = im; }

    /** The inverse and the log determinant of a positive definite Hermitian matrix; null when it is not positive definite. */
    record Inverse(CMat inv, double logdet) {}

    Inverse inverse() {
        int n = re.length;
        double[][] lr = new double[n][n], li = new double[n][n];              // Cholesky: K = L L*
        double ld = 0;
        for (int i = 0; i < n; i++) for (int j = 0; j <= i; j++) {
            double a = re[i][j], b = im[i][j];
            for (int m = 0; m < j; m++) { a -= lr[i][m] * lr[j][m] + li[i][m] * li[j][m]; b -= li[i][m] * lr[j][m] - lr[i][m] * li[j][m]; }
            if (i == j) { if (!(a > 1e-14 * Math.abs(re[i][i]))) return null; lr[i][i] = Math.sqrt(a); ld += Math.log(a); }
            else { lr[i][j] = a / lr[j][j]; li[i][j] = b / lr[j][j]; }
        }
        double[][] vr = new double[n][n], vi = new double[n][n];              // V = L^-1
        for (int c = 0; c < n; c++) for (int i = c; i < n; i++) {
            double a = i == c ? 1 : 0, b = 0;
            for (int m = c; m < i; m++) { a -= lr[i][m] * vr[m][c] - li[i][m] * vi[m][c]; b -= lr[i][m] * vi[m][c] + li[i][m] * vr[m][c]; }
            vr[i][c] = a / lr[i][i]; vi[i][c] = b / lr[i][i];
        }
        double[][] r = new double[n][n], q = new double[n][n];                // K^-1 = V* V
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) for (int m = Math.max(i, j); m < n; m++) {
            r[i][j] += vr[m][i] * vr[m][j] + vi[m][i] * vi[m][j];
            q[i][j] += vr[m][i] * vi[m][j] - vi[m][i] * vr[m][j];
        }
        return new Inverse(new CMat(r, q), ld);
    }
}

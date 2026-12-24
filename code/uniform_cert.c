/* uniform_cert D0 l need a1num a2num : one certificate for ALL real d >= D0 (D0 even).
 *
 * With e = 1/d, m = 1-2e, a = -rQ'/(dQ), x = ln r, the report proves for the exact ground state
 *   a_x >= 2a(m-a)  for 0 < a < m,
 *   a_x <= A := 2a(m-a) + 4 a e (S (1 + c/m) + c) / (2a-1),  1/2 < a < m,  where
 *   c = e(1+2e), S = sb t (1 + (2e/m)(t-1)) >= r^2/d, t = (2m-1)a/(m-a),
 * and sb = 1/(2 E(D0)) and E(D0) is the mean of sigma on (0,1) with weight
 *   sigma^{k/2-1} (1+tau)^{-D0}, tau = sigma^m/(2m-1), k = D0-2-4/D0  (E is nondecreasing in d).
 * For g = r^{-(d-2)/2} h(a), h supported in [a1,a2], the quadratic form of L1 on the
 * harmonics of degree l is at most d^2 G(e), where
 *   G(e) = e^2 int h'(a)^2 A da - int Nl h^2 / (A or 2a(m-a)) da,
 *   Nl = 2(1+4e)(1+2e) a^2 (m-a) - ((1-2e)^2/4 + e^2 l(l+d-2)).
 * One fixed space of dimension `need` of piecewise linear h (exact dyadic nodal values) is used
 * for every e in [0,1/D0]; the interval Gram matrix is proved negative definite on each of EC
 * subintervals.  The floating point choice of h has no influence on validity. */
#include "ivtm.h"
#define NC 128
#define SUB 4
#define EC 256
#define NW 1048576
static iv wpow(iv x, int n) { iv r = pt(1.0); while (n > 0) { if (n & 1) r = mul(r, x); x = mul(x, x); n >>= 1; } return r; }
/* E(D0) by sigma = w^D0, all powers of w are integers; every factor is monotone in w */
static iv mean_sigma(int D) {
    int i, q = (D * D - 2 * D - 4) / 2; iv sn = pt(0.0), sd = pt(0.0), c = rat(D, D - 4.0), w, b, f;
    for (i = 0; i < NW; i++) {
        w = mk(i / (double)NW, (i + 1) / (double)NW);           /* exact dyadic */
        b = inv(wpow(add(pt(1.0), mul(c, wpow(w, D - 2))), D));
        f = mul(wpow(w, q - 1), b); sd = add(sd, f); sn = add(sn, mul(f, wpow(w, D)));
    }
    return dvd(sn, sd);
}
static iv SB; static int LL;
static iv f_A(iv a, iv e, iv *low) {
    iv m = sub(pt(1.0), scl(2.0, e)), ma = sub(m, a), c = mul(e, add(pt(1.0), scl(2.0, e))), t, s, b = scl(2.0, mul(a, ma));
    t = dvd(mul(sub(scl(2.0, m), pt(1.0)), a), ma);
    s = mul(mul(SB, t), add(pt(1.0), mul(dvd(scl(2.0, e), m), sub(t, pt(1.0)))));
    s = add(mul(s, add(pt(1.0), dvd(c, m))), c);
    if (low) *low = b;
    return add(b, dvd(mul(scl(4.0, mul(a, e)), s), sub(scl(2.0, a), pt(1.0))));
}
static iv f_N(iv a, iv e) {   /* e^2 l(l+d-2) = l e + l(l-2) e^2 */
    iv m = sub(pt(1.0), scl(2.0, e)), L;
    L = add(scl(0.25, sqr(m)), add(scl(LL, e), scl(LL * (LL - 2.0), sqr(e))));
    return sub(mul(scl(2.0, mul(add(pt(1.0), scl(4.0, e)), add(pt(1.0), scl(2.0, e)))), mul(sqr(a), sub(m, a))), L);
}
static double V[3][NC + 1], ga[NC + 1], sd_[NC + 1], so[NC + 1];
/* floating point helper: k-th lowest eigenvector of the discretised form at e = 1/D0 */
static void choose(int need, double D) {
    int i, k, it, c; double lo_, hi_, x, p, y[NC + 1], z[NC + 1], n, da = ga[1] - ga[0];
    for (i = 1; i < NC; i++) {
        iv e = pt(1.0 / D), l; double A0 = mid(f_A(pt(ga[i] - da / 2), e, 0)), A1 = mid(f_A(pt(ga[i] + da / 2), e, 0));
        double Am = mid(f_A(pt(ga[i]), e, &l)), Nn = mid(f_N(pt(ga[i]), e));
        sd_[i] = (A0 + A1) / (da * da * D * D) - Nn / (Nn > 0 ? Am : mid(l)); so[i] = -A1 / (da * da * D * D);
    }
    for (k = 0; k < need; k++) {
        lo_ = -10.0; hi_ = 10.0;
        for (it = 0; it < 48; it++) {
            x = 0.5 * (lo_ + hi_); c = 0; p = 1.0;
            for (i = 1; i < NC; i++) { p = sd_[i] - x - (i > 1 ? so[i - 1] * so[i - 1] / p : 0.0); if (p == 0.0) p = 1e-300; c += p < 0.0; }
            if (c > k) hi_ = x; else lo_ = x;
        }
        printf("  model eigenvalue %d at d=D0: %.6g (floating point, only used to choose h)\n", k + 1, x);
        for (i = 1; i < NC; i++) V[k][i] = 1.0 + i % (k + 2);
        for (it = 0; it < 4; it++) {
            for (i = 1; i < NC; i++) { y[i] = sd_[i] - x - (i > 1 ? so[i - 1] * so[i - 1] / y[i - 1] : 0.0); if (y[i] == 0.0) y[i] = 1e-300; z[i] = V[k][i] - (i > 1 ? so[i - 1] / y[i - 1] * z[i - 1] : 0.0); }
            for (n = 0.0, i = NC - 1; i > 0; i--) { V[k][i] = (z[i] - (i < NC - 1 ? so[i] * V[k][i + 1] : 0.0)) / y[i]; if (V[k][i] > n) n = V[k][i]; if (-V[k][i] > n) n = -V[k][i]; }
            for (i = 1; i < NC; i++) V[k][i] /= n;
        }
        for (i = 1; i < NC; i++) V[k][i] = (double)(long)(V[k][i] * 1048576.0) / 1048576.0;
        V[k][0] = V[k][NC] = 0.0;
    }
}
static int real_main(int argc, char **argv) {
    int D, need, a1, a2, i, j, k, l, ec; double worst = 1e300, r; iv E;
    if (argc != 6) die("usage: uniform_cert D0 l need a1num a2num   (window [a1num,a2num]/1024)");
    D = atoi(argv[1]); LL = atoi(argv[2]); need = atoi(argv[3]); a1 = atoi(argv[4]); a2 = atoi(argv[5]);
    if (D < 8 || D > 200 || (D & 1) || LL < 0 || need < 1 || need > 3 || a1 <= 512 || a2 <= a1) die("bad arguments");
    if (!(hi(rat(a2, 1024.0)) < lo(sub(pt(1.0), rat(2.0, D))))) die("window must stay below m(1/D0)");
    round_check();
    E = mean_sigma(D); if (!(lo(E) > 0.0)) die("mean not positive");
    SB = pt(hi(inv(scl(2.0, E))));
    printf("D0=%d l=%d: E(D0) in [%.6f, %.6f], s_bar = %.6f, window a in [%d,%d]/1024\n", D, LL, lo(E), hi(E), hi(SB), a1, a2);
    for (i = 0; i <= NC; i++) ga[i] = (a1 + (a2 - a1) * (double)i / NC) / 1024.0;   /* exact dyadic */
    choose(need, D);
    for (ec = 0; ec < EC; ec++) {
        iv e = mk(ec == 0 ? 0.0 : lo(rat(ec, (double)EC * D)), hi(rat(ec + 1.0, (double)EC * D))), G[3][3];
        double da = ga[1] - ga[0];
        for (k = 0; k < 3; k++) for (l = 0; l < 3; l++) G[k][l] = pt(0.0);
        for (i = 0; i < NC; i++) for (j = 0; j < SUB; j++) {
            iv a = mk(ga[i] + da * j / SUB, ga[i] + da * (j + 1) / SUB), low, A = f_A(a, e, &low), NN = f_N(a, e), th = mk(j / (double)SUB, (j + 1) / (double)SUB), q;
            iv w = scl(da / SUB, A), hh[3];
            if (!(lo(low) > 0.0)) die("speed bound not positive");
            /* N/divisor on the branch the cell occupies: divisor A where N>=0, 2a(m-a) where N<0;
             * the hull of both branches if N may change sign in the cell */
            q = lo(NN) >= 0.0 ? dvd(NN, A) : hi(NN) < 0.0 ? dvd(NN, low) : hull(dvd(NN, A), dvd(NN, low)); q = scl(da / SUB, q);
            for (k = 0; k < need; k++) hh[k] = add(pt(V[k][i]), mul(th, sub(pt(V[k][i + 1]), pt(V[k][i]))));
            /* full intervals: the off-diagonal products s1 s2 and hh_k hh_l have no fixed sign, so
             * replacing w or q by one end point would enclose the entries only when need = 1 */
            w = mul(sqr(e), w);
            for (k = 0; k < need; k++) for (l = 0; l <= k; l++) {
                iv s1 = dvd(sub(pt(V[k][i + 1]), pt(V[k][i])), pt(da)), s2 = dvd(sub(pt(V[l][i + 1]), pt(V[l][i])), pt(da));
                G[k][l] = add(G[k][l], sub(mul(w, mul(s1, s2)), mul(q, mul(hh[k], hh[l]))));
            }
        }
        for (k = 0; k < need; k++) {          /* interval LDL^T, all pivots must be < 0 */
            if (!(hi(G[k][k]) < 0.0)) { printf("  subinterval %d pivot %d in [%g, %g]\n", ec, k + 1, lo(G[k][k]), hi(G[k][k])); die("form not negative definite"); }
            r = -hi(G[k][k]) / (hi(G[k][k]) - lo(G[k][k])); if (r < worst) worst = r;
            for (i = k + 1; i < need; i++) for (j = k + 1; j <= i; j++) G[i][j] = sub(G[i][j], dvd(mul(G[i][k], G[j][k]), G[k][k]));
        }
        if (ec == 0 || ec == EC - 1) { printf("  e in [%.6f, %.6f]:", lo(e), hi(e)); for (k = 0; k < need; k++) printf(" pivot%d [%.5g, %.5g]", k + 1, lo(G[k][k]), hi(G[k][k])); printf("\n"); }
    }
    round_check();
    printf("  CERTIFIED for all d >= %d: L1 on degree l=%d has at least %d negative direction(s) with compact support; smallest |pivot|/width %.3g\n", D, LL, need, worst);
    return 0;
}
ENTRY(real_main)

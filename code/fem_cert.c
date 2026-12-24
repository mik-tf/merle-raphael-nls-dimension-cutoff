/* fem_cert.c: certified count of negative directions of the L1 form in the
 * channel l, by an interval LDL^T of a tridiagonal finite element matrix.
 *   g = r^{-q} k(r),  q = (d-2)/2 (d even) or (d-3)/2 (d odd),  b = l + (d-2)/2
 *   F = int [ g'^2 + l(l+d-2) g^2/r^2 + V1 g^2 ] r^{d-1} dr
 *     = int [ r k'^2   + (b^2/r + r V1) k^2 ] dr            (d even)
 *     = int [ r^2 k'^2 + (b^2 - 1/4 + r^2 V1) k^2 ] dr      (d odd)
 * for k continuous, piecewise linear on the exact dyadic grid, k = 0 at the first
 * grid point and beyond the last one.  Such a k gives a compactly supported H^1
 * profile that vanishes near 0, so there is no truncation error of any kind.
 * mode c = 0: free count.   mode c = 1 (l = 0): count on the subspace
 *   (g,Q) = (g,Lam Q) = 0, from neg(T|ker C') = neg T + neg(-C' T^{-1} C) - 2.
 *   In mode 1 the grid goes on past the shooting range with the tail enclosure.
 * usage: fem_cert d l c need Rend gridfactor   (in mode 1, Rend = 0 means the whole tail grid) */
#include "ivtm.h"
#define MX 12288
static iv Dg[MX], Of[MX], Ca[MX], Cb[MX];
static tm Tw;                                                              /* the polynomial t */
static void hat(tm f, iv *L, iv *R) {                                      /* int f phi_left, int f phi_right */
    tm a = tintw(f, 0), b = tintw(tmul(Tw, f), 0); *R = dvd(tend(&b), pt(H)); *L = sub(tend(&a), *R);
}
static __attribute__((noinline)) int real_main(int argc, char **argv) {
    traj T; tm U, P, V, W, B, G; iv K, b2, Q, x, y, z, st, h, S11, S12, S22, za, zb, p, q, dt;
    int d, l, c, need, n, i, neg_ = 0, tot, sn; double Rend, rel = 1e300, rr;
    if (argc != 7) return 2;
    d = DIM = atoi(argv[1]); l = atoi(argv[2]); c = atoi(argv[3]); need = atoi(argv[4]); Rend = atoi(argv[5]); GRID = 1.0 / atoi(argv[6]);
    if (d < 4 || l < 0 || (c && l)) return 2;
    traj_init(&T, ground(1));
    K = mul(add(pt(1.0), rat(4.0, d)), rat(2.0, d)); b2 = scl(0.25, sqr(pt(2.0 * l + d - 2.0)));
    if (d & 1) b2 = sub(b2, pt(0.25));
    Tw = tcon(pt(0.0)); Tw.c[1] = pt(1.0);
    do traj_step(&T, &U, &P); while (T.r < 0.125); Q = pt(1.0); n = 0;      /* skip [0,1/8]; Q scaled to 1 at r = 1/8 */
    for (;;) {
        if (!c && !(T.r < Rend && wid(lget(&T.L, 1)) < 1e-3)) break;
        if (c && !tln && (T.r > 14.0 || wid(lget(&T.L, 1)) > 1e-6)) tail_build(&T, 1.0 / 64.0, 64 * 40);
        if ((tln && tlj == 64 * 36) || (c && Rend > 0.0 && T.r >= Rend)) break;
        if (n + 2 >= MX) die("too many nodes");
        cell_step(&T, &U, &P); h = pt(H);
        V = tscl(K, tmul(tmul(TR, TR), tmul(P, U)));                       /* r V1 */
        if (d & 1) { W = tmul(TR, V); W.c[0] = add(W.c[0], b2); G = tmul(TR, TR); }
        else { W = tadd(tscl(b2, TW), V); G = TR; }
        G = tintw(G, 0); st = dvd(tend(&G), sqr(h));
        B = tmul(Tw, W); hat(W, &x, &y); hat(B, &q, &z); z = dvd(z, h);    /* y = int W t/h, z = int W t^2/h^2 */
        Dg[n] = add(Dg[n], add(st, add(sub(x, y), z)));                    /* (1-s)^2 = (1-s) - s + s^2 */
        Of[n] = add(neg(st), sub(y, z)); Dg[n + 1] = add(st, z);
        if (c) {
            B = flow_exp(P); G = tscl(Q, B); Q = mul(Q, tend(&B)); B = G;
            for (i = 0; i < ((d & 1) ? (d + 1) / 2 : d / 2); i++) B = tmul(B, TR);
            G = tmul(TR, P); G.c[0] = add(G.c[0], rat(d, 2.0)); G = tmul(B, G);
            hat(B, &x, &y); Ca[n] = add(Ca[n], x); Ca[n + 1] = y;
            hat(G, &x, &y); Cb[n] = add(Cb[n], x); Cb[n + 1] = y;
        }
        n++;
    }
    /* unknowns: nodes 1..n-1 (k = 0 at nodes 0 and n) */
    printf("  grid: r = 1/8 .. %g, %d free nodes, p width at the end %.2e\n", T.r, n - 1, wid(lget(&T.L, 1)));
    S11 = S12 = S22 = pt(0.0); p = pt(1.0); za = zb = pt(0.0);
    for (i = 1; i < n; i++) {
        q = Dg[i]; dt = pt(0.0);
        if (i > 1) { dt = dvd(Of[i - 1], p); q = sub(q, mul(Of[i - 1], dt)); }
        if (!(lo(q) > 0.0 || hi(q) < 0.0)) { if (c || neg_ < need) die("pivot sign not decided"); break; }
        if (hi(q) < 0.0) neg_++;
        rr = (lo(q) > 0.0 ? lo(q) : -hi(q)) / wid(q); rel = mn(rel, rr); p = q;
        if (!c && neg_ == need) break;                                      /* the leading block already has them */
        if (c) {
            za = sub(Ca[i], mul(dt, za)); zb = sub(Cb[i], mul(dt, zb));
            S11 = add(S11, dvd(sqr(za), p)); S12 = add(S12, dvd(mul(za, zb), p)); S22 = add(S22, dvd(sqr(zb), p));
        }
    }
    printf("  negative pivots: %d, smallest |pivot|/width %.3g\n", neg_, rel); tot = neg_;
    if (c) {                                                               /* S = C' T^{-1} C ; neg(-S) = pos(S) */
        dt = sub(mul(S11, S22), sqr(S12)); 
        printf("  S11 [%.6g,%.6g] S22 [%.6g,%.6g] det [%.6g,%.6g]\n", lo(S11), hi(S11), lo(S22), hi(S22), lo(dt), hi(dt));
        if (hi(dt) < 0.0) sn = 1;
        else if (lo(dt) > 0.0 && lo(S11) > 0.0) sn = 2;
        else if (lo(dt) > 0.0 && hi(S11) < 0.0) sn = 0;
        else die("constraint matrix sign not decided");
        rel = mn(rel, (lo(dt) > 0.0 ? lo(dt) : -hi(dt)) / wid(dt)); tot = neg_ + sn - 2;
    }
    if (tot < need) die("not enough negative directions");
    round_check();
    printf("  CERTIFIED d=%d L1 l=%d %s: at least %d negative direction(s); smallest sign/width ratio %.3g\n",
           d, l, c ? "on (g,Q)=(g,Lam Q)=0" : "free", tot, rel);
    return 0;
}
ENTRY(real_main)

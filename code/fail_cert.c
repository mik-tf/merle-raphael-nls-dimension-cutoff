/* fail_cert.c: certified negative direction for the Merle-Raphael form in the
 * nonradial channel l = 2.
 *   eps1 = r^2 Q^a (1 + b r^2) Y_2(theta),  eps2 = 0,   Q(0) scaled to 1 inside Q^a.
 *   F = int [ (g')^2 + 2d g^2/r^2 + V1 g^2 ] r^{d-1} dr,  M = int g^2 r^{d-1} dr
 * usage: fail_cert d a_num a_den b_num b_den Rend */
#include "ivtm.h"
static __attribute__((noinline)) int real_main(int argc, char **argv) {
    traj T; tm U, P, B, S, Z, D, W, X, I; iv a, b, F, M, Bv, Be, K, u; double an, ad, bn, bd, Rend, k, lam, tF, tM, br, A[256], G[8], c;
    int d, i, n, m;
    if (argc != 7) return 2;
    d = DIM = atoi(argv[1]); an = atoi(argv[2]); ad = atoi(argv[3]); bn = atoi(argv[4]); bd = atoi(argv[5]); Rend = atoi(argv[6]);
    a = rat(an, ad); b = rat(bn, bd);
    traj_init(&T, ground(1));
    F = M = pt(0.0); Bv = pt(1.0);
    K = mul(add(pt(1.0), rat(4.0, d)), rat(2.0, d));                 /* c 2/d for L1 */
    while (T.r < Rend && wid(lget(&T.L, 1)) < 1e-4) {
        traj_step(&T, &U, &P);
        B = flow_exp(tscl(scl(2.0, a), P)); Be = Bv; Bv = mul(Bv, tend(&B));     /* Q^{2a} = Be * B on this step */
        X = tmul(TR, TR); S = tscl(b, X); S.c[0] = add(S.c[0], pt(1.0));        /* S = 1 + b r^2 */
        Z = tmul(TR, P);                                                        /* r p */
        D = tscl(a, Z); D.c[0] = add(D.c[0], pt(2.0));
        D = tadd(tmul(D, S), tscl(scl(2.0, b), X));                             /* r g' / (r^2 Q^a) */
        W = tscl(K, tmul(X, tmul(Z, U))); W.c[0] = add(W.c[0], pt(2.0 * d));    /* 2d + r^2 V1 */
        X = B; for (i = 0; i < d + 1; i++) X = tmul(X, TR);                     /* r^{d+1} Q^{2a} */
        I = tintw(tmul(X, tadd(tmul(D, D), tmul(W, tmul(S, S)))), 0); F = add(F, mul(Be, tend(&I)));
        I = tintw(tmul(X, tmul(tmul(TR, TR), tmul(S, S))), 0); M = add(M, mul(Be, tend(&I)));
    }
    u = lget(&T.L, 0); Rend = T.r; k = kappa(u, Rend); m = (int)((an * (d - 1)) / ad); if (m * ad > an * (d - 1)) m--; lam = -((-2.0 * k) * lo(a)); br = mag(b);
    /* tail: V1 < 0, |p| <= 1+(d-1)/r, Q^{2a}(r) <= Q^{2a}(R) (r/R)^{-a(d-1)} e^{-2 a kappa (r-R)}
     * |r g'/(r^2Q^a)| <= c0 + c1 r + c2 r^2 + c3 r^3 */
    c = hi(a);
    G[0] = 2.0 + c * (d - 1); G[1] = c; G[2] = br * (G[0] + 2.0); G[3] = br * c;
    for (i = 0; i < 256; i++) A[i] = 0.0;
    for (i = 0; i < 4; i++) for (n = 0; n < 4; n++) A[d + 1 + i + n] += G[i] * G[n];
    A[d + 1] += 2.0 * d; A[d + 3] += 4.0 * d * br; A[d + 5] += 2.0 * d * br * br;
    tF = hi(Bv) * tail_int(A, d + 7, m, Rend, lam);
    for (i = 0; i < 256; i++) A[i] = 0.0;
    A[d + 3] = 1.0; A[d + 5] = 2.0 * br; A[d + 7] = br * br;
    tM = hi(Bv) * tail_int(A, d + 7, m, Rend, lam);
    printf("  at R=%g: u in [%.6g,%.6g], p in [%.6g,%.6g], kappa=%.6g\n", Rend, lo(u), hi(u), lo(lget(&T.L, 1)), hi(lget(&T.L, 1)), k);
    F.h = F.h + tF; M.h = M.h + tM;                                             /* F tail only used upwards */
    printf("  F(0,R)+tail upper: F <= %a ~ %.8g (enclosure width %.2e, tail <= %.2e); M in [%.8g, %.8g]\n", F.h, F.h, wid(F), tF, lo(M), hi(M));
    if (!(F.h < 0.0 && lo(M) > 0.0)) die("form not certified negative");
    round_check();
    printf("  CERTIFIED d=%d l=2 a=%g/%g b=%g/%g : F < 0, quotient F/M <= %.8g ; |F|/(width+tail) = %.3g\n",
           d, an, ad, bn, bd, F.h / hi(M), -F.h / (wid(F) + tF));
    return 0;
}
ENTRY(real_main)

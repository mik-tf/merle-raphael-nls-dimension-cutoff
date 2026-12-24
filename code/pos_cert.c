/* pos_cert.c: certified lower bound (Spectral Property) for given d.
 *   A = (1-del)(-Lap) + V - del e^{-r},  V = c (2/d) r p u,  c = 1+4/d (L1) or 1 (L2)
 * In channel l write U = r^l G, D = d+2l:  G' = H, H' = -(D-1)H/r + Vt G - Ft,
 *   Vt = (V - del e^{-r})/(1-del),  Ft = F/(1-del),  f = r^l F.
 * phi: regular solution of A phi = 0;  z = upper bound for its zeros on (0,inf);
 * W_i: solution of A W_i = f_i decaying at infinity (finite energy);
 * K_ij = <W_i, f_j>.  If the span of some z combinations of the W_i has negative
 * definite K then A >= 0 on the orthogonal complement of the f_i.
 * usage: pos_cert d del_num del_den */
#include "ivtm.h"
#define MAXP 64
static double Del; static iv A0u; static int verbose = 1;

static tm xmul(tm a, int n) { while (n-- > 0) a = tmul(a, TR); return a; }
static double dabs(double x) { return x < 0 ? -x : x; }

/* absolute tail integrals from R on, given u(R)<=u, Q(R)<=b, e^{-R}<=g:
 * e = int s|Vt|, es = int s^2/R |Vt|, tF_j = int s|Ft_j|, tK_j = int |F_j| s^{D-1} (times s/R if D=2) */
static void tails(double R, double u, double b, double g, double kap, int D, int nf, const int *fk, iv om, iv c, double *e, double *es, double *tF, double *tK) {
    double av[MAXP], lam = -((-4.0 * kap) / DIM); int i, j, k, m = (DIM - 1) / 2;
    for (i = 0; i < MAXP; i++) av[i] = 0.0;
    av[1] = DIM - 1.0; av[2] = 1.0; *e = hi(om) * hi(c) * u * tail_int(av, 2, 1, R, lam);
    av[1] = 0.0; av[2] = DIM - 1.0; av[3] = 1.0; *es = hi(om) * hi(c) * u * tail_int(av, 3, 1, R, lam) / R;
    for (i = 0; i < MAXP; i++) av[i] = 0.0;
    av[1] = 1.0; *e = *e + hi(om) * Del * g * tail_int(av, 1, 0, R, 1.0);
    av[1] = 0.0; av[2] = 1.0; *es = *es + hi(om) * Del * g * tail_int(av, 2, 0, R, 1.0) / R;
    for (j = 0; j < nf; j++) {
        double c0 = fk[j] == 0 ? 1.0 : fk[j] == 1 ? DIM / 2.0 + (DIM - 1) : DIM * DIM / 4.0 + 2.0 * (DIM - 1), c1 = fk[j], c2 = fk[j] == 2;
        for (i = 0; i < MAXP; i++) av[i] = 0.0;
        av[1] = c0; av[2] = c1; av[3] = c2; tF[j] = hi(om) * b * tail_int(av, 3, m, R, kap);
        for (i = 0; i < MAXP; i++) av[i] = 0.0;
        k = D == 2 ? D : D - 1; av[k] = c0; av[k + 1] = c1; av[k + 2] = c2;
        tK[j] = b * tail_int(av, k + 2, m, R, kap); if (D == 2) tK[j] = tK[j] / R;
    }
}
static int channel(int typ, int l) {
    int D = DIM + 2 * l, nf = l == 0 ? 2 : (l == 1 && typ == 1 ? 1 : 0), fk[2] = {0, 0}, i, j, k, z = 0, run = 0, rs = 0, w, ok = 0;
    traj T; lset S[3]; tm U, P, B, E, V, Z, X1, Y1, X2, Y2, XP, YP, one, a22, F[2], I, zero; iv Bv = pt(1.0), Be, Gv = pt(1.0), J[2][2], zz[2], K[3][2], s0[3], s1[3];
    iv c, om, G, HH, q, L[3], KK[2][2], det, RR, g0[3], h0[3], a0; double R, u, kap, e, ep, es, tF[2], tK[2], SN[3], er[3], dl, al = 0;
    if (l == 0) { fk[0] = typ == 1 ? 0 : 1; fk[1] = typ == 1 ? 1 : 2; }      /* 0: Q, 1: LamQ, 2: Lam^2 Q */
    c = mul(typ == 1 ? add(pt(1.0), rat(4.0, DIM)) : pt(1.0), rat(2.0, DIM));
    dl = Del; om = inv(sub(pt(1.0), pt(dl)));
    traj_init(&T, A0u); zero = tcon(pt(0.0)); one = tcon(pt(1.0));
    lbox(&S[0], pt(1.0), pt(0.0)); for (i = 1; i <= nf; i++) lbox(&S[i], pt(0.0), pt(0.0));
    for (i = 0; i < 3; i++) for (j = 0; j < 2; j++) K[i][j] = pt(0.0);
    tln = 0;                                                                 /* shooting, then the tail grid of ivtm.h */
    for (;;) {
        if (!tln && (T.r >= 14.0 || wid(lget(&T.L, 1)) > 1e-6)) tail_build(&T, 1.0 / 64.0, 64 * 40);
        if (tln && tlj == 64 * 36) break;                                    /* the last cells lack a sharp w */
        cell_step(&T, &U, &P); w = R0 == 0.0 ? D - 1 : 0;
        B = flow_exp(P); Be = Bv; Bv = mul(Bv, tend(&B));                    /* Q = Be B */
        E = flow_exp(tcon(pt(-1.0))); I = E; E = tscl(Gv, E); Gv = mul(Gv, tend(&I));
        Z = tmul(TR, P);
        V = tscl(om, tsub(tscl(c, tmul(Z, U)), tscl(pt(dl), E)));
        a22 = w ? zero : tscl(pt(-(D - 1.0)), TW);
        flow_lin(&zero, &one, &V, &a22, 0, 0, w, pt(1.0), pt(0.0), &X1, &Y1);
        if (!w) flow_lin(&zero, &one, &V, &a22, 0, 0, 0, pt(0.0), pt(1.0), &X2, &Y2); else X2 = Y2 = zero;
        J[0][0] = tend(&X1); J[1][0] = tend(&Y1); J[0][1] = tend(&X2); J[1][1] = tend(&Y2);
        for (j = 0; j < nf; j++) {
            if (fk[j] == 0) F[j] = B;
            else if (fk[j] == 1) { F[j] = Z; F[j].c[0] = add(F[j].c[0], rat(DIM, 2.0)); F[j] = tmul(F[j], B); }
            else { I = tneg(U); I.c[0] = add(I.c[0], pt(1.0)); I = tadd(tmul(tmul(TR, TR), I), tscl(pt(2.0), Z));
                   I.c[0] = add(I.c[0], rat((double)DIM * DIM, 4.0)); F[j] = tmul(I, B); }
        }
        /* zeros of phi */
        s0[0] = lget(&S[0], 0); s1[0] = lget(&S[0], 1);
        for (k = 0; k < 4; k++) {
            iv t = mk(k * H / 4, (k + 1) * H / 4); int a;
            G = add(mul(s0[0], teval(&X1, t)), mul(s1[0], teval(&X2, t)));
            HH = add(mul(s0[0], teval(&Y1, t)), mul(s1[0], teval(&Y2, t)));
            a = !(lo(G) > 0.0 || hi(G) < 0.0);
            if (a) { int s = lo(HH) > 0.0 ? 1 : hi(HH) < 0.0 ? -1 : 0;
                if (!s || (run && s != rs)) die("zero of phi not isolated");
                if (!run) z++;
                run = 1; rs = s; }
            else run = 0;
        }
        for (i = 0; i <= nf; i++) {
            s0[i] = lget(&S[i], 0); s1[i] = lget(&S[i], 1);
            if (i) { I = tneg(tscl(om, F[i - 1])); flow_lin(&zero, &one, &V, &a22, 0, &I, w, pt(0.0), pt(0.0), &XP, &YP); }
            for (j = 0; j < nf; j++) {
                tm f = xmul(F[j], D - 1), I1 = tintw(tmul(X1, f), 0), I2 = tintw(tmul(X2, f), 0);
                q = add(mul(s0[i], tend(&I1)), mul(s1[i], tend(&I2)));
                if (i) { I1 = tintw(tmul(XP, f), 0); q = add(q, mul(Be, tend(&I1))); }
                K[i][j] = add(K[i][j], mul(Be, q));
            }
            for (k = 0; k < 2; k++) {
                zz[k] = add(mul(J[k][0], pt(S[i].m[0])), mul(J[k][1], pt(S[i].m[1])));
                if (i) zz[k] = add(zz[k], mul(Be, tend(k ? &YP : &XP)));
            }
            lstep(&S[i], J, zz);
        }
    }
    if (run) die("phi may vanish at R");
    /* ---- tail r >= R ---- */
    R = T.r; RR = pt(R); u = hi(lget(&T.L, 0)); kap = kappa(lget(&T.L, 0), R);
    tails(R, u, hi(Bv), hi(Gv), kap, D, nf, fk, om, c, &e, &es, tF, tK);
    ep = D == 2 ? es : e / (D - 2.0);
    if (!(ep < 0.5)) die("tail potential too large");
    for (i = 0; i <= nf; i++) {
        double b, tf = i ? tF[i - 1] : 0.0;
        g0[i] = lget(&S[i], 0); h0[i] = mul(RR, lget(&S[i], 1)); a0 = D == 2 ? h0[i] : add(g0[i], dvd(h0[i], pt(D - 2.0)));
        b = mx(mag(g0[i]), mag(a0)) + (D == 2 ? tf : tf / (D - 2.0));
        SN[i] = b / -(ep - 1.0);
        L[i] = add(h0[i], mul(pt(D - 2.0), g0[i])); er[i] = SN[i] * ep + (D == 2 ? tf : tf / (D - 2.0));
        if (!i) {                                                            /* zeros of phi on (R,inf) */
            int none = (lo(g0[0]) > 0.0 && lo(a0) > SN[0] * ep && (D == 2 || lo(g0[0]) > SN[0] * ep)) || (hi(g0[0]) < 0.0 && -hi(a0) > SN[0] * ep && (D == 2 || -hi(g0[0]) > SN[0] * ep));
            if (verbose) printf("  L%d l=%d: R=%g, zeros of phi: [0,R] <= %d, tail <= %d;", typ, l, R, z, !none);
            z += !none;                                                      /* ep < 1: at most one */
        }
    }
    if (z == 0) { printf(" index 0, form >= 0  OK\n"); return 1; }
    if (nf == 0) { printf(" FAIL (no constraint)\n"); return 0; }
    /* signed quadrature of the leading tail terms over cells of length H up to R + 20:
     * with v = r^{(d-1)/2} Q, -v'/v lies in [kappa(r), 1 + (d-1)(d-3)/(8 r^2)].
     * flow_exp of a constant interval encloses e^{at} for both end values a, hence by
     * comparison Q(r+t)/Q(r) and its integral for the true, varying p. */
    {   double r = R, e2, es2, tF2[2], tK2[2]; iv uc = lget(&T.L, 0), Qc = Bv, gc = Gv, qF[2], MK[2], half = rat(DIM - 1.0, 2.0);
        qF[0] = qF[1] = MK[0] = MK[1] = pt(0.0);
        set_step(1.0 / 128.0);                                               /* exact dyadic cells */
        for (; r < R + 20.0; r += H) {
            iv s = mk(r, r + H), kp = pt(0.0), vq, pp, Iq, Iu, Ig, rho, Rs = dvd(RR, s), pw = pt(1.0), sp = pt(1.0), Fp[2], um; tm Eq, Eu, Eg;
            kp = DIM > 3 ? dvd(rat((DIM - 1.0) * (DIM - 3.0), 8.0), sqr(pt(r))) : kp;
            vq = mk(kappa(uc, r), hi(add(pt(1.0), kp)));                     /* -v'/v */
            pp = neg(add(vq, dvd(half, s)));                                 /* p = Q'/Q */
            Eq = flow_exp(tcon(pp)); Eu = flow_exp(tcon(mul(rat(4.0, DIM), pp))); Eg = flow_exp(tcon(pt(-1.0)));
            um = mul(uc, teval(&Eu, mk(0.0, H)));
            { tm t = tintw(Eq, 0); Iq = mul(Qc, tend(&t)); t = tintw(Eu, 0); Iu = mul(uc, tend(&t)); t = tintw(Eg, 0); Ig = mul(gc, tend(&t)); }
            for (k = 0; k < D - 2; k++) pw = mul(pw, Rs);                     /* (R/s)^{D-2} */
            for (k = 0; k < D - 1; k++) sp = mul(sp, s);
            rho = neg(mul(s, vq));                                           /* r v'/v, so r p = rho - (d-1)/2 */
            for (j = 0; j < nf; j++) {
                if (fk[j] == 0) Fp[j] = pt(1.0);
                else if (fk[j] == 1) Fp[j] = add(rat(1.0, 2.0), rho);
                else Fp[j] = add(add(rat(DIM * DIM / 4.0 - (DIM - 1.0), 1.0), scl(2.0, rho)), mul(sqr(s), sub(pt(1.0), um)));
                qF[j] = add(qF[j], mul(mul(om, s), mul(Fp[j], Iq)));
                MK[j] = add(MK[j], mul(mul(pw, sp), mul(Fp[j], Iq)));
            }
            for (i = 0; i <= nf; i++) {
                iv Gm = D == 2 ? add(g0[i], mul(h0[i], mk(0.0, hi(sub(dvd(s, RR), pt(1.0)))))) : add(add(g0[i], dvd(h0[i], pt(D - 2.0))), neg(mul(dvd(h0[i], pt(D - 2.0)), pw)));
                L[i] = add(L[i], mul(mul(om, mul(s, Gm)), sub(mul(c, mul(mul(s, pp), Iu)), mul(pt(dl), Ig))));
            }
            Qc = mul(Qc, tend(&Eq)); uc = mul(uc, tend(&Eu)); gc = mul(gc, tend(&Eg));
        }
        tails(r, hi(uc), hi(Qc), hi(gc), kappa(uc, r), D, nf, fk, om, c, &e2, &es2, tF2, tK2);
        for (i = 0; i <= nf; i++) {
            double gm = D == 2 ? (mag(g0[i]) + mag(h0[i])) * (r / R) : mag(g0[i]) + 2.0 * mag(h0[i]);
            L[i] = add(L[i], sym(er[i] * (D == 2 ? es : e) + gm * (D == 2 ? es2 : e2)));
            if (i) L[i] = sub(L[i], add(qF[i - 1], sym(tF2[i - 1])));
        }
        for (i = 0; i < nf; i++) {                                           /* W = U_i + co phi -> 0: W = W(R)(R/s)^{D-2} + error */
            iv co = neg(dvd(L[i + 1], L[0])), gw = add(g0[i + 1], mul(co, g0[0]));
            double tf = D == 2 ? tF[i] : tF[i] / (D - 2.0), sw = (mag(gw) + tf) / -(ep - 1.0), ew = sw * ep + tf;
            for (j = 0; j < nf; j++) KK[i][j] = add(add(K[i + 1][j], mul(co, K[0][j])), add(mul(gw, add(MK[j], sym(tK2[j]))), sym(ew * tK[j])));
        }
    }
    if (nf == 1) {
        printf(" K = [%.8g,%.8g]", lo(KK[0][0]), hi(KK[0][0]));
        ok = z == 1 && hi(KK[0][0]) < 0.0; if (ok) printf(" |K|/width %.2g", -hi(KK[0][0]) / wid(KK[0][0]));
    } else {
        q = isect(KK[0][1], KK[1][0]); det = sub(mul(KK[0][0], KK[1][1]), sqr(q));
        printf(" K11=[%.8g,%.8g] K12=[%.8g,%.8g] K22=[%.8g,%.8g] det=[%.8g,%.8g]", lo(KK[0][0]), hi(KK[0][0]), lo(q), hi(q), lo(KK[1][1]), hi(KK[1][1]), lo(det), hi(det));
        if (z == 1) {                                                        /* one negative direction (al,1) or (1,0) */
            if (hi(KK[0][0]) < 0.0) { ok = 1; printf(" |K11|/width %.2g", -hi(KK[0][0]) / wid(KK[0][0])); }
            else { al = -mid(q) / mid(KK[0][0]); G = add(add(mul(sqr(pt(al)), KK[0][0]), scl(2.0 * al, q)), KK[1][1]);
                   ok = hi(G) < 0.0; printf(" K(al,1)=[%.8g,%.8g] al=%.4g ratio %.2g", lo(G), hi(G), al, dabs(hi(G)) / wid(G)); }
        } else if (z == 2) { ok = hi(KK[0][0]) < 0.0 && lo(det) > 0.0; printf(" ratio K11 %.2g det %.2g", -hi(KK[0][0]) / wid(KK[0][0]), lo(det) / wid(det)); }
    }
    printf("%s\n", ok ? "  OK" : "  FAIL"); return ok;
}
static __attribute__((noinline)) int real_main(int argc, char **argv) {
    int ok = 1, radial = argc == 5; if (argc != 4 && !radial) return 2;    /* fifth argument: radial channels only */
    DIM = atoi(argv[1]); Del = lo(rat(atoi(argv[2]), atoi(argv[3]))); A0u = ground(1); setvbuf(stdout, 0, _IOLBF, 0);
    ok &= channel(1, 0); if (!radial) { ok &= channel(1, 1); ok &= channel(1, 2); }
    ok &= channel(2, 0); if (!radial) { ok &= channel(2, 1); ok &= channel(2, 2); }
    round_check();
    if (radial) printf(ok ? "CERTIFIED d=%d: the radial (l = 0) part of the Spectral Property holds with delta = %a ~ %.6g\n" : "NOT CERTIFIED d=%d radial delta %a ~ %g\n", DIM, Del, Del);
    else printf(ok ? "CERTIFIED d=%d: Spectral Property holds with delta = %a ~ %.6g (l >= 3 follows from l = 2)\n" : "NOT CERTIFIED d=%d delta %a ~ %g\n", DIM, Del, Del);
    return !ok;
}
ENTRY(real_main)

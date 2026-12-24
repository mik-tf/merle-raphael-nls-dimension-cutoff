/* ivtm.h: outward rounded double intervals, one step Taylor models, and a
 * certified enclosure of the ground state Q of -Lap Q + Q - Q^{1+4/d} = 0.
 *
 * Rounding: the whole program runs with the SSE rounding mode "up", set by
 * writing MXCSR with ldmxcsr inside a volatile asm (this is what fesetround(FE_UPWARD) does on x86-64
 * for SSE code; the libc routine is not used because it lives in libm).
 * An interval [lo,hi] is stored as (m,h) = (-lo,hi): rounding both up is
 * outward rounding.  Only + - * / on doubles are used.
 */
#ifndef IVTM_H
#define IVTM_H
#include <stdio.h>
#include <stdlib.h>
#define UNUSED __attribute__((unused))

#if defined(__FMA__) || defined(__FAST_MATH__) || !defined(__SSE2_MATH__)
#error "compile with SSE2 maths, no FMA, no fast-math"
#endif


typedef struct { double m, h; } iv;              /* [-m, h] */
static double lo(iv a) { return -a.m; }
static double hi(iv a) { return a.h; }
/* Rounding barrier.  ENTRY(f) defines main: it sets MXCSR (round up, FTZ and DAZ
 * off) in a volatile asm with a memory clobber, tests the mode on operands read
 * through volatiles, and only then calls f through a volatile function pointer.
 * The compiler cannot see the target of that call, so no floating point
 * operation of f can be moved in front of the mode change or folded into main.
 * round_check() repeats the test before every CERTIFIED line and after f. */
static unsigned get_csr(void) { unsigned c; __asm__ volatile("stmxcsr %0" : "=m"(c) : : "memory"); return c; }
static void set_csr(unsigned c) { __asm__ volatile("ldmxcsr %0" : : "m"(c) : "memory"); }
static __attribute__((noinline)) void round_check(void) {
    volatile double one = 1.0, tiny = 0x1p-80, three = 3.0, mone = -1.0, a, b, c, d, e, f;
    a = one + tiny; b = mone - tiny; c = one / three; d = mone / three; e = (one + 0x1p-30) * (one + 0x1p-30); f = one - tiny;
    if ((get_csr() & 0xE040u) != 0x4000u || a != 1.0 + 0x1p-52 || b != -1.0 || !(c + d == 0x1p-54) || e != 1.0 + 0x1p-29 + 0x1p-52 || f != 1.0) {
        printf("CERTIFICATE FAILED: rounding mode is not round-up\n"); exit(1);
    }
}
static void round_up(void) { set_csr((get_csr() & ~0xE040u) | 0x4000u); round_check(); }
#define ENTRY(f) static int (*volatile entry_)(int, char **) = f; \
    int main(int argc, char **argv) { int r_; round_up(); r_ = entry_(argc, argv); round_check(); return r_; }

static void die(const char *s) { printf("CERTIFICATE FAILED: %s\n", s); exit(1); }
static iv mk(double l, double h) { iv r; r.m = -l; r.h = h; if (!(l <= h)) die("bad interval"); return r; }
static iv pt(double x) { iv r; r.m = -x; r.h = x; return r; }
static iv add(iv a, iv b) { iv r; r.m = a.m + b.m; r.h = a.h + b.h; return r; }
static iv neg(iv a) { iv r; r.m = a.h; r.h = a.m; return r; }
static iv sub(iv a, iv b) { return add(a, neg(b)); }
static double mx(double a, double b) { return a > b ? a : b; }
static double mn(double a, double b) { return a < b ? a : b; }
static iv mul(iv a, iv b) {
    double al = -a.m, bl = -b.m; iv r;
    r.h = mx(mx(al * bl, al * b.h), mx(a.h * bl, a.h * b.h));
    r.m = mx(mx(a.m * bl, a.m * b.h), mx((-a.h) * bl, (-a.h) * b.h));
    if (!(r.h - r.h == 0.0) || !(r.m - r.m == 0.0)) die("overflow in mul");
    return r;
}
static iv inv(iv b) {
    iv r; double bl = -b.m;
    if (!(bl > 0.0 || b.h < 0.0)) die("division by an interval containing 0");
    r.h = 1.0 / bl; r.m = (-1.0) / b.h;
    return r;
}
static iv dvd(iv a, iv b) { return mul(a, inv(b)); }
static iv rat(double p, double q) { return dvd(pt(p), pt(q)); }
static iv scl(double c, iv a) { return mul(pt(c), a); }
static iv sqr(iv a) {
    iv r = mul(a, a);
    if (-r.m < 0.0) r.m = 0.0;
    return r;
}
static iv hull(iv a, iv b) { iv r; r.m = mx(a.m, b.m); r.h = mx(a.h, b.h); return r; }
static double mag(iv a) { return mx(mx(a.m, a.h), 0.0); }        /* sup |x| */
static double mid(iv a) { return 0.5 * (a.h - a.m); }           /* any float is fine */
static double wid(iv a) { return a.h + a.m; }
static int inside(iv a, iv b) { return a.m <= b.m && a.h <= b.h; }
UNUSED static iv sym(double x) { iv r; r.m = x; r.h = x; return r; }
UNUSED static iv isect(iv a, iv b) {
    iv r; r.m = mn(a.m, b.m); r.h = mn(a.h, b.h);
    if (!(-r.m <= r.h)) die("empty intersection");
    return r;
}
UNUSED static iv ipow(iv a, int n) { iv r = pt(1.0); while (n-- > 0) r = mul(r, a); return r; }

/* ---- one step Taylor model: f(t) = sum_{k<N} c[k] t^k + C(t) t^N on [0,h],
 *      with C(t) in c[N] for every t in [0,h].  Sums, products and integrals
 *      preserve this meaning. */
#define N 20
typedef struct { iv c[N + 1]; } tm;
static double H;                       /* current step length (exact dyadic) */
static iv HP[N + 1];                   /* HP[k] = [0, H^k] ; HP[0] = 1        */
static void set_step(double h) {
    int k; iv q = pt(1.0); H = h; HP[0] = q;
    for (k = 1; k <= N; k++) { q = mul(q, pt(h)); HP[k] = mk(0.0, q.h); }
}
static tm tcon(iv a) { tm r; int k; r.c[0] = a; for (k = 1; k <= N; k++) r.c[k] = pt(0.0); return r; }
static tm tadd(tm a, tm b) { int k; for (k = 0; k <= N; k++) a.c[k] = add(a.c[k], b.c[k]); return a; }
static tm tneg(tm a) { int k; for (k = 0; k <= N; k++) a.c[k] = neg(a.c[k]); return a; }
static tm tsub(tm a, tm b) { return tadd(a, tneg(b)); }
static tm tscl(iv s, tm a) { int k; for (k = 0; k <= N; k++) a.c[k] = mul(s, a.c[k]); return a; }
static tm tmul(tm a, tm b) {
    tm r = tcon(pt(0.0)); int i, j;
    for (i = 0; i <= N; i++) for (j = 0; j <= N; j++) {
        iv p;
        if ((a.c[i].m == 0.0 && a.c[i].h == 0.0) || (b.c[j].m == 0.0 && b.c[j].h == 0.0)) continue;
        p = mul(a.c[i], b.c[j]);
        if (i + j <= N) r.c[i + j] = add(r.c[i + j], p);
        else r.c[N] = add(r.c[N], mul(p, HP[i + j - N]));
    }
    return r;
}
/* k-th coefficient of a product, k < N, from coefficients of index <= k */
static iv cmulk(const tm *a, const tm *b, int k) {
    iv s = pt(0.0); int i; for (i = 0; i <= k; i++) s = add(s, mul(a->c[i], b->c[k - i])); return s;
}
/* integral from 0, or t^{-w} int_0^t s^w f(s) ds when w > 0 (first step only) */
static tm tintw(tm f, int w) {
    tm r; int k; r.c[0] = pt(0.0);
    for (k = 1; k <= N; k++) r.c[k] = dvd(f.c[k - 1], pt((double)(k + w)));
    r.c[N] = add(r.c[N], mul(dvd(f.c[N], pt((double)(N + 1 + w))), HP[1]));
    return r;
}
static iv teval(const tm *f, iv t) { iv s = f->c[N]; int k; for (k = N - 1; k >= 0; k--) s = add(mul(s, t), f->c[k]); return s; }
static iv tend(const tm *f) { return teval(f, pt(H)); }
static iv infl(iv a) { double e = 0.1 * wid(a) + 1e-3 * mag(a) + 1e-280; iv r; r.m = a.m + e; r.h = a.h + e; return r; }

/* ---- geometry of the step: r = r0 + t, w = 1/r (not used when r0 = 0) ---- */
static int DIM; static double R0; static tm TR, TW;
static void set_geom(double r0, double h) {
    int k; iv x, y; set_step(h); R0 = r0; TR = tcon(pt(r0)); TR.c[1] = pt(1.0);
    if (r0 > 0.0) {
        x = inv(pt(r0)); y = x;
        for (k = 0; k < N; k++) { TW.c[k] = y; y = neg(mul(y, x)); }
        /* remainder of 1/(r0+t): (-1)^N r0^{-N} / (r0+t) */
        TW.c[N] = mul(y, mul(pt(r0), hull(x, inv(add(pt(r0), pt(h))))));
    }
}

/* ---- the nonlinear flow u = Q^{4/d}, p = Q'/Q :
 *      u' = (4/d) p u ,  p' = 1 - u - p^2 - (d-1) p / r  ---- */
static void flow_up(iv u0, iv p0, tm *U, tm *P) {
    int k, it; iv q = rat(4.0, DIM); tm u = tcon(u0), p = tcon(p0), ru, rp; iv gu, gp;
    int w = (R0 == 0.0) ? DIM - 1 : 0;
    for (k = 0; k < N; k++) {
        iv s = neg(add(u.c[k], cmulk(&p, &p, k)));
        if (k == 0) s = add(s, pt(1.0));
        if (!w) s = sub(s, scl(DIM - 1.0, cmulk(&p, &TW, k)));
        u.c[k + 1] = dvd(mul(q, cmulk(&p, &u, k)), pt(k + 1.0));
        p.c[k + 1] = dvd(s, pt((double)(k + 1 + w)));
    }
    gu = u.c[N]; gp = p.c[N];
    for (it = 0; it < 40; it++) {
        u.c[N] = infl(gu); p.c[N] = infl(gp);
        ru = tintw(tscl(q, tmul(p, u)), 0);
        rp = tneg(tadd(u, tmul(p, p))); rp.c[0] = add(rp.c[0], pt(1.0));
        if (!w) rp = tsub(rp, tscl(pt(DIM - 1.0), tmul(p, TW)));
        rp = tintw(rp, w);
        if (inside(ru.c[N], u.c[N]) && inside(rp.c[N], p.c[N])) {
            u.c[N] = ru.c[N]; p.c[N] = rp.c[N]; *U = u; *P = p; return;
        }
        gu = hull(ru.c[N], gu); gp = hull(rp.c[N], gp);
    }
    die("nonlinear step: no inclusion");
}

/* ---- linear 2x2 system x' = a11 x + a12 y + f , y' = a21 x + a22 y + g
 *      with y singular weight w at r = 0 (first step only)  ---- */
static void flow_lin(const tm *a11, const tm *a12, const tm *a21, const tm *a22,
                     const tm *f, const tm *g, int w, iv x0, iv y0, tm *X, tm *Y) {
    int k, it; tm x = tcon(x0), y = tcon(y0), rx, ry; iv gx, gy;
    for (k = 0; k < N; k++) {
        iv s = add(cmulk(a11, &x, k), cmulk(a12, &y, k)), t = add(cmulk(a21, &x, k), cmulk(a22, &y, k));
        if (f) s = add(s, f->c[k]);
        if (g) t = add(t, g->c[k]);
        x.c[k + 1] = dvd(s, pt(k + 1.0)); y.c[k + 1] = dvd(t, pt((double)(k + 1 + w)));
    }
    gx = x.c[N]; gy = y.c[N];
    for (it = 0; it < 40; it++) {
        x.c[N] = infl(gx); y.c[N] = infl(gy);
        rx = tadd(tmul(*a11, x), tmul(*a12, y)); ry = tadd(tmul(*a21, x), tmul(*a22, y));
        if (f) rx = tadd(rx, *f);
        if (g) ry = tadd(ry, *g);
        rx = tintw(rx, 0); ry = tintw(ry, w);
        if (inside(rx.c[N], x.c[N]) && inside(ry.c[N], y.c[N])) {
            x.c[N] = rx.c[N]; y.c[N] = ry.c[N]; *X = x; *Y = y; return;
        }
        gx = hull(rx.c[N], gx); gy = hull(ry.c[N], gy);
    }
    die("linear step: no inclusion");
}
/* scalar x' = a x, x(0) = 1 */
static tm flow_exp(tm a) {
    int k, it; tm x = tcon(pt(1.0)), rx; iv g;
    for (k = 0; k < N; k++) x.c[k + 1] = dvd(cmulk(&a, &x, k), pt(k + 1.0));
    g = x.c[N];
    for (it = 0; it < 40; it++) {
        x.c[N] = infl(g); rx = tintw(tmul(a, x), 0);
        if (inside(rx.c[N], x.c[N])) { x.c[N] = rx.c[N]; return x; }
        g = hull(g, rx.c[N]);
    }
    die("scalar step: no inclusion"); return x;
}

/* ---- Lohner set in the plane: m + A s, A = [c, perp c] ---- */
typedef struct { double m[2]; double c[2]; iv s[2]; } lset;
static iv lget(const lset *L, int i) {
    iv a = i ? pt(L->c[1]) : pt(L->c[0]), b = i ? pt(L->c[0]) : pt(-L->c[1]);
    return add(pt(L->m[i]), add(mul(a, L->s[0]), mul(b, L->s[1])));
}
static void lbox(lset *L, iv x, iv y) {
    L->m[0] = mid(x); L->m[1] = mid(y); L->c[0] = 1.0; L->c[1] = 0.0;
    L->s[0] = sub(x, pt(L->m[0])); L->s[1] = sub(y, pt(L->m[1]));
}
/* new set contains J (x - m) + z for x in the old set, z the image of m */
static void lstep(lset *L, iv J[2][2], const iv z[2]) {
    iv B[2][2], e[2], C[2][2], n; double c0[2], c1[2], w0, w1; int i, j; lset R;
    for (i = 0; i < 2; i++) {
        B[i][0] = add(mul(J[i][0], pt(L->c[0])), mul(J[i][1], pt(L->c[1])));
        B[i][1] = add(mul(J[i][0], pt(-L->c[1])), mul(J[i][1], pt(L->c[0])));
        R.m[i] = mid(z[i]); e[i] = sub(z[i], pt(R.m[i]));
        c0[i] = mid(B[i][0]); c1[i] = mid(B[i][1]);
    }
    w0 = (mx(c0[0], -c0[0]) + mx(c0[1], -c0[1])) * wid(L->s[0]);
    w1 = (mx(c1[0], -c1[0]) + mx(c1[1], -c1[1])) * wid(L->s[1]);
    if (w1 > w0) { c0[0] = c1[0]; c0[1] = c1[1]; }
    w0 = mx(c0[0], -c0[0]) + mx(c0[1], -c0[1]);
    if (!(w0 > 0.0)) { c0[0] = 1.0; c0[1] = 0.0; w0 = 1.0; }
    R.c[0] = c0[0] / w0; R.c[1] = c0[1] / w0;
    n = inv(add(sqr(pt(R.c[0])), sqr(pt(R.c[1]))));
    for (j = 0; j < 2; j++) {
        C[0][j] = add(mul(pt(R.c[0]), B[0][j]), mul(pt(R.c[1]), B[1][j]));
        C[1][j] = add(mul(pt(-R.c[1]), B[0][j]), mul(pt(R.c[0]), B[1][j]));
    }
    R.s[0] = mul(n, add(add(mul(C[0][0], L->s[0]), mul(C[0][1], L->s[1])), add(mul(pt(R.c[0]), e[0]), mul(pt(R.c[1]), e[1]))));
    R.s[1] = mul(n, add(add(mul(C[1][0], L->s[0]), mul(C[1][1], L->s[1])), add(mul(pt(-R.c[1]), e[0]), mul(pt(R.c[0]), e[1]))));
    *L = R;
}

/* ---- step sizes: exact dyadic grid ---- */
static double GRID = 1.0;                  /* caller may refine the grid by a power of 2 */
static double next_h(double r) {
    double f = GRID * (DIM <= 24 ? 1.0 : DIM <= 48 ? 0.5 : 0.25), h = f / 16.0;      /* finer grid in high dimension */
    if (r == 0.0) return DIM <= 24 ? 0.125 : DIM <= 48 ? 1.0 / 32.0 : 1.0 / 64.0;
    while (h > f * (r / 8.0)) h *= 0.5;
    return h;
}

/* ---- the (u,p) trajectory for u(0) in a whole interval ---- */
typedef struct { double r; lset L; iv a; } traj;
static void traj_init(traj *T, iv a) { T->r = 0.0; T->a = a; lbox(&T->L, a, pt(0.0)); }
/* advance one step; U,P are Taylor models valid for every initial value */
static void traj_step(traj *T, tm *U, tm *P) {
    double h = next_h(T->r); tm um, pm, a11, a12, a21, a22, X, Y; iv J[2][2], z[2], q = rat(4.0, DIM);
    int w; set_geom(T->r, h); w = (T->r == 0.0) ? DIM - 1 : 0;
    flow_up(lget(&T->L, 0), lget(&T->L, 1), U, P);
    flow_up(pt(T->L.m[0]), pt(T->L.m[1]), &um, &pm);
    a11 = tscl(q, *P); a12 = tscl(q, *U); a21 = tcon(pt(-1.0)); a22 = tscl(pt(-2.0), *P);
    if (!w) a22 = tsub(a22, tscl(pt(DIM - 1.0), TW));
    flow_lin(&a11, &a12, &a21, &a22, 0, 0, w, pt(1.0), pt(0.0), &X, &Y);
    J[0][0] = tend(&X); J[1][0] = tend(&Y);
    if (!w) { flow_lin(&a11, &a12, &a21, &a22, 0, 0, 0, pt(0.0), pt(1.0), &X, &Y); J[0][1] = tend(&X); J[1][1] = tend(&Y); }
    else { J[0][1] = pt(0.0); J[1][1] = pt(0.0); }     /* p(0) = 0 exactly: no p direction */
    z[0] = tend(&um); z[1] = tend(&pm);
    lstep(&T->L, J, z); T->r += h;
}
/* exact dichotomy tests.
 * -1 : p^2 < 1 - d/(d+2) u, energy negative, Q never tends to 0 (u(0) too small)
 * +1 : p < 0 and p^2 > 1 + (d-1)|p|/r, |p| blows up, Q changes sign (u(0) too large) */
static int classify(iv u, iv p, double r) {
    iv e = sub(sub(sqr(p), pt(1.0)), neg(mul(rat(DIM, DIM + 2.0), u))), b;
    if (hi(e) < 0.0) return -1;
    b = add(sub(sqr(p), pt(1.0)), mul(scl(DIM - 1.0, p), inv(pt(r))));
    if (hi(p) < 0.0 && lo(b) > 0.0) return 1;
    return 0;
}
static int shoot(double a) {
    traj T; tm U, P; int c;
    traj_init(&T, pt(a));
    while (T.r < 40.0 + 2.0 * DIM) {
        traj_step(&T, &U, &P);
        c = classify(lget(&T.L, 0), lget(&T.L, 1), T.r); if (c) return c;
        if (wid(lget(&T.L, 1)) > 0.05) return 0;
    }
    return 0;
}
/* certified bracket for u(0) of a ground state */
__attribute__((unused)) static iv ground(int verbose) {
    double l = 1.0, g = 4.0 * DIM + 4.0, m, d; int i, c, side;
    /* u(0)=1 : p=0 and energy negative already at r=0 (1 < (d+2)/d) */
    if (shoot(g) != 1) die("upper starting value not certified");
    for (i = 0; i < 70; i++) {
        m = 0.5 * (l + g); if (!(m > l && m < g)) break;
        c = shoot(m); if (c < 0) l = m; else if (c > 0) g = m; else break;
    }
    /* sharpen each side separately once the midpoint is undecided */
    for (side = 0; side < 2; side++) for (d = 0.25 * (g - l), i = 0; i < 12; i++, d *= 0.5) {
        m = side ? g - d : l + d; if (!(m > l && m < g)) break;
        c = shoot(m); if (c < 0) l = m; else if (c > 0) g = m;
    }
    if (verbose) printf("d=%d ground state: u(0)=Q(0)^(4/d) in [%a, %a] ~ %.15g, width %.2e\n", DIM, l, g, l, g - l);
    return mk(l, g);
}
/* a priori facts for the exact ground state, all r >= R (u decreasing):
 *  (a) |p| <= 1 + (d-1)/r                       (otherwise |p| blows up)
 *  (b) |p| >= kap + (d-1)/(2r), kap^2 <= 1 - u(R) + min(0,(d-1)(d-3)/(4R^2)):
 *      v = r^{(d-1)/2} Q is positive, tends to 0 and v'' >= kap^2 v, so v'^2 >= kap^2 v^2.
 *  Hence Q(r)^s <= Q(R)^s (r/R)^{-s(d-1)/2} e^{-s kap (r-R)}.  (x <= sqrt x on [0,1].) */
UNUSED static double kappa(iv u, double R) {
    iv k = sub(pt(1.0), u);
    if (DIM == 2) k = sub(k, inv(scl(4.0, sqr(pt(R)))));
    if (!(lo(k) > 0.0 && lo(k) < 1.0)) die("kappa out of range");
    return lo(k);
}
/* upper bound of int_R^inf (sum_k a_k r^k) (r/R)^{-m} e^{-lam (r-R)} dr, a_k >= 0, m >= 0:
 * J_n = int (r/R)^n e^{-lam(r-R)} = 1/lam + n/(lam R) J_{n-1};  negative powers replaced by 1 */
UNUSED static double tail_int(const double *a, int deg, int m, double R, double lam) {
    double s = 0.0, I, Rk = 1.0; int k, n;
    if (!(lam > 0.0)) die("tail rate not positive");
    for (k = 0; k <= deg; k++) {
        I = 1.0 / lam; for (n = 1; n <= k - m; n++) I = 1.0 / lam + (((double)n / lam) / R) * I;
        s += (a[k] * Rk) * I; Rk *= R;
    }
    return s;
}
/* ---- two sided enclosure of the ground state on a long tail grid [R, R + n h] ----
 * v = r^{(d-1)/2} Q, w = -v'/v = -p - half/r, w' = w^2 - g, g = 1 + c3/r^2 - u, c3 = (d-1)(d-3)/4.
 * A priori: kappa <= w (see kappa) and w^2 <= max(1, 1 + c3/r^2) (else w blows up), so all start boxes hold.
 * Refinement, for any number m: w(r) = w(r+h) e^{-2mh} + int_0^h e^{-2mt} [m^2 - (w-m)^2 + g](r+t) dt,
 * which contracts backwards in r. u follows forwards from u' = (4/d) p u.
 * tlw, tlu: values at the nodes; tlc, tls: w and w' on the whole cell, so w(r+t) is in tlw + t tls. Each step is an intersection of valid boxes. */
#define TMAX 8192
static iv tlw[TMAX + 1], tlc[TMAX + 1], tlu[TMAX + 1], tls[TMAX + 1];
static int tln = 0, tlj = 0, tlf = 0; static double tlh = 0.0;
UNUSED static tm tail_p(int j) {              /* p on cell j, set_geom already called */
    tm w = tcon(tlf ? tlw[j] : tlc[j]); if (tlf) w.c[1] = tls[j];
    return tneg(tadd(w, tscl(pt(0.5 * (DIM - 1.0)), TW)));
}
UNUSED static void tail_build(const traj *T, double h, int n) {
    double R = T->r, c3 = 0.25 * (DIM - 1.0) * (DIM - 3.0), r, kp; int j, it;
    iv u0 = lget(&T->L, 0), p0 = lget(&T->L, 1), up;
    if (n > TMAX) die("tail grid too long");
    if (!(lo(u0) > 0.0)) die("u(R) not positive");
    kp = kappa(u0, R); tlf = 0;
    for (j = 0; j <= n; j++) {
        r = R + j * h;
        up = pt(1.0); if (c3 > 0.0) up = add(up, dvd(pt(0.5 * c3), sqr(pt(r))));
        tlw[j] = tlc[j] = mk(kp, hi(up)); tlu[j] = mk(0.0, hi(u0));
    }
    tlu[0] = u0;
    tlw[0] = isect(tlw[0], sub(neg(p0), dvd(pt(0.5 * (DIM - 1.0)), pt(R))));
    for (it = 0; it < 10; it++) {
        if (it) tlf = 1;
        for (j = n - 1; j >= 0; j--) {
            tm E, G, U, W2, g; iv m, s, c;
            set_geom(R + j * h, h);
            m = pt(mid(tlc[j]));
            U = tscl(tlu[j], flow_exp(tscl(rat(4.0, DIM), tail_p(j))));
            W2 = tmul(TW, TW);
            g = tsub(tadd(tcon(pt(1.0)), tscl(pt(c3), W2)), U);
            G = tadd(tcon(sub(sqr(m), sqr(sub(tlc[j], m)))), g);
            E = flow_exp(tcon(scl(-2.0, m)));
            G = tintw(tmul(E, G), 0);
            tlw[j] = isect(tlw[j], add(mul(tlw[j + 1], tend(&E)), tend(&G)));
            s = mk(0.0, h);
            tls[j] = sub(sqr(tlc[j]), teval(&g, s));
            c = add(tlw[j], mul(s, tls[j]));
            tlc[j] = isect(tlc[j], c);
        }
        for (j = 0; j < n; j++) {
            tm X; set_geom(R + j * h, h);
            X = flow_exp(tscl(rat(4.0, DIM), tail_p(j)));
            tlu[j + 1] = isect(tlu[j + 1], mul(tlu[j], tend(&X)));
        }
        tlw[n] = isect(tlw[n], mk(kappa(tlu[n], R + n * h), 2.0));
    }
    tln = n; tlj = 0; tlh = h;
}
/* one cell: shooting enclosure while tln = 0, the tail grid afterwards */
UNUSED static void cell_step(traj *T, tm *U, tm *P) {
    int j; double r;
    if (!tln) { traj_step(T, U, P); return; }
    j = tlj++; if (j >= tln) die("tail grid exhausted");
    set_geom(T->r, tlh); *P = tail_p(j);
    *U = tscl(tlu[j], flow_exp(tscl(rat(4.0, DIM), *P)));
    r = T->r += tlh;
    lbox(&T->L, tlu[j + 1], sub(neg(tlw[j + 1]), dvd(pt(0.5 * (DIM - 1.0)), pt(r))));
}
#endif

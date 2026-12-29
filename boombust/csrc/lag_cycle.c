/* Invasion of a resident's periodic monoculture by a rare species under serial dilution with lags, for any D > 1 (booms need not run to completion).
   The interval T is given. A species waits for its lag after every transfer; the lag used is L, or L * st / sat (at most L if cap), where st is the time from the
   moment at which the species last fell below the fraction frac of its maximal growth rate to the end of the previous cycle (rule of community.c).
   L[0], L[1]: lags after starvation for nutrient 0 and 1; the nutrient that limits a species at the end of the cycle decides.
   ex: the monoculture exists; M: growth of the invader per cycle minus ln D. Grid s[0..m-1]: share of the added nutrient consumed, rising from 0 to 1. */
#include <math.h>
#include <stdlib.h>
#define MAXG 1200
static double lagof(double L, double st, double sat, int cap) { if (sat <= 0) return L; double f = st / sat; if (cap && f > 1) f = 1; return L * f; }
typedef struct { double Tb, tc, c0, n0, ce, ne; int below; } Boom;
/* boom of the resident from Be/D to Be = Bmax (1 - phi): times t[] and concentrations; tc: moment at which it falls below frac of its maximal rate (Tb if it does not) */
static Boom boom(double g, double kc, double kn, double Yc, double Yn, double C, double N, double D, double phi, double Bmax, const double *s, int m, double frac, double *t, double *c, double *n) {
    double q = 1 - 1 / D, Be = Bmax * (1 - phi), f[MAXG], r[MAXG]; Boom b;
    for (int i = 0; i < m; i++) { double B = Be * (1 / D + q * s[i]); double x = C - B / Yc, y = N - B / Yn; x = x > 0 ? x : 0; y = y > 0 ? y : 0; c[i] = x; n[i] = y; double u = x / (kc + x), v = y / (kn + y); r[i] = u < v ? u : v; f[i] = 1 / (g * r[i] * B + 1e-300); }
    t[0] = 0; for (int i = 1; i < m; i++) t[i] = t[i - 1] + 0.5 * (f[i] + f[i - 1]) * Be * q * (s[i] - s[i - 1]);
    b.Tb = t[m - 1]; b.tc = b.Tb; b.below = 0; b.c0 = c[0]; b.n0 = n[0]; b.ce = c[m - 1]; b.ne = n[m - 1];
    for (int i = 0; i < m; i++) if (r[i] < frac) { b.below = 1; b.tc = i ? 0.5 * (t[i] + t[i - 1]) : 0; break; }
    return b;
}
void invade_lag(int np, const double *gr, const double *kcr, const double *knr, const double *Ycr, const double *Ynr, const double *gi, const double *kci, const double *kni, const double *C, const double *N,
                const double *Lr, const double *Li, double D, double T, double sat, int cap, double frac, const double *s, int m, int *ex, double *M) {
    double lnD = log(D);
    #pragma omp parallel for schedule(dynamic, 256)
    for (int a = 0; a < np; a++) {
        double t[MAXG], c[MAXG], n[MAXG], Bc = Ycr[a] * C[a], Bn = Ynr[a] * N[a], Bmax = Bc < Bn ? Bc : Bn, la; int lim = Bc <= Bn ? 0 : 1; ex[a] = 0; M[a] = 0;
        #define BOOM(ph) boom(gr[a], kcr[a], knr[a], Ycr[a], Ynr[a], C[a], N[a], D, ph, Bmax, s, m, frac, t, c, n)
        Boom b = BOOM(1 - 1e-9); la = sat <= 0 ? Lr[2 * a + lim] : 0; if (b.Tb + la >= T) continue;
        b = BOOM(1e-13); double L = Lr[2 * a + lim]; int complete;
        if (sat <= 0) la = L; else { la = L * (T - b.tc) / (sat + L); if (cap && la > L) la = L; if (la < 0) la = 0; }
        complete = b.Tb + la <= T;
        if (!complete) {
            double lo = -13, hi = log10(1 - 1e-9);
            for (int it = 0; it < 42; it++) { double mid = 0.5 * (lo + hi); b = BOOM(pow(10, mid)); int e = b.ce / (kcr[a] + b.ce) <= b.ne / (knr[a] + b.ne) ? 0 : 1; la = lagof(Lr[2 * a + e], b.below ? (b.tc > 0 ? b.Tb - b.tc : T) : 0, sat, cap); if (b.Tb + la > T) lo = mid; else hi = mid; }
        }
        ex[a] = 1;
        /* invader: moment at which it falls below frac of its maximal rate, limiting nutrient at the end, lag, growth from its lag to T */
        double r[MAXG], tc = T; int e = complete ? lim : (b.ce / (kci[a] + b.ce) <= b.ne / (kni[a] + b.ne) ? 0 : 1);
        for (int i = 0; i < m; i++) { double u = c[i] / (kci[a] + c[i]), v = n[i] / (kni[a] + n[i]); r[i] = u < v ? u : v; }
        if (r[m - 1] < frac) { int i = 0; while (r[i] >= frac) i++; tc = i ? la + 0.5 * (t[i] + t[i - 1]) : 0; }
        double lb = lagof(Li[2 * a + e], T - tc, sat, cap), G = 0; if (lb >= T) { M[a] = -lnD; continue; }
        if (lb < la) G += (la - lb) * r[0];
        for (int i = 1; i < m; i++) { double t0 = la + t[i - 1], t1 = la + t[i]; if (t1 <= lb) continue; double w = t0 >= lb ? 1 : (t1 - lb) / (t1 - t0); G += w * 0.5 * (r[i] + r[i - 1]) * (t1 - t0); }
        M[a] = gi[a] * G - lnD;
    }
}

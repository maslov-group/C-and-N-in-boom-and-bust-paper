/* Communities of microbes that compete for two essential elements (carbon, nitrogen), each supplied by K substitutable sources.
   Growth: mu_a = g_a * s/(1+s), s = min over elements of sum_j R_ej / k_eaj  (law of the minimum with Monod kinetics; Eqs. 1 and 2 of the paper).
   Two environments:
     chemostat_settle   continuous supply, dilution rate 1
     dilution_settle    serial dilution: every T = ln D the culture is diluted D-fold with fresh medium; optional lags after starvation
   Time unit: 1/delta, the inverse of the average dilution rate.
   Integrator: Rosenbrock 2(3) with the analytic Jacobian (Shampine and Reichelt 1997, the method of ode23s).

   Arrays from the caller (E elements, K sources of each, n species):
     g[n], Y[E*n] yields, k[E*n*K] half-saturation constants (1e14: source not used), S[E*K] concentrations in the fresh medium,
     y[n + E*K] state: biomass densities, then nutrient concentrations (input: inoculum; output: end state). */
#include <math.h>
#include <string.h>
#define NM 40                          /* largest n + E*K */
#define RARE 1e-4                      /* species below this share of the biomass do not change the nutrients */
#define NSEG 100                       /* a growth cycle is integrated in at most this many pieces while species are still growing */

typedef struct { int E, K, n; double g[NM], Y[8][NM], k[8][NM][8], S[8][8], dilution, trickle; } Pool;

static double ATOL = 1e-7;             /* absolute tolerance for nutrient concentrations */
void set_atol(double v) { ATOL = v; }

/* right-hand side f and, if J is not 0, the Jacobian J (row-major) */
static void rhs(const Pool *p, const double *y, double *f, double *J) {
    int E = p->E, K = p->K, n = p->n, N = n + E * K;
    for (int i = 0; i < N; i++) f[i] = 0;
    if (J) memset(J, 0, sizeof(double) * N * N);
    for (int e = 0; e < E; e++) for (int j = 0; j < K; j++) {
        int r = n + e * K + j;
        f[r] = p->dilution * (p->S[e][j] - y[r]);
        if (J) J[r * N + r] -= p->dilution;
    }
    for (int a = 0; a < n; a++) {
        double s[8]; int m = 0;                                          /* m: the limiting element */
        for (int e = 0; e < E; e++) {
            s[e] = 0;
            for (int j = 0; j < K; j++) { double R = y[n + e * K + j]; if (R > 0) s[e] += R / p->k[e][a][j]; }
            if (s[e] < s[m]) m = e;
        }
        double sm = s[m], mu = p->g[a] * sm / (1 + sm), dm = p->g[a] / ((1 + sm) * (1 + sm));
        f[a] += (mu - p->dilution) * y[a] + p->trickle;
        if (J) {
            J[a * N + a] += mu - p->dilution;
            for (int j = 0; j < K; j++) J[a * N + n + m * K + j] += y[a] * dm / p->k[m][a][j];
        }
        for (int e = 0; e < E; e++) if (s[e] > 0) for (int j = 0; j < K; j++) {
            int r = n + e * K + j;
            double R = y[r] > 0 ? y[r] : 0, w = R / p->k[e][a][j] / s[e], q = mu / p->Y[e][a] * w;   /* w: share of source j in the uptake of element e */
            f[r] -= q * y[a];
            if (J) {
                J[r * N + a] -= q;
                for (int l = 0; l < K; l++) {
                    if (K > 1) { double dw = ((l == j ? 1.0 : 0.0) - w) / (p->k[e][a][l] * s[e]); J[r * N + n + e * K + l] -= y[a] / p->Y[e][a] * mu * dw; }
                    J[r * N + n + m * K + l] -= y[a] / p->Y[e][a] * w * dm / p->k[m][a][l];
                }
            }
        }
    }
}

static int lu_factor(double *A, int N, int *pv) {
    for (int c = 0; c < N; c++) {
        int b = c;
        for (int i = c + 1; i < N; i++) if (fabs(A[i * N + c]) > fabs(A[b * N + c])) b = i;
        pv[c] = b; if (A[b * N + c] == 0) return 1;
        if (b != c) for (int j = 0; j < N; j++) { double t = A[c * N + j]; A[c * N + j] = A[b * N + j]; A[b * N + j] = t; }
        for (int i = c + 1; i < N; i++) { double l = A[i * N + c] /= A[c * N + c]; if (l != 0) for (int j = c + 1; j < N; j++) A[i * N + j] -= l * A[c * N + j]; }
    }
    return 0;
}
static void lu_solve(const double *A, int N, const int *pv, double *b) {
    for (int c = 0; c < N; c++) { double t = b[c]; b[c] = b[pv[c]]; b[pv[c]] = t; }
    for (int i = 1; i < N; i++) { double t = b[i]; for (int j = 0; j < i; j++) t -= A[i * N + j] * b[j]; b[i] = t; }
    for (int i = N - 1; i >= 0; i--) { double t = b[i]; for (int j = i + 1; j < N; j++) t -= A[i * N + j] * b[j]; b[i] = t / A[i * N + i]; }
}

/* s of species a at the nutrient concentrations R[E*K]; *limiting: the element in shorter supply (may be 0) */
static double supply(const Pool *p, int a, const double *R, int *limiting) {
    int mm = 0; double sm = 1e300;
    for (int e = 0; e < p->E; e++) {
        double s = 0;
        for (int j = 0; j < p->K; j++) if (R[e * p->K + j] > 0) s += R[e * p->K + j] / p->k[e][a][j];
        if (s < sm) { sm = s; mm = e; }
    }
    if (limiting) *limiting = mm;
    return sm;
}
static double growth_rate(const Pool *p, int a, const double *R) { double s = supply(p, a, R, 0); return p->g[a] * s / (1 + s); }

/* Integrates y over a time T. p: the abundant species. The nr rare species rare[0..] of the full pool q do not change the nutrients; the
   logarithm of the factor by which each of them grows is added to G. stop: return as soon as one element is used up. Returns < 0 on failure. */
static int integrate(const Pool *p, double *y, double T, double *h, double rtol, const Pool *q, const int *rare, int nr, double *G, int stop) {
    int n = p->n, N = n + p->E * p->K, pv[NM]; long steps = 0; double t = 0;
    double J[NM * NM], W[NM * NM], f0[NM], f1[NM], f2[NM], k1[NM], k2[NM], k3[NM], z[NM], zm[NM], m0[NM];
    const double d = 1 / (2 + sqrt(2.0)), e32 = 6 + sqrt(2.0);
    rhs(p, y, f0, J);
    for (int r = 0; r < nr; r++) m0[r] = growth_rate(q, rare[r], y + n);
    while (t < T * (1 - 1e-12)) {
        if (steps++ > 4000000 || *h < 1e-14) return -1;
        double hh = *h; if (hh > T - t) hh = T - t;
        for (int i = 0; i < N * N; i++) W[i] = -hh * d * J[i];
        for (int i = 0; i < N; i++) W[i * N + i] += 1;
        if (lu_factor(W, N, pv)) return -2;
        memcpy(k1, f0, sizeof(double) * N); lu_solve(W, N, pv, k1);
        for (int i = 0; i < N; i++) zm[i] = y[i] + 0.5 * hh * k1[i];
        rhs(p, zm, f1, 0); for (int i = 0; i < N; i++) k2[i] = f1[i] - k1[i];
        lu_solve(W, N, pv, k2); for (int i = 0; i < N; i++) { k2[i] += k1[i]; z[i] = y[i] + hh * k2[i]; }
        rhs(p, z, f2, 0); for (int i = 0; i < N; i++) k3[i] = f2[i] - e32 * (k2[i] - f1[i]) - 2 * (k1[i] - f0[i]);
        lu_solve(W, N, pv, k3);
        double err = 0;
        for (int i = 0; i < N; i++) {
            double big = fabs(y[i]) > fabs(z[i]) ? fabs(y[i]) : fabs(z[i]), sc = rtol * big + (i < n ? 1e-13 : ATOL), e = hh / 6 * fabs(k1[i] - 2 * k2[i] + k3[i]) / sc;
            if (e > err) err = e;
        }
        if (!(err < 1e30)) { *h = hh * 0.1; continue; }
        if (err <= 1) {
            t += hh; for (int i = 0; i < N; i++) y[i] = z[i] < 0 ? 0 : z[i];
            rhs(p, y, f0, J);
            for (int r = 0; r < nr; r++) {                                /* Simpson's rule along the step */
                double m1 = growth_rate(q, rare[r], zm + n), m2 = growth_rate(q, rare[r], y + n);
                G[r] += hh / 6 * (m0[r] + 4 * m1 + m2); m0[r] = m2;
            }
            if (stop) {
                double B = 0; for (int a = 0; a < n; a++) B += y[a];
                for (int e = 0; e < p->E; e++) { double s = 0; for (int j = 0; j < p->K; j++) s += y[n + e * p->K + j]; if (s < 1e-5 * B) return 0; }
            }
        }
        double fac = 0.8 * pow(err + 1e-10, -1.0 / 3); if (fac > 4) fac = 4; if (fac < 0.15) fac = 0.15;
        if (err > 1 || hh >= *h * 0.999 || fac < 1) *h = hh * fac;
        if (*h > 5) *h = 5;
    }
    return 0;
}

/* One transfer and the growth cycle that follows it. lag[e*n + a]: full lag of species a after starvation for element e; the lag used is
   lag * min(1, starved[a]/tsat), or the full lag if tsat <= 0. limiting[a], starved[a]: element that limited species a at the end of the
   previous cycle and the time for which it was starved (s < sth); both are updated. Returns 1 on failure. */
static int growth_cycle(const Pool *p, double D, double T, double rtol, double *y, const double *lag, int *limiting, double *starved, double tsat, double sth) {
    int n = p->n, M = p->E * p->K, bad = 0, first = 1, resplit = 0, id[NM], rare[NM], na = 0, nr = 0, below[NM];
    double B = 0, L[NM], t, h, seg, x[NM], G[NM], s_prev[NM], t_below[NM];
    for (int a = 0; a < n; a++) { y[a] /= D; B += y[a]; double f = tsat > 0 ? starved[a] / tsat : 1; if (f > 1) f = 1; L[a] = lag[limiting[a] * n + a] * f; }
    for (int e = 0; e < p->E; e++) for (int j = 0; j < p->K; j++) { int r = n + e * p->K + j; y[r] = y[r] / D + p->S[e][j] * (1 - 1 / D); }
    Pool u, q = *p; u.E = p->E; u.K = p->K; u.dilution = 0; u.trickle = 0; memcpy(u.S, p->S, sizeof u.S);
split:                                                                    /* abundant species go to u, rare ones only follow the nutrients */
    na = 0; nr = 0;
    for (int a = 0; a < n; a++)
        if (y[a] > RARE * B) { for (int e = 0; e < p->E; e++) { u.Y[e][na] = p->Y[e][a]; for (int j = 0; j < p->K; j++) u.k[e][na][j] = p->k[e][a][j]; } x[na] = y[a]; id[na++] = a; }
        else { G[nr] = 0; rare[nr++] = a; }
    u.n = na; memcpy(x + na, y + n, sizeof(double) * M);
    if (resplit) goto resume;
    for (int a = 0; a < n; a++) { s_prev[a] = supply(p, a, x + na, 0); below[a] = s_prev[a] < sth; t_below[a] = 0; }
    t = 0; h = 1e-3; seg = T / NSEG;
    while (t < T * (1 - 1e-12)) {
        double next = T; int all = 1, jump = first; first = 0;
        for (int a = 0; a < n; a++) {                                     /* the end of a lag starts a new piece */
            if (L[a] > t + 1e-12 && L[a] < next) next = L[a];
            if (!below[a]) all = 0;
            if (L[a] > t - 1e-12 && L[a] <= t + 1e-12 && L[a] > 0) jump = 1;
        }
        if (!all && t + seg < next) next = t + seg;
        for (int i = 0; i < na; i++) u.g[i] = L[id[i]] <= t + 1e-12 ? p->g[id[i]] : 0;
        for (int a = 0; a < n; a++) q.g[a] = L[a] <= t + 1e-12 ? p->g[a] : 0;
        if (jump) h = 1e-3;
        if (integrate(&u, x, next - t, &h, rtol, &q, rare, nr, G, 1) < 0) { bad = 1; break; }
        double t0 = t; t = next;
        for (int a = 0; a < n; a++) if (!below[a]) {                      /* time at which species a starts to starve, interpolated in ln s */
            double s1 = supply(p, a, x + na, 0);
            if (s1 < sth) { double f = s1 > 0 ? log(s_prev[a] / sth) / log(s_prev[a] / s1) : 0; if (!(f >= 0)) f = 0; if (f > 1) f = 1; t_below[a] = t0 + f * (t - t0); below[a] = 1; }
            s_prev[a] = s1;
        }
        double Bt = 0; for (int i = 0; i < na; i++) Bt += x[i];
        int out = 0; for (int e = 0; e < p->E; e++) { double s = 0; for (int j = 0; j < p->K; j++) s += x[na + e * p->K + j]; if (s < 1e-5 * Bt) out = 1; }
        if (out) { for (int a = 0; a < n; a++) if (!below[a]) { below[a] = 1; t_below[a] = t; } break; }
        int up = 0; for (int i = 0; i < nr; i++) if (y[rare[i]] * exp(G[i]) > RARE * Bt) up = 1;
        if (up && t < T * (1 - 1e-12)) {                                  /* a rare species has grown up and must start to consume: split again */
            for (int i = 0; i < na; i++) y[id[i]] = x[i];
            for (int i = 0; i < nr; i++) y[rare[i]] *= exp(G[i]);
            memcpy(y + n, x + na, sizeof(double) * M);
            B = 0; for (int a = 0; a < n; a++) B += y[a];
            resplit = 1; first = 1; goto split;
resume:     resplit = 0;
        }
    }
    for (int i = 0; i < na; i++) y[id[i]] = x[i];
    for (int i = 0; i < nr; i++) y[rare[i]] *= exp(G[i]);
    memcpy(y + n, x + na, sizeof(double) * M);
    for (int a = 0; a < n; a++) { starved[a] = below[a] ? T - t_below[a] : 0; supply(p, a, y + n, &limiting[a]); }
    return bad;
}

static void fill(Pool *p, int E, int K, int n, const double *g, const double *Y, const double *k, const double *S) {
    memset(p, 0, sizeof *p); p->E = E; p->K = K; p->n = n;
    for (int a = 0; a < n; a++) { p->g[a] = g[a]; for (int e = 0; e < E; e++) { p->Y[e][a] = Y[e * n + a]; for (int j = 0; j < K; j++) p->k[e][a][j] = k[(e * n + a) * K + j]; } }
    for (int e = 0; e < E; e++) for (int j = 0; j < K; j++) p->S[e][j] = S[e * K + j];
}

/* Settled: over a window of W time units no species above 0.1% of the biomass changes by more than tol in ln, and no rarer species grows by more
   than tol, twice in a row. Both functions return the time at which the community settled, -1 if it did not before tmax, -2 on failure. */
static double largest_change(int n, const double *y, const double *old) {
    double m = 0, B = 0;
    for (int a = 0; a < n; a++) B += y[a];
    for (int a = 0; a < n; a++) { double q = log(y[a] / old[a]); if (y[a] >= 1e-3 * B) q = fabs(q); if (q > m) m = q; }
    return m;
}

double chemostat_settle(int E, int K, int n, const double *g, const double *Y, const double *k, const double *S, double trickle, double rtol, double tol, double W, double tmax, double *y) {
    Pool p; fill(&p, E, K, n, g, Y, k, S); p.dilution = 1; p.trickle = trickle;
    double T = 0.5, h = 1e-4, t = 0, old[NM]; int nw = (int)ceil(W / T), ok = 0; memcpy(old, y, sizeof(double) * n);
    while (t < tmax) {
        for (int s = 0; s < nw; s++) if (integrate(&p, y, T, &h, rtol, 0, 0, 0, 0, 0) < 0) return -2;
        t += nw * T; double m = largest_change(n, y, old); memcpy(old, y, sizeof(double) * n);
        ok = m < tol ? ok + 1 : 0; if (ok == 2) return t;
    }
    return -1;
}

/* As above, and the last single cycle must leave the abundant species unchanged as well, so that a pattern that repeats every few transfers does not
   pass as a steady state. frac: a species counts as starved while it grows below this fraction of its maximal rate. If the community has not settled,
   the densities after each of nout further cycles go to out[nout*n]. */
double dilution_settle(int E, int K, int n, const double *g, const double *Y, const double *k, const double *S, const double *lag, double D, double tsat, double frac,
                       double rtol, double tol, double W, double tmax, double *y, int nout, double *out) {
    Pool p; fill(&p, E, K, n, g, Y, k, S);
    double T = log(D), t = 0, old[NM], prev[NM], starved[NM], sth = frac / (1 - frac); int limiting[NM], nw = (int)ceil(W / T), ok = 0;
    memcpy(old, y, sizeof(double) * n);
    for (int a = 0; a < n; a++) { supply(&p, a, y + n, &limiting[a]); starved[a] = 0; }
    while (t < tmax) {
        for (int s = 0; s < nw; s++) { if (s == nw - 1) memcpy(prev, y, sizeof(double) * n); if (growth_cycle(&p, D, T, rtol, y, lag, limiting, starved, tsat, sth)) return -2; }
        t += nw * T; double B = 0, m1 = 0;
        for (int a = 0; a < n; a++) { B += y[a]; if (y[a] < 1e-280) y[a] = 1e-280; }
        double m = largest_change(n, y, old);
        for (int a = 0; a < n; a++) if (y[a] >= 1e-3 * B) { double q = fabs(log(y[a] / prev[a])); if (q > m1) m1 = q; }
        memcpy(old, y, sizeof(double) * n);
        ok = (m < tol && m1 < tol) ? ok + 1 : 0; if (ok == 2) return t;
    }
    for (int s = 0; s < nout; s++) {
        if (growth_cycle(&p, D, T, rtol, y, lag, limiting, starved, tsat, sth)) return -2;
        for (int a = 0; a < n; a++) if (y[a] < 1e-280) y[a] = 1e-280;
        memcpy(out + (long)s * n, y, sizeof(double) * n);
    }
    return -1;
}

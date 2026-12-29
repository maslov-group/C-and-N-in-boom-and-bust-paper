/* Two species that share one nutrient of each kind, serial dilution, law of the minimum with Monod growth, and a lag after every transfer.
   Resident a alone exhausts one nutrient. The rare invader restarts x time units later than the resident (x < 0: earlier), and its growth per cycle falls with x.
   This routine gives the x* at which it equals ln D: the invader fails if it restarts later than x*.
   M0: growth of the invader per cycle without lags minus ln D, by the quadrature along the resident's cycle of two_species.c.
   M0 < 0: x* = M0 / (growth rate of the invader in the fresh medium); M0 > 0: x* is the time in which the invader would have grown by M0 e-foldings.
   The boom is taken to run to completion. lim: nutrient that the resident exhausts (0 or 1). S[nS]: grid of two_species.py. */
#include <math.h>
static inline double rate(double g, double k0, double k1, double s0, double s1) { double a = s0 / (k0 + s0), b = s1 / (k1 + s1); return g * (a < b ? a : b); }
void threshold(int n, const double *gr, const double *k0r, const double *k1r, const double *Y0r, const double *Y1r, const double *gi, const double *k0i, const double *k1i,
               const double *S0, const double *S1, double D, const double *S, int nS, int *lim, double *xstar) {
    double q = 1.0 - 1.0 / D, lnD = log(D);
    for (int a = 0; a < n; a++) {
        double Ba = Y0r[a] * S0[a], Bb = Y1r[a] * S1[a], Be = (Ba < Bb ? Ba : Bb) * (1 - 1e-12), G = 0, t = 0, hp = 0, fp = 0, Bp = Be; lim[a] = Ba <= Bb ? 0 : 1;
        #define POINT double B = Be * (1.0 - q * S[m]), s0 = S0[a] - B / Y0r[a], s1 = S1[a] - B / Y1r[a]; if (s0 < 0) s0 = 0; if (s1 < 0) s1 = 0; \
            double f = 1.0 / (rate(gr[a], k0r[a], k1r[a], s0, s1) * B), h = rate(gi[a], k0i[a], k1i[a], s0, s1) * f;
        for (int m = 0; m < nS; m++) { POINT if (m > 0) G += 0.5 * (h + hp) * (Bp - B); hp = h; Bp = B; }                 /* growth of the invader over the whole boom */
        double M0 = G - lnD, B0 = Be / D;
        if (M0 <= 0) { xstar[a] = M0 / rate(gi[a], k0i[a], k1i[a], S0[a] - B0 / Y0r[a], S1[a] - B0 / Y1r[a]); continue; }
        G = 0;
        for (int m = nS - 1; m >= 0; m--) {                                                                               /* from the start of the boom until it has grown by M0 */
            POINT if (m < nS - 1) { double dG = 0.5 * (h + hp) * (B - Bp), dt = 0.5 * (f + fp) * (B - Bp); if (G + dG >= M0) { t += dt * (M0 - G) / dG; break; } G += dG; t += dt; }
            hp = h; fp = f; Bp = B;
        }
        xstar[a] = t;
    }
}
